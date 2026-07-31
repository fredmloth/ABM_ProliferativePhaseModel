"""CC3D steppables for the burn-wound simulation: annealing, cell mechanics/differentiation,
wound geometry, recruitment, mitosis, FiPy-solved signal fields, ECM/collagen, death/clearance,
and diagnostic CSV output.
"""

from cc3d.cpp.PlayerPython import *
from cc3d import CompuCellSetup
from cc3d.core.PySteppables import *
import numpy as np
import random
import math
import Parameters as param
from fipy import CellVariable, Grid2D, dump
from pdetest import tester
import subprocess
import csv
import glob
import os
import pandas as pd
import datetime
import time
import shutil
from pathlib import Path  

# 1 pixel = 25 microns
# 1 mcs = 27 secs

# Shared ECM presence grid, replaces secondary Potts lattice.
# Shape: (dim_x, dim_y), dtype bool. True = ECM present at that voxel.
ecm_grid: np.ndarray = None

# Collagen I and III concentration grids (authoritative NumPy arrays). Total collagen = col1_conc +
# col3_conc, computed on demand for the ecm_grid threshold; Col1/Col3 Player fields + logging are per-type.
col1_conc: np.ndarray = None
col3_conc: np.ndarray = None

# Scalar field for ECM presence visualisation in CC3D Player.
ecm_vis_field = None

# Annealing phase state.
# True from simulation start until AnnealingSteppable applies the wound zone at
# mcs == annealing_mcs. All steppables read this to gate suppressed behaviour.
is_annealing: bool = False
_biology_start_mcs = 0

# Reference to WoundSteppable set in WoundSteppable.start().
# Used by AnnealingSteppable to call apply_wound_zone() without a CC3D registry lookup.
_wound_steppable = None
_mechanisms_steppable = None
_recruitment_steppable = None
_mitosis_steppable = None
_clear_steppable = None
_ecm_steppable = None
_secretion_steppable = None
_fipy_steppable = None

# NumPy mirror of the four solver signal fields (PI/AI/PDGF/DAMPS), populated by the FiPy write-back
_signal_np = None

# Event counters
cnt_diff_mono_M0    = 0
cnt_diff_M0_M1      = 0
cnt_diff_M1_M2      = 0
cnt_diff_fib_myofib = 0
cnt_death_fib       = 0
cnt_death_myofib    = 0
cnt_death_mono      = 0
cnt_death_RM        = 0
cnt_death_M1        = 0
cnt_death_M2        = 0
cnt_death_boundary  = 0
cnt_phago_dead      = 0
cnt_mitosis_fib     = 0
cnt_mitosis_myofib  = 0
cnt_mitosis_attempt_fib    = 0
cnt_mitosis_attempt_myofib = 0
cnt_mitosis_fail_fib       = 0
cnt_mitosis_fail_myofib    = 0

# Module-level global, alongside ecm_grid / is_annealing / etc.
_mitosis_ghost_cells = []


def sigmoid(x):
    """Sigmoid activation function: 1 / (1 + exp(-a*(x - threshold)))."""
    a = param.sigmoid_a
    b = param.sigmoid_b
    return 1.0 / (1.0 + math.exp(-a * (x - b)))


def biology_is_active(mcs):
    """Return True when post-annealing biological mechanisms are allowed."""
    return (
        not is_annealing
        and mcs >= _biology_start_mcs
    )


def _np_to_solver_field(field_obj, arr2d, nx, ny):
    """Write an (nx, ny) NumPy array into a DiffusionSolverFE field per-voxel (solver fields reject
    bulk assignment). Handle bound once by the caller to avoid per-access field reallocation."""
    for x in range(nx):
        for y in range(ny):
            field_obj[x, y, 0] = float(arr2d[x, y])


# Chemotaxis targets per cell type: (field, saturation). Lambda comes from Parameters (ECM-boosted).
_CHEMOTAXIS_FIELDS = ("PDGF", "AI", "PI", "DAMPS")


def assign_chemotaxis(cell, steppable):
    """Assign Chemotaxis-plugin data per cell type. Cleared first so type changes are handled."""
    plugin = steppable.chemotaxisPlugin
    for name in _CHEMOTAXIS_FIELDS:
        try:
            plugin.removeChemotaxisData(cell, name)
        except Exception:
            pass

    if cell.type in (steppable.FIBROBLAST, steppable.MYOFIBROBLAST):
        targets = (("PDGF", param.chemotaxis_sat_PDGF), ("AI", param.chemotaxis_sat_AI))
    elif cell.type == steppable.MONOCYTE:
        targets = (("PI", param.chemotaxis_sat_PI), ("DAMPS", param.chemotaxis_sat_DAMPS))
    elif cell.type == steppable.MACROPHAGE1:
        targets = (("DAMPS", param.chemotaxis_sat_DAMPS),)
    else:
        return  # RMacrophage, M2, DeadCells: no chemotaxis
    for name, sat in targets:
        cd = plugin.addChemotaxisData(cell, name)
        cd.setLambda(param.chemotaxis_lambda)
        cd.setChemotactTowards("Medium")
        cd.setSaturationCoef(sat)


def save_annealing_snapshot(steppable, out_path=None):
    """Save the current lattice state to a single portable .npz file.

    out_path: None (default) writes Model/Simulation/annealing_snapshot.npz, matching every
    existing caller. Pass an explicit path to dump additional snapshots elsewhere (e.g.
    LatticeSnapshotSteppable, which calls this at several post-burn days) without touching
    the annealing snapshot itself.

    Output (default path): Model/Simulation/annealing_snapshot.npz
        cell_types: (N,) int array - cell type per cell
        cell_target_vols: (N,) float array
        cell_target_surfs: (N,) float array
        cell_lifespans: (N,) float array - None stored as -1
        cell_map: (dim_x, dim_y) int16 - pixel->cell_idx, 0=Medium
        PI, AI, PDGF, MMP, DAMPS, col1_conc, col3_conc: (dim_x, dim_y) float arrays
        ecm_grid: (dim_x, dim_y) bool
    """
    import numpy as np

    dim_x = steppable.dim.x
    dim_y = steppable.dim.y

    # Collect cell data into arrays (faster than list of dicts)
    cell_count = len(steppable.cell_list)
    cell_types = np.empty(cell_count, dtype=np.int32)
    cell_target_vols = np.empty(cell_count, dtype=np.float64)
    cell_target_surfs = np.empty(cell_count, dtype=np.float64)
    cell_lifespans = np.empty(cell_count, dtype=np.float64)

    cell_to_idx = {}
    for idx, cell in enumerate(steppable.cell_list):
        cell_to_idx[cell.id] = idx
        cell_types[idx] = cell.type
        cell_target_vols[idx] = cell.targetVolume
        cell_target_surfs[idx] = cell.targetSurface
        # Store None as -1
        lifespan = cell.dict.get("lifespan_mcs")
        cell_lifespans[idx] = -1 if lifespan is None else lifespan

    # Build cell_map via cell_field iteration
    cell_map = np.zeros((dim_x, dim_y), dtype=np.int16)
    for x in range(dim_x):
        for y in range(dim_y):
            cell = steppable.cell_field[x, y, 0]
            if cell:
                idx = cell_to_idx[cell.id]
                cell_map[x, y] = idx + 1  # +1 so 0 = Medium

    # Field extraction
    def _get_field_arr(field_obj):
        arr = np.empty((dim_x, dim_y), dtype=np.float64)
        for x in range(dim_x):
            for y in range(dim_y):
                arr[x, y] = field_obj[x, y, 0]
        return arr

    snap_path = Path(out_path) if out_path is not None else Path(__file__).parent / "annealing_snapshot.npz"
    np.savez_compressed(
        snap_path,
        cell_types=cell_types,
        cell_target_vols=cell_target_vols,
        cell_target_surfs=cell_target_surfs,
        cell_lifespans=cell_lifespans,
        cell_map=cell_map,
        PI=_get_field_arr(steppable.field.PI),
        AI=_get_field_arr(steppable.field.AI),
        PDGF=_get_field_arr(steppable.field.PDGF),
        MMP=_get_field_arr(steppable.field.MMP),
        DAMPS=_get_field_arr(steppable.field.DAMPS),
        col1_conc=col1_conc.copy(),
        col3_conc=col3_conc.copy(),
        ecm_grid=ecm_grid.astype(bool),
    )


def _load_annealing_snapshot(steppable, snap_path):
    """Load annealing state from portable .npz file.

    Args:
        steppable: The steppable instance
        snap_path: Path to annealing_snapshot.npz (string or Path)
    """
    import numpy as np

    snap_path = Path(snap_path)
    data = np.load(snap_path)

    # Verify dimensions
    if data["cell_map"].shape != (steppable.dim.x, steppable.dim.y):
        raise RuntimeError(
            f"Snapshot shape {data['cell_map'].shape} does not match "
            f"grid ({steppable.dim.x}, {steppable.dim.y})"
        )

    # Create cells from stored data
    cell_types = data["cell_types"]
    cell_target_vols = data["cell_target_vols"]
    cell_target_surfs = data["cell_target_surfs"]
    cell_lifespans = data["cell_lifespans"]

    type_lifespan = {
        steppable.FIBROBLAST:    param.lifespanFib,
        steppable.MYOFIBROBLAST: param.lifespanMyo,
        steppable.MONOCYTE:      param.lifespanMon,
        steppable.RMACROPHAGE:   param.lifespanRM,
        steppable.MACROPHAGE1:   param.lifespanM1,
        steppable.MACROPHAGE2:   param.lifespanM2,
    }

    idx_to_cell = {}
    for idx in range(len(cell_types)):
        cell = steppable.new_cell(int(cell_types[idx]))
        cell.targetVolume = cell_target_vols[idx]
        cell.targetSurface = cell_target_surfs[idx]
        cell.lambdaVolume = param.lambda_volume
        cell.lambdaSurface = param.lambda_surface

        lifespan = type_lifespan.get(cell.type)
        cell.dict["birth_mcs"] = _biology_start_mcs
        if lifespan is None:
            cell.dict["lifespan_mcs"] = None
            cell.dict["initial_age"] = 0
        else:
            cell.dict["lifespan_mcs"] = lifespan
            cell.dict["initial_age"] = random.randint(0, int(lifespan) - 1)

        assign_chemotaxis(cell, steppable)
        idx_to_cell[idx] = cell

    # Restore cell field from cell_map
    cell_map = data["cell_map"]
    for x in range(steppable.dim.x):
        for y in range(steppable.dim.y):
            idx = cell_map[x, y] - 1  # -1 because 0 = Medium
            if idx >= 0:
                steppable.cell_field[x, y, 0] = idx_to_cell[idx]

    # Restore diffusion fields
    for field_name in ("PI", "AI", "PDGF", "MMP", "DAMPS"):
        field_obj = getattr(steppable.field, field_name)
        arr = data[field_name]
        for x in range(steppable.dim.x):
            for y in range(steppable.dim.y):
                field_obj[x, y, 0] = float(arr[x, y])

    global col1_conc, col3_conc
    if "col1_conc" in data:
        col1_conc[:, :] = data["col1_conc"]
        col3_conc[:, :] = data["col3_conc"]
    else:
        col1_conc[:, :] = 0.0
        col3_conc[:, :] = 0.0

    # Restore ecm_grid
    global ecm_grid, ecm_vis_field
    ecm_grid[:, :] = data["ecm_grid"]
    for x in range(steppable.dim.x):
        for y in range(steppable.dim.y):
            ecm_vis_field[x, y, 0] = 1.0 if ecm_grid[x, y] else 0.0


class LatticeSnapshotSteppable(SteppableBasePy):
    """Dumps the full lattice (cell types/positions + all field arrays) at each day in
    param.lattice_snapshot_days, via save_annealing_snapshot's own schema - same file
    format either way, so downstream analysis (spatial heatmaps, per-voxel distribution
    violins) works identically regardless of which day's file it reads.

    No-op unless lattice_snapshot_days is non-empty (default []) - zero effect on every
    existing run. Target MCS is computed from the module-level _biology_start_mcs, which
    AnnealingSteppable (registered first) sets correctly for both a fresh anneal (~4500)
    and a loaded snapshot (0) - so this steppable needs no knowledge of which mode is
    active.
    """
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        self._targets = [
            (int(round(_biology_start_mcs + (day - 3.0) * param.mcs_per_day)), day)
            for day in (param.lattice_snapshot_days or [])
        ]
        self._done = set()

    def step(self, mcs):
        for target_mcs, day in self._targets:
            if day in self._done or mcs < target_mcs:
                continue
            out_dir = Path(param.lattice_snapshot_dir) if param.lattice_snapshot_dir else Path(__file__).parent
            out_dir.mkdir(parents=True, exist_ok=True)
            save_annealing_snapshot(self, out_path=out_dir / f"lattice_day{day:g}.npz")
            self._done.add(day)


class PlotSteppable(SteppableBasePy):
    """Write diagnostic CSV files to Results/runs/<timestamp>/ every plot_interval MCS.

    Four files: cell_counts, field_means, ecm_coverage, events_cumulative.
    Flushed line-by-line so an early stop retains all data up to the last sample.
    """

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        self._run_dir    = None
        self._csv_counts = None
        self._csv_fields = None
        self._csv_maxes  = None
        self._csv_ecm    = None
        self._csv_events = None
        self._csv_regions = None

    def start(self):
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        self._run_dir = Path(__file__).parent.parent.parent / "Results" / "runs" / timestamp
        self._run_dir.mkdir(parents=True, exist_ok=True)

        self._csv_counts = open(self._run_dir / "cell_counts.csv",      "w", newline="")
        self._csv_fields = open(self._run_dir / "field_means.csv",       "w", newline="")
        self._csv_maxes  = open(self._run_dir / "field_max.csv",         "w", newline="")
        self._csv_ecm    = open(self._run_dir / "ecm_coverage.csv",      "w", newline="")
        self._csv_events = open(self._run_dir / "events_cumulative.csv", "w", newline="")
        self._csv_regions = open(self._run_dir / "myofib_regions.csv",   "w", newline="")

        self._csv_counts.write("mcs,n_fib,n_myofib,n_mono,n_RM,n_M1,n_M2,n_dead,necrotic_width_mm\n")
        self._csv_regions.write("mcs,myofib_marginal,myofib_middle,myofib_outside\n")
        self._csv_fields.write("mcs,PI,AI,PDGF,MMP,DAMPS,col1,col3\n")
        self._csv_maxes.write("mcs,PI,AI,PDGF,MMP,DAMPS,col1,col3\n")
        self._csv_ecm.write("mcs,ecm_fraction\n")
        self._csv_events.write(
            "mcs,diff_mono_M0,diff_M0_M1,diff_M1_M2,diff_fib_myofib,"
            "deaths_fib,deaths_myofib,deaths_mono,deaths_RM,deaths_M1,deaths_M2,"
            "deaths_boundary,phago_dead,mitoses_fib,mitoses_myofib,"
            "mitoses_attempt_fib,mitoses_fail_fib,mitoses_attempt_myofib,mitoses_fail_myofib\n"
        )
        self._write_row(0)

    def _field_means(self):
        nx, ny = self.dim.x, self.dim.y
        s = _signal_np
        return (
            float(s["PI"].mean()) if s is not None else 0.0,
            float(s["AI"].mean()) if s is not None else 0.0,
            float(s["PDGF"].mean()) if s is not None else 0.0,
            float(np.asarray(self.field.MMP[0:nx, 0:ny, 0]).mean()),
            float(s["DAMPS"].mean()) if s is not None else 0.0,
            float(col1_conc.mean()) if col1_conc is not None else 0.0,
            float(col3_conc.mean()) if col3_conc is not None else 0.0,
        )

    def _field_maxes(self):
        nx, ny = self.dim.x, self.dim.y
        s = _signal_np
        return (
            float(s["PI"].max()) if s is not None else 0.0,
            float(s["AI"].max()) if s is not None else 0.0,
            float(s["PDGF"].max()) if s is not None else 0.0,
            float(np.asarray(self.field.MMP[0:nx, 0:ny, 0]).max()),
            float(s["DAMPS"].max()) if s is not None else 0.0,
            float(col1_conc.max()) if col1_conc is not None else 0.0,
            float(col3_conc.max()) if col3_conc is not None else 0.0,
        )

    def _write_row(self, mcs):
    # Count all relevant cell types in one pass over the cell list
        counts = {
            self.FIBROBLAST: 0,
            self.MYOFIBROBLAST: 0,
            self.MONOCYTE: 0,
            self.RMACROPHAGE: 0,
            self.MACROPHAGE1: 0,
            self.MACROPHAGE2: 0,
            self.DEADCELLS: 0,
        }

        dead_x_min = dead_x_max = None
        for cell in self.cell_list:
            if cell.type in counts:
                counts[cell.type] += 1
            if cell.type == self.DEADCELLS:
                if dead_x_min is None or cell.xCOM < dead_x_min:
                    dead_x_min = cell.xCOM
                if dead_x_max is None or cell.xCOM > dead_x_max:
                    dead_x_max = cell.xCOM

        n_fib    = counts[self.FIBROBLAST]
        n_myofib = counts[self.MYOFIBROBLAST]
        n_mono   = counts[self.MONOCYTE]
        n_RM     = counts[self.RMACROPHAGE]
        n_M1     = counts[self.MACROPHAGE1]
        n_M2     = counts[self.MACROPHAGE2]
        n_dead   = counts[self.DEADCELLS]

        # Necrotic-zone width in mm
        mm_per_voxel = param.true_size * 10.0 / self.dim.x
        necrotic_width_mm = 0.0 if dead_x_min is None else (dead_x_max - dead_x_min) * mm_per_voxel

        self._csv_counts.write(
            f"{mcs},{n_fib},{n_myofib},{n_mono},{n_RM},{n_M1},{n_M2},{n_dead},{necrotic_width_mm:.4f}\n"
        )

        mean_PI, mean_AI, mean_PDGF, mean_MMP, mean_DAMPS, mean_col1, mean_col3 = self._field_means()

        self._csv_fields.write(
            f"{mcs},"
            f"{mean_PI:.6e},"
            f"{mean_AI:.6e},"
            f"{mean_PDGF:.6e},"
            f"{mean_MMP:.6e},"
            f"{mean_DAMPS:.6e},"
            f"{mean_col1:.6e},{mean_col3:.6e}\n"
        )

        max_PI, max_AI, max_PDGF, max_MMP, max_DAMPS, max_col1, max_col3 = self._field_maxes()
        self._csv_maxes.write(
            f"{mcs},"
            f"{max_PI:.6e},{max_AI:.6e},{max_PDGF:.6e},"
            f"{max_MMP:.6e},{max_DAMPS:.6e},{max_col1:.6e},{max_col3:.6e}\n"
        )

        ecm_fraction = float(ecm_grid.sum()) / (self.dim.x * self.dim.y) if ecm_grid is not None else 0.0
        self._csv_ecm.write(f"{mcs},{ecm_fraction:.6f}\n")

        self._csv_events.write(
            f"{mcs},{cnt_diff_mono_M0},{cnt_diff_M0_M1},{cnt_diff_M1_M2},{cnt_diff_fib_myofib},"
            f"{cnt_death_fib},{cnt_death_myofib},{cnt_death_mono},{cnt_death_RM},"
            f"{cnt_death_M1},{cnt_death_M2},{cnt_death_boundary},"
            f"{cnt_phago_dead},{cnt_mitosis_fib},{cnt_mitosis_myofib},"
            f"{cnt_mitosis_attempt_fib},{cnt_mitosis_fail_fib},"
            f"{cnt_mitosis_attempt_myofib},{cnt_mitosis_fail_myofib}\n"
        )

        # Region-specific myofib 
        wound_width = int(self.dim.x * param.wound_width_pct / 100)
        wound_depth = int(self.dim.y * param.wound_depth_pct / 100)
        x_centre = self.dim.x / 2.0
        middle_half = (param.middle_strip_pct / 100.0) * self.dim.x / 2.0
        myofib_marginal = myofib_middle = myofib_outside = 0
        if wound_width >= 1 and wound_depth >= 1:
            k = wound_depth / ((wound_width / 2.0) ** 2)
            y_base = self.dim.y - 1 - wound_depth
            for cell in self.cell_list_by_type(self.MYOFIBROBLAST):
                if cell.yCOM <= y_base + k * (cell.xCOM - x_centre) ** 2:
                    myofib_outside += 1
                elif abs(cell.xCOM - x_centre) < middle_half:
                    myofib_middle += 1
                else:
                    myofib_marginal += 1
        else:
            myofib_outside = n_myofib
        self._csv_regions.write(f"{mcs},{myofib_marginal},{myofib_middle},{myofib_outside}\n")

        # Flush once after all diagnostic files have received this MCS row
        for f in (self._csv_counts, self._csv_fields, self._csv_maxes, self._csv_ecm, self._csv_events, self._csv_regions):
            f.flush()

    def step(self, mcs):
        if mcs % param.plot_interval == 0:
            self._write_row(mcs)

    def finish(self):
        if self._csv_counts is not None:
            self._write_row(self.mcs)
            self._close_files()

    def on_stop(self):
        if self._csv_counts is not None:
            self._write_row(self.mcs)
            self._close_files()

    def _close_files(self):
        for f in (self._csv_counts, self._csv_fields, self._csv_maxes, self._csv_ecm, self._csv_events, self._csv_regions):
            if f is not None:
                f.close()
        self._csv_counts = self._csv_fields = self._csv_maxes = self._csv_ecm = self._csv_events = self._csv_regions = None
    

class AnnealingSteppable(SteppableBasePy):
    """Two-phase pre-simulation annealing (MCS 0 to establishment_mcs + annealing_mcs).

    Responsibilities:
    - Phase 1 (0 to establishment_mcs-1): holds CPM temperature at annealing_start_T.
    - At MCS == establishment_mcs: applies wound zone.
    - Phase 2 (establishment_mcs+1 to end): decrements temperature to annealing_end_T.
    - Does nothing if param.use_annealing is False.

    Suppression of growth-cap release is handled by the module-level is_annealing flag directly;
    differentiation/age-death/phagocytosis via biology_is_active() (is_annealing AND
    mcs>=_biology_start_mcs); recruitment/mitosis/ECM via explicit frequency retargets. is_annealing
    flips False at _end_mcs (real secretion resumes); _biology_start_mcs is field_relax_mcs later
    (2026-07-28), so differentiation/recruitment/mitosis/ECM wait for real FiPy solves to overwrite
    the static necrotic PI override before anything reads fields for the first time.

    Sets frequencies to normal runs after annealing ends."""
    def __init__(self,frequency=1):
        SteppableBasePy.__init__(self,frequency)  

    def start(self):
        if not param.use_annealing or param.annealing_snapshot_path:
            self.frequency = 10**9
            return
        
        # MCS at which wound zone is applied (end of Phase 1)
        self._wound_mcs = param.establishment_mcs

        self._field_mcs = param.annealing_total_mcs

        # MCS at which annealing ends
        self._end_mcs = param.annealing_total_mcs + param.field_settle_mcs

        # MCS at which differentiation/recruitment/mitosis/ECM actually start
        self._biology_true_start_mcs = self._end_mcs + param.field_relax_mcs

        for cell in self.cell_list:
            cell.fluctAmpl = param.annealing_start_T
        
        return
    
    def step(self, mcs):
        global is_annealing

        if not param.use_annealing or param.annealing_snapshot_path:
            return

        if mcs < self._wound_mcs:
            # Phase 1: hold fluctuation amplitude -> cells grow to target volume
            for cell in self.cell_list:
                cell.fluctAmpl = param.annealing_start_T
        
        elif mcs == self._wound_mcs:
            # End of Phase 1: apply wound zone, cooling starts next MCS
            _wound_steppable.apply_wound_zone()
            for cell in self.cell_list:
                cell.fluctAmpl = param.annealing_start_T

            # Start field-solving now that the wound exists
            _fipy_steppable.frequency = param.fipy_interval_annealing

            # Static necrotic-zone PI override
            global _necrotic_pi_static
            wound_width = int(self.dim.x * param.wound_width_pct / 100)
            wound_depth = int(self.dim.y * param.wound_depth_pct / 100)
            if wound_width >= 1 and wound_depth >= 1:
                x_centre = self.dim.x / 2.0
                k = wound_depth / ((wound_width / 2.0) ** 2)
                y_base = self.dim.y - 1 - wound_depth
                static_arr = np.zeros((param.nx, param.ny))
                for x in range(param.nx):
                    for y in range(param.ny):
                        depth = y - (y_base + k * (x - x_centre) ** 2)
                        if depth >= 0:
                            static_arr[x, y] = param.necrotic_PI_seed
                        else:
                            static_arr[x, y] = param.necrotic_PI_seed * math.exp(depth / param.necrotic_PI_falloff_voxels)
                _necrotic_pi_static = static_arr

        elif mcs < self._field_mcs:
            # Phase 2: cool from annealing_start_T to annealing_end_T
            T = param.annealing_start_T - param.annealing_step_size * (mcs - param.establishment_mcs)
            for cell in self.cell_list:
                cell.fluctAmpl = T

        elif mcs == self._field_mcs:
            # End of Phase 2: revert to XML global T, reset the volume constraint for living cells
            for cell in self.cell_list:
                cell.fluctAmpl = param.annealing_end_T
                if cell.type != self.DEADCELLS:
                    cell.lambdaVolume = param.lambda_volume

            # Set all classes to biological frequency
            _mechanisms_steppable.frequency = param.mech_mcs_growth
            _clear_steppable.frequency = 1
            _secretion_steppable.frequency = param.secretion_interval

        elif mcs == self._end_mcs:
            # Annealing ends
            is_annealing = False

            # Revert to the fine fipy_interval
            _fipy_steppable.frequency = param.fipy_interval

        elif mcs == self._biology_true_start_mcs:
            # True biology start
            _recruitment_steppable.frequency = param.monocyte_recruitment_interval
            _mitosis_steppable.frequency = 1
            _ecm_steppable.frequency = 1
            _fipy_steppable.frequency = param.fipy_interval  # idempotent: already set at _end_mcs

            # Captures the fully relaxed state
            save_annealing_snapshot(self)

            # Disable the steppable by setting high frequency
            self.frequency = 10**9

            return

    def finish(self):
        return 
        
    def on_stop(self):
        return


class MechanismsSteppable(SteppableBasePy):
    """ Use for mechanisms and tissue upgrades.
    - growth
    - differentiation
    - proliferation
    - deposition """
    def __init__(self,frequency=1):
        SteppableBasePy.__init__(self,frequency)
        # Reset the instance, so frequency=1 does not overrule
        global _mechanisms_steppable
        _mechanisms_steppable = self

    def start(self):
        if not param.use_annealing or param.annealing_snapshot_path:
            self.frequency = param.mech_mcs_growth
        else:
            # fire every step during annealing
            self.frequency = 1

    def step(self, mcs):
        """Fire every step during annealing, then only every mech_mcs_growth MCS after
        (self-corrected in start() for the no-annealing/snapshot-loaded case; otherwise
        set by AnnealingSteppable's _field_mcs retarget).
        Please note that when changing mcs_growth and mcs_differentiation, 
        the logic in the step() function must be updated accordingly."""
        global cnt_diff_mono_M0, cnt_diff_M0_M1, cnt_diff_M1_M2, cnt_diff_fib_myofib

        field_AI = self.field.AI
        field_PI = self.field.PI
        field_PDGF = self.field.PDGF
        field_DAMPS = self.field.DAMPS

        # Push living cells away from the lateral/bottom walls
        rng = param.wall_repulsion_range
        wforce = param.wall_repulsion_force
        for cell in self.cell_list:
            if cell.type == self.DEADCELLS:
                continue
            fx = fy = 0.0
            if cell.xCOM < rng:
                fx -= wforce * (1 - cell.xCOM / rng)
            if cell.xCOM > self.dim.x - 1 - rng:
                fx += wforce * (1 - (self.dim.x - 1 - cell.xCOM) / rng)
            if cell.yCOM < rng:
                fy -= wforce * (1 - cell.yCOM / rng) 
            cell.lambdaVecX = fx
            cell.lambdaVecY = fy

        # Fibroblast and myofibroblast growth: PDGF-driven Michaelis-Menten
        Gmax_scaled = (param.Gmax * param.Fib_TarVol * param.mcs_to_sec) / (24 * 60 * 60)

        for cell in self.cell_list_by_type(self.FIBROBLAST, self.MYOFIBROBLAST):
            if cell.type == self.FIBROBLAST:
                vol_cap = param.Fib_TarVol if is_annealing else param.fibroblast_max_volume
            else:
                vol_cap = param.Myofib_TarVol if is_annealing else param.myofibroblast_max_volume

            PDGF_value = float(field_PDGF[int(cell.xCOM), int(cell.yCOM), int(cell.zCOM)])
            dv = (Gmax_scaled * PDGF_value / (
                param.PDGF_conc_halfmaxgrowth + PDGF_value)) * param.mech_mcs_growth
            cell.targetVolume = min(cell.targetVolume + dv, vol_cap)
            cell.targetSurface = 4 * math.sqrt(cell.targetVolume)

        if biology_is_active(mcs) and mcs % param.mech_mcs_diff == 0 and not param.freeze_cells:
            # Phase 1: collect all transitions against the current population snapshot
            cells_to_myo = []
            for cell in self.cell_list_by_type(self.FIBROBLAST):
                AI_value = field_AI[int(cell.xCOM), int(cell.yCOM), int(cell.zCOM)]
                # No base-rate floor 
                proba_f_to_mf = param.weight_f_to_mf * sigmoid(param.AI_scale * AI_value)
                if random.random() < proba_f_to_mf:
                    cells_to_myo.append(cell)

            cells_to_m0 = []
            for cell in self.cell_list_by_type(self.MONOCYTE):
                PI_value = field_PI[int(cell.xCOM), int(cell.yCOM), int(cell.zCOM)]
                proba_m_to_m0 = param.sigmoid_base_rate + (1 - param.sigmoid_base_rate) * (
                    param.weight_m_to_m0 * sigmoid(param.PI_scale * PI_value)
                )
                if random.random() < proba_m_to_m0:
                    cells_to_m0.append(cell)

            cells_to_m1 = []
            for cell in self.cell_list_by_type(self.RMACROPHAGE):
                PI_value = field_PI[int(cell.xCOM), int(cell.yCOM), int(cell.zCOM)]
                AI_value = field_AI[int(cell.xCOM), int(cell.yCOM), int(cell.zCOM)]
                proba_m0_to_m1 = param.sigmoid_base_rate + (1 - param.sigmoid_base_rate) * (
                    param.weight_m0_to_m1_PI * sigmoid(param.PI_scale * PI_value)
                    * (1 - param.weight_m0_to_m1_AI * sigmoid(param.AI_scale * AI_value))
                )
                if random.random() < proba_m0_to_m1:
                    cells_to_m1.append(cell)

            cells_to_m2 = []
            for cell in self.cell_list_by_type(self.MACROPHAGE1):
                AI_value = field_AI[int(cell.xCOM), int(cell.yCOM), int(cell.zCOM)]
                DAMPS_value = field_DAMPS[int(cell.xCOM), int(cell.yCOM), int(cell.zCOM)]
                proba_m1_to_m2 = (1 - param.sigmoid_base_rate) * (
                    param.weight_m1_to_m2 * sigmoid(param.AI_scale * AI_value)
                    * (1 - param.weight_m1_to_m2_DAMPS * sigmoid(param.DAMPS_scale * DAMPS_value))
                )
                if random.random() < proba_m1_to_m2:
                    cells_to_m2.append(cell)

            for cell in cells_to_myo:
                cell.type = self.MYOFIBROBLAST
                cell.dict["birth_mcs"]    = mcs
                cell.dict["initial_age"]  = 0
                cell.dict["lifespan_mcs"] = param.lifespanMyo
                cell.targetVolume  = param.Myofib_TarVol
                cell.lambdaVolume  = param.lambda_volume
                cell.targetSurface = param.Myofib_TarSur
                cell.lambdaSurface = param.lambda_surface
                assign_chemotaxis(cell, self)
                cnt_diff_fib_myofib += 1

            for cell in cells_to_m0:
                cell.type = self.RMACROPHAGE
                cell.dict["birth_mcs"]    = mcs
                cell.dict["initial_age"]  = 0
                cell.dict["lifespan_mcs"] = param.lifespanRM
                cell.targetVolume  = param.Mac_TarVol
                cell.lambdaVolume  = param.lambda_volume
                cell.targetSurface = param.Mac_TarSur
                cell.lambdaSurface = param.lambda_surface
                assign_chemotaxis(cell, self)
                cnt_diff_mono_M0 += 1

            for cell in cells_to_m1:
                cell.type = self.MACROPHAGE1
                cell.dict["birth_mcs"]    = mcs
                cell.dict["initial_age"]  = 0
                cell.dict["lifespan_mcs"] = param.lifespanM1
                cell.targetVolume  = param.Mac_TarVol
                cell.lambdaVolume  = param.lambda_volume
                cell.targetSurface = param.Mac_TarSur
                cell.lambdaSurface = param.lambda_surface
                assign_chemotaxis(cell, self)
                cnt_diff_M0_M1 += 1

            for cell in cells_to_m2:
                cell.type = self.MACROPHAGE2
                cell.dict["birth_mcs"]    = mcs
                cell.dict["initial_age"]  = 0
                cell.dict["lifespan_mcs"] = param.lifespanM2
                cell.targetVolume  = param.Mac_TarVol
                cell.lambdaVolume  = param.lambda_volume
                cell.targetSurface = param.Mac_TarSur
                cell.lambdaSurface = param.lambda_surface
                assign_chemotaxis(cell, self)
                cnt_diff_M1_M2 += 1
                    
    def finish(self):
        return 
        
    def on_stop(self):
        return
    

class WoundSteppable(SteppableBasePy):
    """Initialize wound geometry and early conditions"""

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        global _wound_steppable, is_annealing, _biology_start_mcs
        _wound_steppable = self

        global ecm_grid, col1_conc, col3_conc, ecm_vis_field
        ecm_grid = np.zeros((self.dim.x, self.dim.y), dtype=bool)
        col1_conc = np.zeros((self.dim.x, self.dim.y), dtype=float)
        col3_conc = np.zeros((self.dim.x, self.dim.y), dtype=float)
        ecm_vis_field = self.create_scalar_field_py("ECMPresence")

        if param.annealing_snapshot_path:
            _load_annealing_snapshot(self, param.annealing_snapshot_path)
            is_annealing = False
            _biology_start_mcs = 0
            self.frequency = 10**9
            return
        
        elif param.use_annealing:
            is_annealing = True
            _biology_start_mcs = param.annealing_total_mcs + param.field_settle_mcs + param.field_relax_mcs
        
        else:
            is_annealing = False
            _biology_start_mcs = 0

        init = param.load_init_params()

        # --- Type lookup tables ---
        type_lifespan = {
            self.FIBROBLAST:    param.lifespanFib,
            self.MYOFIBROBLAST: param.lifespanMyo,
            self.MONOCYTE:      param.lifespanMon,
            self.RMACROPHAGE:   param.lifespanRM,
            self.MACROPHAGE1:   param.lifespanM1,
            self.MACROPHAGE2:   param.lifespanM2,
        }
        type_vol = {
            self.FIBROBLAST:    param.Fib_TarVol,
            self.MYOFIBROBLAST: param.Myofib_TarVol,
            self.MONOCYTE:      param.Mac_TarVol,
            self.RMACROPHAGE:   param.Mac_TarVol,
            self.MACROPHAGE1:   param.Mac_TarVol,
            self.MACROPHAGE2:   param.Mac_TarVol,
        }
        type_sur = {
            self.FIBROBLAST:    param.Fib_TarSur,
            self.MYOFIBROBLAST: param.Myofib_TarSur,
            self.MONOCYTE:      param.Mac_TarSur,
            self.RMACROPHAGE:   param.Mac_TarSur,
            self.MACROPHAGE1:   param.Mac_TarSur,
            self.MACROPHAGE2:   param.Mac_TarSur,
        }

        # Build cumulative percentage ranges for cell type sampling
        ranges = []
        cumulative = 0.0
        for cell_type, pct_key in [
            (self.FIBROBLAST,    "pct_fib"),
            (self.MYOFIBROBLAST, "pct_myo"),
            (self.MONOCYTE,      "pct_mono"),
            (self.RMACROPHAGE,   "pct_RM"),
            (self.MACROPHAGE1,   "pct_M1"),
            (self.MACROPHAGE2,   "pct_M2"),
        ]:
            pct = init[pct_key]
            if pct > 0:
                ranges.append((cumulative, cumulative + pct, cell_type))
                cumulative += pct

        #Cell placement
        # Random offset in [0, cell_spacing) for both axes to avoid corner bias
        x_off = random.randint(0, param.cell_spacing - 1)
        y_off = random.randint(0, param.cell_spacing - 1)

        for x in range(x_off, self.dim.x, param.cell_spacing):
            for y in range(y_off, self.dim.y, param.cell_spacing):
                if self.cell_field[x, y, 0]:
                    continue

                r = random.uniform(0, 100)
                cell_type = None
                for lo, hi, ct in ranges:
                    if lo <= r < hi:
                        cell_type = ct
                        break

                if cell_type is None:
                    continue

                cell = self.new_cell(cell_type)
                self.cell_field[x, y, 0] = cell
                lifespan = type_lifespan[cell_type]
                cell.targetVolume  = type_vol[cell_type]
                cell.lambdaVolume  = param.lambda_volume_anneal if param.use_annealing else param.lambda_volume
                cell.targetSurface = type_sur[cell_type]
                cell.lambdaSurface = param.lambda_surface
                cell.dict["birth_mcs"]    = _biology_start_mcs
                cell.dict["lifespan_mcs"] = lifespan
                cell.dict["initial_age"]  = random.randint(0, lifespan - 1) if lifespan else 0
                assign_chemotaxis(cell, self)

        # Applied immediately if not annealing; deferred to AnnealingSteppable otherwise.
        if not param.use_annealing:
            self.apply_wound_zone()

        f_PI, f_AI, f_PDGF = self.field.PI, self.field.AI, self.field.PDGF
        f_MMP, f_DAMPS = self.field.MMP, self.field.DAMPS
        for x in range(self.dim.x):
            for y in range(self.dim.y):
                f_PI[x, y, 0]    = 0.0
                f_AI[x, y, 0]    = 0.0
                f_PDGF[x, y, 0]  = 0.0
                f_MMP[x, y, 0]   = 0.0
                f_DAMPS[x, y, 0] = 0.0

        self.frequency = 10**9

    def apply_wound_zone(self):
        """Make the parabolic wound region fully necrotic, then clear the already-healed part.

        Every cell whose centre-of-mass falls inside the parabolic wound region is converted to
        DeadCells (100% necrotic). Then param.start_necrotic_healed of those dead cells are
        removed (deleted → open space, not replaced), representing necrosis already cleared
        before biology begins — an unbiased random.sample (no cell_list ordering bias, rule 12).
        Removed cells no longer exist, so they contribute no DAMPS; the survivors are corpses
        for later M1 phagocytosis, exactly as before.
        Wound extent scales with the live grid: width/depth are percentages of dim, floored to
        whole pixels via int() (underestimates, so the parabola never overruns the domain).
        Called by AnnealingSteppable at the end of annealing, or from start() when use_annealing
        is False.
        """
        wound_width = int(self.dim.x * param.wound_width_pct / 100)
        wound_depth = int(self.dim.y * param.wound_depth_pct / 100)
        if wound_width < 1 or wound_depth < 1:
            return

        x_centre = self.dim.x / 2.0
        k = wound_depth / ((wound_width / 2.0) ** 2)

        newly_dead = []
        for cell in self.cell_list:
            if cell.type == self.DEADCELLS:
                continue
            if cell.yCOM > (self.dim.y - 1 - wound_depth) + k * (cell.xCOM - x_centre) ** 2:
                intended_vol = cell.volume # actual pixel count at time of conversion
                cell.type = self.DEADCELLS
                cell.dict["lifespan_mcs"] = None
                cell.dict["initial_age"]  = 0
                cell.targetVolume  = intended_vol
                cell.lambdaVolume  = 1000
                cell.lambdaSurface = 0
                assign_chemotaxis(cell, self)
                newly_dead.append(cell)

        # Remove the already-healed fraction of the necrotic zone
        n_remove = int(param.start_necrotic_healed * len(newly_dead))
        for cell in random.sample(newly_dead, n_remove):
            self.delete_cell(cell)

    def step(self, mcs):
        return
    
    def finish(self):
        return 
        
    def on_stop(self):
        return
    
    
class RecruitmentSteppable(SteppableBasePy):
    """Recruitment of monocytes into the grid from theoretical background
    blood vessels (angiogenesis). Placement is stochastic and spatially
    unbiased using Bernoulli trials on randomly sampled candidate positions.
    """
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        # Reset the instance, so frequency=1 does not overrule
        global _recruitment_steppable
        _recruitment_steppable = self

    def start(self):
        if not param.use_annealing or param.annealing_snapshot_path:
            self.frequency = param.monocyte_recruitment_interval
        else:
            # AnnealingSteppable retargets at _end_mcs
            self.frequency = param.annealing_total_mcs + param.field_settle_mcs
        return

    def step(self, mcs):
        if param.freeze_cells:
            return
        if mcs == 0:
            return 

        # Necrotic zone
        wound_width = int(self.dim.x * param.wound_width_pct / 100)
        wound_depth = int(self.dim.y * param.wound_depth_pct / 100)
        has_necrotic_zone = wound_width >= 1 and wound_depth >= 1
        if has_necrotic_zone:
            x_centre = self.dim.x / 2.0
            k = wound_depth / ((wound_width / 2.0) ** 2)
            y_base = self.dim.y - 1 - wound_depth

        max_attempts = 20
        for _ in range(param.monocyte_recruitment_count):
            for _attempt in range(max_attempts):
                x = random.randint(0, self.dim.x - 1)
                y = random.randint(0, self.dim.y - 1)
                if has_necrotic_zone and y > y_base + k * (x - x_centre) ** 2:
                    continue
                if not self.cell_field[x, y, 0]:
                    new_mono = self.new_cell(self.MONOCYTE)
                    self.cell_field[x, y, 0] = new_mono
                    new_mono.targetVolume = param.Mac_TarVol
                    new_mono.lambdaVolume = param.lambda_volume
                    new_mono.targetSurface = param.Mac_TarSur
                    new_mono.lambdaSurface = param.lambda_surface
                    new_mono.dict["birth_mcs"]    = mcs
                    new_mono.dict["initial_age"]  = 0
                    new_mono.dict["lifespan_mcs"] = param.lifespanMon
                    assign_chemotaxis(new_mono, self)
                    break

    def finish(self):
        return

    def on_stop(self):
        return
    
mesh = Grid2D(dx=param.dx, dy=param.dy, nx=param.nx, ny=param.ny)
cellpresentm1 = CellVariable(name="cellpresentm1", mesh=mesh, value=0.0)
cellpresentm2 = CellVariable(name="cellpresentm2", mesh=mesh, value=0.0)
cellpresentmyo = CellVariable(name="cellpresentmyo", mesh=mesh, value=0.0)
cellpresentdead = CellVariable(name="cellpresentdead", mesh=mesh, value=0.0)
fields = [CellVariable(name="solution variable", mesh=mesh, value=0.0) for _ in range(5)]

# Static necrotic-zone PI override
_necrotic_pi_static = None


class FiPySteppable(SteppableBasePy):
    """FiPy-solved reaction-diffusion for MMP/PDGF/AI/PI/DAMPS (replaces CC3D's DiffusionSolverFE
    for these fields). mesh/cellpresent*/fields are module-level, matching Korkmaz/Endothelial's
    own structure. Disabled during Phase-1 establishment (no wound yet); the mcs<establishment_mcs
    guard in step() is what actually suppresses this, since CC3D fires step() at mcs=0 regardless
    of frequency.
    """

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        global _fipy_steppable
        _fipy_steppable = self

    def start(self):
        self.create_scalar_field_py("MMP")

        fileHandle, outputFolder = self.open_file_in_simulation_output_folder("datafiles/doctext.txt", "w")
        fileHandle.close()
        fileDirx = os.path.dirname(os.path.abspath(outputFolder))
        self._tmp_dir = os.path.join(fileDirx, "TMP")
        os.makedirs(self._tmp_dir, exist_ok=True)
        dump.write(fileDirx, 'foldername.dat')
        dump.write(mesh, os.path.join(self._tmp_dir, 'mesh.dat'))

        if not param.use_annealing or param.annealing_snapshot_path:
            self.frequency = param.fipy_interval
        else:
            # AnnealingSteppable retargets to param.fipy_interval at _end_mcs
            self.frequency = param.annealing_total_mcs + param.field_settle_mcs
        return

    def step(self, mcs):
        global fields

        # pre-wound establishment
        if param.use_annealing and not param.annealing_snapshot_path and mcs < param.establishment_mcs:
            return

        # Full pixel footprint per secreting cell
        interval_scale = param.secretion_interval / param.fipy_interval
        mac_weight = param.cells_per_agent / param.Mac_TarVol / interval_scale
        myo_weight = param.cells_per_agent / param.Myofib_TarVol / interval_scale
        cell_field = self.cell_field

        # Reset to 0 after use each step
        for x in range(param.nx):
            for y in range(param.ny):
                cell = cell_field[x, y, 0]
                if cell is None:
                    continue
                pos = x + y * param.nx
                if not is_annealing:
                    if cell.type == self.MACROPHAGE1:
                        cellpresentm1[pos] = mac_weight
                    elif cell.type == self.MACROPHAGE2:
                        cellpresentm2[pos] = mac_weight
                    elif cell.type == self.MYOFIBROBLAST:
                        cellpresentmyo[pos] = myo_weight
                if cell.type == self.DEADCELLS and cell.volume > 0:
                    cellpresentdead[pos] = param.cells_per_agent / cell.volume / interval_scale

        if param.use_parallel_solver:
            # Snellius: dump field values + presence footprints, spawn the MPI/PETSc solver
            # (blocking), read the solved fields back — round-trips `fields` through disk instead
            # of memory, matching Korkmaz's endothelialSteppables pattern.
            dump.write(fields[0], os.path.join(self._tmp_dir, 'signal_mmp.dat'))
            dump.write(fields[1], os.path.join(self._tmp_dir, 'signal_pdgf.dat'))
            dump.write(fields[2], os.path.join(self._tmp_dir, 'signal_ai.dat'))
            dump.write(fields[3], os.path.join(self._tmp_dir, 'signal_pi.dat'))
            dump.write(fields[4], os.path.join(self._tmp_dir, 'signal_damps.dat'))
            dump.write(cellpresentm1,   os.path.join(self._tmp_dir, 'cellpresentm1.dat'))
            dump.write(cellpresentm2,   os.path.join(self._tmp_dir, 'cellpresentm2.dat'))
            dump.write(cellpresentmyo,  os.path.join(self._tmp_dir, 'cellpresentmyo.dat'))
            dump.write(cellpresentdead, os.path.join(self._tmp_dir, 'cellpresentdead.dat'))

            
            solver_script = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pdesolvertest.py')
            subprocess.call(f'mpirun -np {param.n_solver_procs} python3 {solver_script}', shell=True)

            fields = [dump.read(os.path.join(self._tmp_dir, 'signal_mmp.dat')),
                      dump.read(os.path.join(self._tmp_dir, 'signal_pdgf.dat')),
                      dump.read(os.path.join(self._tmp_dir, 'signal_ai.dat')),
                      dump.read(os.path.join(self._tmp_dir, 'signal_pi.dat')),
                      dump.read(os.path.join(self._tmp_dir, 'signal_damps.dat'))]
        else:
            fields = tester(cellpresentm1, cellpresentm2, cellpresentmyo, cellpresentdead, fields, mesh)

        # fields order: (MMP, PDGF, AI, PI, DAMPS)
        mmp_arr   = np.maximum(np.reshape(np.asarray(fields[0].value), (param.nx, param.ny), order="F"), 0.0)
        pdgf_arr  = np.maximum(np.reshape(np.asarray(fields[1].value), (param.nx, param.ny), order="F"), 0.0)
        ai_arr    = np.maximum(np.reshape(np.asarray(fields[2].value), (param.nx, param.ny), order="F"), 0.0)
        pi_arr    = np.maximum(np.reshape(np.asarray(fields[3].value), (param.nx, param.ny), order="F"), 0.0)
        damps_arr = np.maximum(np.reshape(np.asarray(fields[4].value), (param.nx, param.ny), order="F"), 0.0)

        # While is_annealing, read the hand-specified _necrotic_pi_static array into self.field.PI
        if is_annealing and _necrotic_pi_static is not None:
            pi_arr = _necrotic_pi_static
        self.field.MMP[:] = mmp_arr.reshape((param.nx, param.ny, 1))
        _np_to_solver_field(self.field.PDGF,  pdgf_arr,  param.nx, param.ny)
        _np_to_solver_field(self.field.AI,    ai_arr,    param.nx, param.ny)
        _np_to_solver_field(self.field.PI,    pi_arr,    param.nx, param.ny)
        _np_to_solver_field(self.field.DAMPS, damps_arr, param.nx, param.ny)
        # Mirror for PlotSteppable (means/maxes read _signal_np regardless of field type).
        global _signal_np
        _signal_np = {"PI": pi_arr, "AI": ai_arr, "PDGF": pdgf_arr, "DAMPS": damps_arr}

        # Wipe cell presence for the next firing
        cellpresentm1[:] = 0
        cellpresentm2[:] = 0
        cellpresentmyo[:] = 0
        cellpresentdead[:] = 0
        return

    def finish(self):
        return

    def on_stop(self):
        return


class ECMSteppable(SteppableBasePy):
    """Collagen I/III lifecycle: cell-type-split deposition, MMP-driven sigmoidal degradation, lattice
    threshold rebuild, and presence visualization sync.
    Disabled during annealing+field-settle (deposition never fires before biology_is_active, so
    degradation on all-zero arrays is a no-op until then) — retargeted to 1 by AnnealingSteppable at
    _end_mcs, same pattern as RecruitmentSteppable/MitosisSteppable.
    """

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        global _ecm_steppable
        _ecm_steppable = self

    def start(self):
        # Player fields for visualisation only
        self.create_scalar_field_py("Col1")
        self.create_scalar_field_py("Col3")
        self._mmp_arr = np.empty((self.dim.x, self.dim.y))
        if not param.use_annealing or param.annealing_snapshot_path:
            self.frequency = 1
        else:
            self.frequency = param.annealing_total_mcs + param.field_settle_mcs 
        return

    def step(self, mcs):
        global col1_conc, col3_conc
        nx, ny = self.dim.x, self.dim.y
        field_MMP = self.field.MMP
        field_DAMPS = self.field.DAMPS

        # Deposition (every 50 MCS, once biology is active) into the collagen I/III pixel arrays
        if mcs % 50 == 0 and biology_is_active(mcs):
            for cell in self.cell_list_by_type(self.FIBROBLAST, self.MYOFIBROBLAST):
                DAMPS_conc = field_DAMPS[int(cell.xCOM), int(cell.yCOM), int(cell.zCOM)]
                if DAMPS_conc < param.inh_DAMPS_ECM:
                    if cell.type == self.FIBROBLAST:
                        amount, col1_frac = param.fib_ECM_secretion, param.fib_col1_frac
                    else:
                        amount, col1_frac = param.mfib_ECM_secretion, param.myo_col1_frac
                    a1 = amount * col1_frac
                    a3 = amount * (1.0 - col1_frac)
                    for ptd in self.get_cell_pixel_list(cell):
                        col1_conc[ptd.pixel.x, ptd.pixel.y] += a1
                        col3_conc[ptd.pixel.x, ptd.pixel.y] += a3

        # MMP-driven degradation (every MCS)
        mmp_arr = self._mmp_arr
        mmp_arr[:, :] = np.asarray(field_MMP[0:nx, 0:ny, 0])
        deg = 1.0 / (1.0 + np.exp(-param.sigmoid_a * (param.MMP_scale * mmp_arr - param.sigmoid_b)))
        col1_conc -= param.k_max_col1 * deg
        col3_conc -= param.k_max_col3 * deg
        np.maximum(col1_conc, 0.0, out=col1_conc)
        np.maximum(col3_conc, 0.0, out=col3_conc)

        # Total collagen only for the lattice threshold (readout).
        total = col1_conc + col3_conc

        # Lattice threshold rebuild
        if mcs % param.ecm_construction_interval == 0:
            ecm_grid[:, :] = total >= 1

        # Collagen I/III visualisation into the Player fields.
        if mcs % 50 == 0:
            self.field.Col1[0:nx, 0:ny, 0] = col1_conc
            self.field.Col3[0:nx, 0:ny, 0] = col3_conc

        # --- ECM presence visualization sync (ECMPresence = create_scalar_field_py → bulk write) ---
        if mcs % param.ecm_vis_interval == 0:
            ecm_vis_field[0:nx, 0:ny, 0] = ecm_grid.astype(np.float64)
        return

    def finish(self):
        return 
        
    def on_stop(self):
        return



class ClearSteppable(SteppableBasePy):
    """Cell death and removal:
    - boundary death (cells reaching the deeper tissue edge)
    - age-based death (lifespan_mcs exceeded)
    - phagocytosis of dead cells by M1 macrophages
    Disabled during annealing via frequency (same pattern as RecruitmentSteppable/
    MitosisSteppable) — retargeted to 1 by AnnealingSteppable at _field_mcs. Boundary death is
    gated on bare `is_annealing`, which since the 2026-07-28 redesign (part C) only flips False at
    _end_mcs, so boundary death now waits for the field-settle window to finish too — deliberate:
    cells shouldn't be culled for touching a wall while they are still settling. Age-death/phago
    gate internally on biology_is_active(), unchanged.
    """

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        global _clear_steppable
        _clear_steppable = self

    def start(self):
        if not param.use_annealing or param.annealing_snapshot_path:
            self.frequency = 1
        else:
            # AnnealingSteppable retargets to 1 at _field_mcs
            self.frequency = param.annealing_total_mcs
        return 
        
    def step(self, mcs):
        if param.freeze_cells:
            return
        global cnt_death_fib, cnt_death_myofib, cnt_death_mono, cnt_death_RM, cnt_death_M1, cnt_death_M2, cnt_death_boundary, cnt_phago_dead

        to_delete = []

        # Remove cells that leave the tissue domain
        if not is_annealing:
            for cell in self.cell_list:
                if cell.yCOM <= 0 or cell.xCOM <= 0 or cell.xCOM >= self.dim.x - 1:
                    to_delete.append(cell)
                    cnt_death_boundary += 1
        
        if mcs % param.ecm_vis_interval == 0 and biology_is_active(mcs):
            for cell in self.cell_list_by_type(
                self.FIBROBLAST,
                self.MYOFIBROBLAST,
                self.MONOCYTE,
                self.RMACROPHAGE,
                self.MACROPHAGE1,
                self.MACROPHAGE2):

                lifespan = cell.dict.get("lifespan_mcs")
                if lifespan is None:
                    continue
                age = cell.dict["initial_age"] + (mcs - int(cell.dict["birth_mcs"]))
                if age >= lifespan:
                    to_delete.append(cell)
                    if cell.type == self.FIBROBLAST:
                        cnt_death_fib += 1
                    elif cell.type == self.MYOFIBROBLAST:
                        cnt_death_myofib += 1
                    elif cell.type == self.MONOCYTE:
                        cnt_death_mono += 1
                    elif cell.type == self.RMACROPHAGE:
                        cnt_death_RM += 1
                    elif cell.type == self.MACROPHAGE1:
                        cnt_death_M1 += 1
                    elif cell.type == self.MACROPHAGE2:
                        cnt_death_M2 += 1

            seen_for_phago = set()
            for cell in self.cell_list_by_type(self.MACROPHAGE1):
                for neighbor, common_surface_area in self.get_cell_neighbor_data_list(cell):
                    if neighbor is None:
                        continue
                    if neighbor.type == self.DEADCELLS and random.random() < param.p_phago:
                        if neighbor.id not in seen_for_phago:
                            to_delete.append(neighbor)
                            cnt_phago_dead += 1
                            seen_for_phago.add(neighbor.id)

        seen_ids = set()
        for cell in to_delete:
            if cell is None:
                continue
            if not hasattr(cell, "id"):
                continue
            if cell.id in seen_ids:
                continue
            seen_ids.add(cell.id)
            if cell.volume <= 0:
                self.deleteCell(cell)
                continue
            cell.targetVolume = 0
            self.deleteCell(cell)
    
    def finish(self):
        return 
        
    def on_stop(self):
        return
    

class GhostCleanupSteppable(SteppableBasePy):
    """Delete ghost cells left over from failed mitosis divisions.
    Runs every MCS (frequency=1, unconditional, regardless of phase) — ghosts
    can appear at any MCS via MitosisSteppable.update_attributes(), and
    deleteCell is unsafe to call from inside the mitosis callback itself, so
    cleanup is deferred here to the start of the next step().
    """
    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def start(self):
        return

    def step(self, mcs):
        for ghost in _mitosis_ghost_cells:
            if ghost.volume <= 0:
                self.deleteCell(ghost)
            else:
                ghost.targetVolume = 0
                self.deleteCell(ghost)
        _mitosis_ghost_cells.clear()

    def finish(self):
        return

    def on_stop(self):
        return
    

class MitosisSteppable(MitosisSteppableBase):
    """Handle cell division
    - periodically scan cell population and select cells ready for mitosis
    Disabled during annealing via frequency (same pattern as
    RecruitmentSteppable). Decides its own initial frequency in start()
    rather than depending solely on AnnealingSteppable, so it still activates
    correctly when annealing is skipped or a snapshot is loaded (AnnealingSteppable
    disables itself entirely in both those cases and never fires _field_mcs)."""
    def __init__(self, frequency=1):
        MitosisSteppableBase.__init__(self, frequency)
        
        # Reset instance, so frequency=1 does not overrule
        global _mitosis_steppable
        _mitosis_steppable = self
        
        # parent child position will be randomised between mitosis events
        self.set_parent_child_position_flag(0)


    def start(self):
        if not param.use_annealing or param.annealing_snapshot_path:
            self.frequency = 1
        else:
            self.frequency = param.annealing_total_mcs + param.field_settle_mcs  # AnnealingSteppable retargets to 1 at _end_mcs

    def step(self, mcs):
        if param.freeze_cells:
            return  # decay experiment: no mitosis (constant count)
        if mcs == 0:
            return
        self._current_mcs = mcs
        cells_to_divide = [
            cell for cell in self.cell_list_by_type(self.FIBROBLAST, self.MYOFIBROBLAST)
            if (cell.type == self.FIBROBLAST    and cell.volume >= 2 * param.Fib_TarVol) or
                (cell.type == self.MYOFIBROBLAST and cell.volume >= 2 * param.Myofib_TarVol)
        ]
        # One random division per MCS
        if cells_to_divide:
            self.divide_cell_along_major_axis(random.choice(cells_to_divide))

    def update_attributes(self):
        type_lifespan = {
            self.FIBROBLAST:    param.lifespanFib,
            self.MYOFIBROBLAST: param.lifespanMyo,
        }
        type_vol = {
            self.FIBROBLAST:    param.Fib_TarVol,
            self.MYOFIBROBLAST: param.Myofib_TarVol,
        }
        type_sur = {
            self.FIBROBLAST:    param.Fib_TarSur,
            self.MYOFIBROBLAST: param.Myofib_TarSur,
        }

        # Check to see if division fails, outputted in csv
        global cnt_mitosis_attempt_fib, cnt_mitosis_attempt_myofib
        global cnt_mitosis_fail_fib, cnt_mitosis_fail_myofib

        if self.parent_cell.type == self.FIBROBLAST:
            cnt_mitosis_attempt_fib += 1
        elif self.parent_cell.type == self.MYOFIBROBLAST:
            cnt_mitosis_attempt_myofib += 1

        self.child_cell.type = self.parent_cell.type
        child_ok = self.child_cell.volume > 0

        if not child_ok:
            if self.parent_cell.type == self.FIBROBLAST:
                cnt_mitosis_fail_fib += 1
            elif self.parent_cell.type == self.MYOFIBROBLAST:
                cnt_mitosis_fail_myofib += 1
            self.parent_cell.targetVolume  = type_vol[self.parent_cell.type]
            self.parent_cell.targetSurface = type_sur[self.parent_cell.type]
            _mitosis_ghost_cells.append(self.child_cell)
            return

        # Child: new biological entity — clock starts at division MCS
        self.child_cell.dict["birth_mcs"]    = self._current_mcs
        self.child_cell.dict["initial_age"]  = 0
        self.child_cell.dict["lifespan_mcs"] = type_lifespan[self.child_cell.type]
        self.child_cell.targetVolume         = type_vol[self.child_cell.type]
        self.child_cell.targetSurface        = type_sur[self.child_cell.type]
        self.child_cell.lambdaVolume         = param.lambda_volume
        self.child_cell.lambdaSurface        = param.lambda_surface

        # Parent: keeps birth_mcs, initial_age, lifespan_mcs — only mechanics reset
        self.parent_cell.targetVolume        = type_vol[self.parent_cell.type]
        self.parent_cell.targetSurface       = type_sur[self.parent_cell.type]
        self.parent_cell.lambdaVolume        = param.lambda_volume
        self.parent_cell.lambdaSurface       = param.lambda_surface

        assign_chemotaxis(self.parent_cell, self)
        assign_chemotaxis(self.child_cell, self)

        global cnt_mitosis_fib, cnt_mitosis_myofib
        if self.child_cell.type == self.FIBROBLAST:
            cnt_mitosis_fib += 1
        elif self.child_cell.type == self.MYOFIBROBLAST:
            cnt_mitosis_myofib += 1


class SecretionSteppable(SteppableBasePy):
    """Define secretion/production of fields and ECM"""

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)
        global _secretion_steppable
        _secretion_steppable = self

    def start(self):
        if not param.use_annealing or param.annealing_snapshot_path:
            self.frequency = param.secretion_interval
        else:
            # AnnealingSteppable retargets to param.secretion_interval at _field_mcs
            self.frequency = param.annealing_total_mcs

    def step(self, mcs):
        return


class SnapshotSaverSteppable(SteppableBasePy):
    """Manually save annealing snapshot - call from CC3D player or add to simulation.

    Usage: Add to XML or uncomment in burn_woundSteppables.py to enable.
    Saves to Model/Simulation/annealing_snapshot.npz at specified MCS.
    """

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    def step(self, mcs):
        # Only run once at MCS = establishment_mcs + annealing_mcs
        if mcs != param.establishment_mcs + param.annealing_mcs:
            return

        # Find the wound steppable to get cell/field data
        wound = globals().get("_wound_steppable")
        if wound is None:
            return

        save_annealing_snapshot(wound)