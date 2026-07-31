"""Model parameters for the burn-wound CC3D simulation: grid/rescale, CPM cell mechanics,
FiPy field diffusion/secretion/decay, differentiation sigmoids, and the annealing/init schedule.
"""

# voxel size = true_size/nx; 1 MCS = 27 seconds

import os
import json

nx = 200
ny = 200
dx = 1.
dy = 1.

# true_size: domain width (cm)
true_size = 1 # in cm
lineconv = true_size/nx # cm per voxel
areaconv = true_size**2/nx**2 # cm^2 per voxel^2

fipy_duration = int(1)
s_mcs = 60
h_mcs = 1/60
fipy_interval = 50

# Coarser FiPy cadence during annealing/settle
fipy_interval_annealing = 200

# FiPy solve dispatch: False = in-process pdetest.tester(); 
# True = spawn MPI pdesolvertest.py via a TMP dump/read round-trip
use_parallel_solver = False
n_solver_procs = 4 # MPI rank count for `mpirun -np`

# Y-min (deep-tissue) boundary sink coefficient
boundary_sink = 1e-5

# Decay-calibration "steady-state cells" mode. False for normal runs.
freeze_cells = False


# Macro-scale rescale
vox_to_um = lineconv * 1e4
_um_per_voxel_ref = 3
mcs_to_sec = 27
mcs_per_day = 86400 / mcs_to_sec # 3200 MCS/day
signals = 1

Fib_TarVol = (14/_um_per_voxel_ref)**2 # 21.8 voxels
Fib_TarSur = (14/_um_per_voxel_ref)*4 # 18.7 voxels
Myofib_TarVol = (18/_um_per_voxel_ref)**2 # 36 voxels
Myofib_TarSur = (18/_um_per_voxel_ref)*4 # 24 voxels
Mac_TarVol = (18/_um_per_voxel_ref)**2 # 36 voxels
Mac_TarSur = (18/_um_per_voxel_ref)*4 # 24 voxels

# CPM shape stiffness
lambda_volume  = 6.5
lambda_surface = 5.5

# Establishment-phase volume constraint
lambda_volume_anneal = 50.0

# Real biological cells represented by one CPM agent at full TarVol
cells_per_agent = (vox_to_um / _um_per_voxel_ref)**2

# Secretion coefficients pg/cell/firing 
M1_MMP_secretion = 0.028125 # 1800 ng/1e6 cells/24h
M2_MMP_secretion = 0.0546875 # 3500 ng/1e6 cells/24h (~1.94x M1, not exactly 2x)
M1_PI_secretion = 5.0e-5 # Korkmaz et al. IL-6+TNF-a combined
MYO_PDGF_secretion = 0.9 # Wang et al. 2017 PLOS ONE 10.1371/journal.pone.0176681, 2.4 pg/cell/hour
M2_PDGF_secretion = 1.796875e-06 # PMC4000280, 0.115 ng/1e6 cells/24h (was mislabeled as MYO's rate)
M2_AI_secretion = 5.078e-5 # Korkmaz et al. Il10 and TGF-b1 combined

#Diffusion
_areaconv_ref = (_um_per_voxel_ref * nx * 1e-4)**2 / nx**2
_Dainf_real = 67.8 * _areaconv_ref / mcs_to_sec
_Dpinf_real = 20.17 * _areaconv_ref / mcs_to_sec

_Dmmp_real_cm2s = 2.5e-9 # PMC4000280
_Dpdgf_real_cm2s = 1.0e-7 # Wang et al. 2017 PLOS ONE 10.1371/journal.pone.0176681, 10 um^2/s

Dmmp = _Dmmp_real_cm2s * mcs_to_sec / areaconv
Dpdgf = _Dpdgf_real_cm2s * mcs_to_sec / areaconv
Dainf = _Dainf_real * mcs_to_sec / areaconv
Dpinf = _Dpinf_real * mcs_to_sec / areaconv

#sigmoid function
sigmoid_a = 1
sigmoid_b = 4
sigmoid_base_rate = 0.1 # shared background/baseline rate constant

AI_scale = 1e5

# DAMPS scale for the M1->M2 inhibition sigmoid
DAMPS_scale = 4.0e4

# Chemotaxis (CC3D Chemotaxis plugin on the DiffusionSolverFE fields).
chemotaxis_lambda = 3000.0

# Saturation per field
chemotaxis_sat_PI = 8.2e-7   
chemotaxis_sat_AI = 2.8e-7 
chemotaxis_sat_PDGF = 1.2e-6
chemotaxis_sat_DAMPS = 1e-4
PI_scale = 1e6

mech_mcs_growth = 50 # MCS for growth steps
mech_mcs_diff = 200 # Keep a multiple of mech_mcs_growth

# cell volume maximums
fibroblast_max_volume = 2 * Fib_TarVol
myofibroblast_max_volume = 2 * Myofib_TarVol

# Cell growth
Gmax = 0.9 # Cheng et al.
PDGF_conc_halfmaxgrowth = 5e-9 # Sigma, STEMCELL, Bio-Techne/Raines

# ECM construction grid
ecm_construction_interval = 100 # MCS between ECM lattice update checks
ecm_vis_interval = 50 # MCS between ECM presence visualisation updates
plot_interval = 100 # MCS between CSV sample points


# Signal secretion firing interval (MCS)
secretion_interval = 50


monocyte_recruitment_interval = 100 # MCS between recruitment events
monocyte_recruitment_count = 11 # monocytes recruited per event (CMA-ES calibrated)

DAMPS_secretion = 5e-4 
_Ddamps_real = 350 * _areaconv_ref / mcs_to_sec
Ddamps = _Ddamps_real * mcs_to_sec / areaconv

# Phagocytosis, M1 macrophage removal of dead cells
p_phago = 0.062669 # CMA-ES calibrated

# ECM / collagen dynamics
fib_col1_frac = 0.5
myo_col1_frac = 0.8 
k_max_col1 = 0.02
k_max_col3 = 0.04 
MMP_scale  = 2.0e5 
inh_DAMPS_ECM = 1

# Decay (/MCS) per field
Dcmmp   = 0.0771
Dcpdgf  = 0.0739
Dcainf  = 0.0617
Dcpinf  = 0.0712
Dcdamps = 8e-6

# Wound geometry
wound_width_pct = 80
wound_depth_pct = 50
middle_strip_pct = 5



# Secretion coefficient
fib_ECM_secretion = 1
mfib_ECM_secretion = 2*fib_ECM_secretion 


lifespanFib = 100000 
lifespanMyo = 100000

lifespanMon = 3200 # 24 h = 86400 s / 27 s·MCS⁻¹
lifespanRM  = 22400 # ~7 days; Mulder et al.
lifespanM1  = 100000 # > max MCS 60001, immortal placeholder
lifespanM2  = 100000  # > max MCS 60001, immortal placeholder

# Sigmoid reaction weights (CMA-ES calibrated; locked parameter set, rangebase_scalesoff_late)
weight_m_to_m0       = 0.843953
weight_m0_to_m1_PI   = 0.973799
weight_m0_to_m1_AI   = 0.396256
weight_m1_to_m2      = 0.904181
weight_m1_to_m2_DAMPS = 0.103598
weight_f_to_mf       = 0.080372

# ====== Initialisation / Annealing ======
# Cell placement grid
cell_spacing = 8 # pixels between candidate placement positions

# pushes cells off lateral/bottom walls
wall_repulsion_range = 8
wall_repulsion_force = 10

# Cell type percentages (locked calibration composition, "late" preset)
pct_fib  = 35
pct_myo  = 20
pct_mono = 2
pct_RM   = 5
pct_M1   = 15
pct_M2   = 25

# Fraction [0,1] of the necrotic zone already cleared/healed at t=0 (locked "late" preset)
start_necrotic_healed = 0.20

# Static necrotic-zone PI override
necrotic_PI_seed = 1e-3
necrotic_PI_falloff_voxels = 60

# Field init maxima: unused by the sim (fields start flat 0.0), kept only because
# load_init_params()/tests still require the keys. Do not delete.
field_init_max_PI    = 1.0
field_init_max_AI    = 1.0
field_init_max_PDGF  = 1.0
field_init_max_MMP   = 1.0
field_init_max_DAMPS = 1.0


# Path to pre-computed init params (JSON, same schema as the hardcoded values below)
_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'Data')
init_params_path = os.path.join(_DATA_DIR, 'init_params.json')
# False = always use the hardcoded pct_*/field_init_max_* baseline below
# True = read init_params_path if present
use_init_params_json = False

# MCS after annealing before biological gates open
field_settle_mcs = 3500

# MCS after annealing ends before differentiation/recruitment/mitosis/ECM start
field_relax_mcs = 200

# Annealing, two-phase pre-simulation equilibration
use_annealing = True # False = wound zone applied immediately, no annealing
establishment_mcs = 500 # Phase 1: MCS at fixed high T for cells to reach target volume
annealing_mcs = 500 # Phase 2: MCS for temperature decrease after wound zone applied
annealing_total_mcs = establishment_mcs + annealing_mcs
annealing_start_T = 130 # T during Phase 1 and at start of Phase 2
annealing_end_T = 30 # T at end of Phase 2 (= normal simulation temperature)
annealing_step_size = 0.1 # temperature decrease per MCS in Phase 2
annealing_snapshot_path = None  # None = run fresh annealing; set to path to load snapshot

lattice_snapshot_days = []
lattice_snapshot_dir = None


def load_init_params(path=None):
    """Load cell type proportions and field init maxima from Data/init_params.json.
    Optional path argument overrides init_params_path (used in tests) and always loads from it,
    regardless of use_init_params_json — an explicit path is explicit intent. With no path, the
    default init_params_path is only read if use_init_params_json is True; otherwise (and if the
    file is missing) falls back to the hardcoded pct_*/field_init_max_* values below.
    Returns a dict consumed by WoundSteppable.start().
    """
    # Determine which path to use
    use_default_path = (path is None)
    p = path if path is not None else init_params_path

    # Try to load from JSON file
    if os.path.exists(p) and (not use_default_path or use_init_params_json):
        # Check read permission
        if not os.access(p, os.R_OK):
            raise PermissionError(f"Cannot read init_params.json at {p}")

        try:
            with open(p) as f:
                data = json.load(f)
        except json.JSONDecodeError as e:
            raise ValueError(f"init_params.json contains invalid JSON: {e}")

        # Validate required keys
        required_keys = {
            'pct_fib', 'pct_myo', 'pct_mono', 'pct_RM', 'pct_M1', 'pct_M2',
            'field_init_max_PI', 'field_init_max_AI', 'field_init_max_PDGF',
            'field_init_max_MMP', 'field_init_max_DAMPS'
        }
        missing = required_keys - set(data.keys())
        if missing:
            raise KeyError(f"init_params.json missing required keys: {missing}")

        return data

    # Only fall back if using default path; raise error for explicit path
    if not use_default_path:
        raise FileNotFoundError(f"init_params.json not found at {p}")

    # Fallback to hardcoded values for default path
    return {
        "pct_fib":            pct_fib,
        "pct_myo":            pct_myo,
        "pct_mono":           pct_mono,
        "pct_RM":             pct_RM,
        "pct_M1":             pct_M1,
        "pct_M2":             pct_M2,
        "field_init_max_PI":    field_init_max_PI,
        "field_init_max_AI":    field_init_max_AI,
        "field_init_max_PDGF":  field_init_max_PDGF,
        "field_init_max_MMP":   field_init_max_MMP,
        "field_init_max_DAMPS": field_init_max_DAMPS,
    }
