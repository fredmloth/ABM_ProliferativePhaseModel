"""
Run ONE burn-wound simulation in an isolated sandbox, with a per-run parameter set.

This is the unit of across-run parallelism (see README.md): each call copies Model/ into
its own directory, patches the copied Parameters.py with the run's overrides, runs CC3D
headless (serial solver), and returns where the results landed. Runs never share state, so
many run_one() calls can execute in parallel with near-linear scaling.

Isolation facts this relies on (verified against the codebase):
  - burn_wound.cc3d references its files as "Simulation/..." → the whole Model/ dir is copied
    and --current-dir points at the copy.
  - PlotSteppable writes to Path(__file__).parent.parent.parent/"Results" → inside a copy that
    resolves to <rundir>/Results, so each run's CSVs are isolated even if timestamps collide.
"""
import os
import re
import json
import shutil
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent          # .../codes
CC3D_PYTHON = os.environ.get("CC3D_PYTHON", str(Path.home() / "CompuCell3D/miniconda3/bin/python"))
WORKROOT = Path(os.environ.get("RUN_WORKROOT", REPO / "ParallelRuns" / "_runs"))

_IGNORE = shutil.ignore_patterns("__pycache__", "*.pyc", ".DS_Store", "output", "_runs")


def _apply_overrides(params_py: Path, overrides: dict):
    """Append overrides to the copied Parameters.py. Later assignments win, so leaf constants
    (Dmmp, secretion rates, thresholds, ...) are overridden cleanly. NOTE: values *derived* from
    a base constant earlier in the file (e.g. cells_per_agent from vox_to_um) are NOT recomputed
    — override the derived value directly if you need to sweep it. use_parallel_solver is forced
    False so sweeps spend cores on many runs, not on one run's MPI solver."""
    lines = ["\n\n# --- injected by ParallelRuns/run_one.py ---",
             "use_parallel_solver = False"]
    for k, v in overrides.items():
        lines.append(f"{k} = {v!r}")
    # Seed the Python RNGs at Parameters import time (runs before any steppable start()), so
    # differentiation/placement/mitosis randomness is reproducible. The CC3D lattice RNG is a
    # SEPARATE generator seeded via the XML — see _set_xml_seed().
    if overrides.get("seed") is not None:
        s = int(overrides["seed"])
        lines += ["import random as _seed_random, numpy as _seed_numpy",
                  f"_seed_random.seed({s})",
                  f"_seed_numpy.random.seed({s})"]
    with open(params_py, "a") as f:
        f.write("\n".join(lines) + "\n")


def _set_xml_seed(xml_path: Path, seed: int):
    """Insert/replace <RandomSeed> in the copied XML's <Potts> block so the CPM lattice RNG
    (separate from Python's random/numpy) is reproducible too. CC3D reads this at Potts init."""
    text = xml_path.read_text()
    tag = f"<RandomSeed>{int(seed)}</RandomSeed>"
    if "<RandomSeed>" in text:
        text = re.sub(r"<RandomSeed>.*?</RandomSeed>", tag, text)
    else:
        text = text.replace("<Potts>", "<Potts>\n      " + tag, 1)
    xml_path.write_text(text)


def _set_xml_grid_steps(xml_path: Path, nx=None, ny=None, steps=None):
    """Patch the XML <Dimensions> (CPM lattice size — must match the nx/ny Parameters override, else
    the fields and the FiPy mesh disagree) and <Steps> (run length). Parameters can't reach the XML."""
    text = xml_path.read_text()
    if nx is not None:
        text = re.sub(r'(<Dimensions[^>]*\bx=")\d+(")', rf'\g<1>{int(nx)}\g<2>', text)
    if ny is not None:
        text = re.sub(r'(<Dimensions[^>]*\by=")\d+(")', rf'\g<1>{int(ny)}\g<2>', text)
    if steps is not None:
        text = re.sub(r'<Steps>\d+</Steps>', f'<Steps>{int(steps)}</Steps>', text)
    xml_path.write_text(text)


def _set_xml_processors(xml_path: Path, n):
    """Patch the XML <NumberOfProcessors> (Potts-kernel core count) — Parameters can't reach the XML."""
    text = xml_path.read_text()
    text = re.sub(r'<NumberOfProcessors>\d+</NumberOfProcessors>',
                  f'<NumberOfProcessors>{int(n)}</NumberOfProcessors>', text)
    xml_path.write_text(text)


def run_one(overrides: dict, run_id: str, timeout=None, keep=True, model_dir=None):
    """Run one simulation. Returns a dict with run_id, returncode, results_dir, and fitness.
    `overrides`: {parameter_name: value} applied on top of Parameters.py.
    `keep`: if False, delete the sandbox copy after extracting results (saves disk in big sweeps).
    `model_dir`: path to the Model/ directory to copy from (str or Path, absolute or relative to
    REPO). Defaults to REPO/"Model" — every existing caller is unaffected. Lets calibration
    variants (see calibration_*/config.py's MODEL_DIR) point at their own self-contained
    Model/variant_*/ instead of the shared baseline."""
    rundir = WORKROOT / run_id
    if rundir.exists():
        shutil.rmtree(rundir)
    src = Path(model_dir) if model_dir is not None else REPO / "Model"
    if not src.is_absolute():
        src = REPO / src
    shutil.copytree(src, rundir / "Model", ignore=_IGNORE)

    _apply_overrides(rundir / "Model" / "Simulation" / "Parameters.py", overrides)
    if overrides.get("seed") is not None:
        _set_xml_seed(rundir / "Model" / "Simulation" / "burn_wound.xml", overrides["seed"])
    if overrides.get("nx") is not None or overrides.get("steps") is not None:
        _set_xml_grid_steps(rundir / "Model" / "Simulation" / "burn_wound.xml",
                            nx=overrides.get("nx"), ny=overrides.get("ny"), steps=overrides.get("steps"))
    if overrides.get("number_of_processors") is not None:
        _set_xml_processors(rundir / "Model" / "Simulation" / "burn_wound.xml",
                            overrides["number_of_processors"])

    cc3d = rundir / "Model" / "burn_wound.cc3d"
    proc = subprocess.run(
        [CC3D_PYTHON, "-m", "cc3d.run_script",
         "-i", str(cc3d),
         "--current-dir", str(rundir / "Model"),
         "-o", str(rundir / "output")],
        capture_output=True, text=True, timeout=timeout)

    results_dir = rundir / "Results"
    fitness = fitness_from(results_dir) if proc.returncode == 0 else None

    result = {"run_id": run_id, "returncode": proc.returncode,
              "results_dir": str(results_dir), "fitness": fitness,
              "stderr_tail": proc.stderr[-2000:] if proc.returncode != 0 else ""}

    if not keep:
        # keep the results, drop the bulky Model copy
        shutil.rmtree(rundir / "Model", ignore_errors=True)
    return result


def fitness_from(results_dir: Path):
    """Delegate to the calibration objective (scalar to minimize + observables). The calibration/
    package is local-only (never deployed to Snellius — see calibration plan's Global Constraints),
    so callers that don't need scoring (e.g. decay_sweep.py) must not be broken by its absence."""
    try:
        from calibration.objective import fitness_from as _obj
    except ImportError:
        return None
    return _obj(results_dir)


if __name__ == "__main__":
    # smoke test: one run with default params
    r = run_one({}, "smoke_0")
    print(r)
