"""CMA-ES ask/evaluate/tell loop. Works in normalized [0,1]^d space, de-normalizing to the
parameter bounds. Every evaluation is logged to ensemble.csv. Each candidate is scored as the
mean fitness over N_SEEDS replicate runs (the model is stochastic)."""
import csv
import numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import cma
from . import config as C
from .objective import fitness_from, PENALTY

def denorm(x_norm):
    """Normalized [0,1]^d vector → parameter override dict (ints rounded, bounds clamped)."""
    ov = {}
    for i, name in enumerate(C.FREE_PARAMS):
        lo, hi = C.BOUNDS[name]
        xi = min(1.0, max(0.0, float(x_norm[i])))
        v = lo + xi * (hi - lo)
        if name in C.INT_PARAMS:
            v = int(round(v))
        ov[name] = v
    return ov

def _default_evaluate(x_norm, run_one_fn, gen, cand, writer, ens_file):
    """Real evaluation: run_one over N_SEEDS, mean fitness, log each seed to the ensemble.
    Flushes after every row — each run takes minutes, so a crash must not lose completed evals."""
    ov = denorm(x_norm)
    fits = []
    for seed in C.SEEDS[:C.N_SEEDS]:
        overrides = {**C.FIXED_OVERRIDES, **ov, "seed": seed, "steps": C.RUN_STEPS}
        run_id = f"cma_g{gen}_c{cand}_s{seed}"
        r = run_one_fn(overrides, run_id, keep=False)
        if r.get("returncode", 1) != 0:
            fit, obs = PENALTY, None
        else:
            fit, obs = fitness_from(Path(r["results_dir"]))
        fits.append(fit)
        writer.writerow({"gen": gen, "cand": cand, "seed": seed, "fitness": fit,
                         **ov, **(obs or {})})
        ens_file.flush()
    return float(np.mean(fits))

def _eval_task(args):
    """Top-level (picklable) worker for one (gen, cand, seed) evaluation — used by the parallel
    path so ProcessPoolExecutor can ship it to a subprocess."""
    x_norm, run_one_fn, gen, cand, seed = args
    ov = denorm(x_norm)
    overrides = {**C.FIXED_OVERRIDES, **ov, "seed": seed, "steps": C.RUN_STEPS}
    run_id = f"cma_g{gen}_c{cand}_s{seed}"
    r = run_one_fn(overrides, run_id, keep=False)
    if r.get("returncode", 1) != 0:
        fit, obs = PENALTY, None
    else:
        fit, obs = fitness_from(Path(r["results_dir"]))
    return {"gen": gen, "cand": cand, "seed": seed, "fitness": fit, **ov, **(obs or {})}

def run_calibration(run_one_fn=None, evaluate_fn=None, out_dir=None, max_workers=None, popsize=None):
    """Run the CMA-ES loop. If `evaluate_fn(x_norm)->(fitness, observables)` is given it is used
    directly (for tests, no CC3D); otherwise each candidate is run through `run_one_fn` over seeds.
    `max_workers`: when set (and evaluate_fn is None), dispatch each generation's (candidate, seed)
    evaluations concurrently via ProcessPoolExecutor. CMA-ES's ask/tell cycle is sequential ACROSS
    generations, so useful concurrency is capped at popsize*N_SEEDS per generation regardless of
    max_workers — see docs discussion 2026-07-23.
    `popsize`: override CMA-ES's default population (4 + floor(3*ln(d))) — e.g. for a tiny smoke test."""
    out_dir = Path(out_dir or (Path(__file__).parent / "_calib_out"))
    out_dir.mkdir(parents=True, exist_ok=True)
    ens_path = out_dir / "ensemble.csv"
    # NOTE: the DictWriter below uses extrasaction="ignore", so any observable key NOT listed here
    # is silently dropped from ensemble.csv rather than raising. Every new key added to
    # objective.fitness_from()'s observables dict must be added here too.
    fieldnames = (["gen", "cand", "seed", "fitness"] + C.FREE_PARAMS +
                  ["mac_peak_count", "mac_peak_day", "myofib_marg_peak_count",
                   "final_n_fib", "final_n_myofib", "sse_mac", "sse_myo",
                   # Range-penalty diagnostics (2026-07-28). mac_fold_ratio / myofib_marg_fold_ratio
                   # near 1.0 = a flat candidate; targets are 3.917 and 9.635 respectively.
                   "sse_range_mac", "sse_range_myo",
                   "mac_fold_ratio", "myofib_marg_fold_ratio",
                   "sse_width", "sse_range_width", "width_fold_ratio",
                   "final_necrotic_width_mm",
                   "probe"])
    ens_file = open(ens_path, "w", newline="")
    writer = csv.DictWriter(ens_file, fieldnames=fieldnames, extrasaction="ignore")
    writer.writeheader()

    opts = {"bounds": [0, 1], "maxiter": C.MAX_GENERATIONS, "verbose": -9}
    if popsize is not None:
        opts["popsize"] = int(popsize)
    es = cma.CMAEvolutionStrategy([0.5] * len(C.FREE_PARAMS), C.CMA_SIGMA0, opts)
    gen = 0
    while not es.stop():
        X = es.ask()
        fits = []
        if evaluate_fn is not None:
            for cand, x in enumerate(X):
                f, obs = evaluate_fn(x)
                writer.writerow({"gen": gen, "cand": cand, "seed": 0, "fitness": f,
                                 **denorm(x), **(obs or {})})
                ens_file.flush()
                fits.append(f)
        elif max_workers:
            tasks = [(x, run_one_fn, gen, cand, seed)
                     for cand, x in enumerate(X) for seed in C.SEEDS[:C.N_SEEDS]]
            per_cand = {cand: [] for cand in range(len(X))}
            with ProcessPoolExecutor(max_workers=max_workers) as pool:
                for row in pool.map(_eval_task, tasks):
                    writer.writerow(row)
                    ens_file.flush()
                    per_cand[row["cand"]].append(row["fitness"])
            fits = [float(np.mean(per_cand[c])) for c in range(len(X))]
        else:
            for cand, x in enumerate(X):
                f = _default_evaluate(x, run_one_fn, gen, cand, writer, ens_file)
                fits.append(f)
        es.tell(X, fits)
        gen += 1
    ens_file.close()

    best_norm = list(es.result.xbest)
    return {"best_norm": best_norm, "best_params": denorm(best_norm),
            "best_fitness": float(es.result.fbest), "ensemble_csv": str(ens_path)}

if __name__ == "__main__":
    import sys, os
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # ParallelRuns
    from run_one import run_one
    res = run_calibration(run_one_fn=run_one)
    print("Best fitness:", res["best_fitness"])
    print("Best params:", res["best_params"])
    print("Ensemble:", res["ensemble_csv"])
