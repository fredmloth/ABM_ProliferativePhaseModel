"""
decay_check.py — decay-calibration decision helper.

After a run (steady-state cells, normalized secretion), this reads the field timeseries and,
per field, answers the two questions from the supervisor's protocol:
  1. Did the field reach STEADY STATE (plateaued), or is it still climbing?
  2. Should its decay constant go UP or DOWN (and by roughly what factor) to sit at the target?

Physics used: at steady state a linear decay term gives C_ss ∝ 1/decay (secretion in = decay·C
out), so to move C_ss toward a target you scale decay by (C_current / C_target). With decay = 0
the field cannot plateau against a constant source unless a boundary drain balances it, so a
"still climbing" verdict at decay 0 means either run longer or (the point of the experiment) add
decay.

Usage:
    python decay_check.py <field_means.csv> --target 1e-6 [--decay 0]
                          [--fields PI,AI,PDGF,MMP,DAMPS] [--tail 0.25] [--tol 0.02]
                          [--secretion 1e-5]

--target     desired steady-state magnitude (the "~1e-6" from the protocol). One value for all
             fields, or per-field as name=value pairs: --target MMP=1e-6,PI=2e-6
--decay      the decay constant(s) used in THIS run (0 for the baseline). Same syntax as --target.
--tail       fraction of the run treated as the "plateau window" for the steady-state test.
--tol        relative-drift threshold below which the tail counts as flat (steady state).
--secretion  the normalized secretion magnitude, only used to seed a first decay guess when the
             run had decay = 0 (initial guess ≈ secretion / target).
"""
import sys
import csv
import argparse


def _parse_kv(s, fields, default=None):
    """Parse '1e-6' (all fields) or 'MMP=1e-6,PI=2e-6' (per field) into {field: value}."""
    out = {f: default for f in fields}
    if s is None:
        return out
    if "=" not in s:
        v = float(s)
        return {f: v for f in fields}
    for pair in s.split(","):
        k, v = pair.split("=")
        out[k.strip()] = float(v)
    return out


def _linfit_slope(xs, ys):
    """Least-squares slope of ys vs xs (for the rising/falling/flat direction)."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    denom = sum((x - mx) ** 2 for x in xs)
    if denom == 0:
        return 0.0
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / denom


def analyse(csv_path, fields, targets, decays, tail, tol, secretion):
    """Print steady-state/direction verdicts and decay recommendations for each field."""
    rows = list(csv.DictReader(open(csv_path)))
    if not rows:
        print("empty CSV"); return
    mcs = [float(r["mcs"]) for r in rows]

    print(f"\n{'field':>6} {'steady?':>9} {'C_end':>12} {'target':>10} "
          f"{'tail_drift':>11} {'verdict':>8}  recommendation")
    print("-" * 100)
    for f in fields:
        series = [float(r[f]) for r in rows]
        # steady-state test over the tail window
        i0 = int(len(series) * (1 - tail))
        tail_v = series[i0:]
        tail_m = mcs[i0:]
        c_end = series[-1]
        c_ref = tail_v[0] if tail_v else c_end
        drift = abs(c_end - c_ref) / abs(c_end) if c_end else float("inf")
        slope = _linfit_slope(tail_m, tail_v)
        steady = drift < tol
        direction = "rising" if slope > 0 else ("falling" if slope < 0 else "flat")

        tgt = targets[f]
        dec = decays[f]

        # decay recommendation
        if not steady:
            rec = f"NOT plateaued ({direction}) — run longer" + \
                  ("; with decay=0 add decay to bound it" if dec == 0 else "")
            verdict = "wait"
        elif tgt is None:
            rec = f"steady at {c_end:.3e} (no --target given; set one to get a decay direction)"
            verdict = "steady"
        elif c_end > tgt * (1 + tol):
            if dec > 0:
                rec = f"decay too LOW → raise ~x{c_end/tgt:.2g}  (try decay={dec*c_end/tgt:.3e})"
            elif secretion:
                rec = f"add decay: start ~{secretion/tgt:.3e} (secretion/target), then iterate"
            else:
                rec = f"decay too LOW → add decay (pass --secretion for a first guess)"
            verdict = "UP"
        elif c_end < tgt * (1 - tol):
            if dec > 0:
                rec = f"decay too HIGH → lower ~x{c_end/tgt:.2g}  (try decay={dec*c_end/tgt:.3e})"
            else:
                rec = "already below target with decay=0 — target unreachable, lower secretion"
            verdict = "DOWN"
        else:
            rec = "on target ✓ — keep this decay"
            verdict = "OK"

        tstr = f"{tgt:.2e}" if tgt is not None else "—"
        print(f"{f:>6} {str(steady):>9} {c_end:>12.4e} {tstr:>10} "
              f"{drift:>11.4f} {verdict:>8}  {rec}")
    print()


def main():
    """CLI entry point: parse args and run analyse()."""
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--fields", default="PI,AI,PDGF,MMP,DAMPS")
    ap.add_argument("--target", default=None)
    ap.add_argument("--decay", default="0")
    ap.add_argument("--tail", type=float, default=0.25)
    ap.add_argument("--tol", type=float, default=0.02)
    ap.add_argument("--secretion", type=float, default=None)
    a = ap.parse_args()
    fields = [f.strip() for f in a.fields.split(",")]
    analyse(a.csv, fields,
            _parse_kv(a.target, fields),
            _parse_kv(a.decay, fields, default=0.0),
            a.tail, a.tol, a.secretion)


if __name__ == "__main__":
    main()
