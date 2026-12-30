"""Run everything: python3 code/run_all.py <inputs folder> [--out OUT] [--T 400]

Solves the full model of Wang and Wong (NBER WP 33867) at the parameters of Table 4, calibrates the
vacancy cost so that the initial job-finding rate is 3.942, and compares the results with the printed
numbers kept in test/targets.tsv.
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model import load_parameters, calibrate, summarize  # noqa: E402
from compare import compare  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", help="folder that holds parameters.tsv")
    ap.add_argument("--out", default=os.path.join(ROOT, "out"))
    ap.add_argument("--T", type=float, default=400.0, help="horizon in years")
    ap.add_argument("--targets", default=os.path.join(ROOT, "test", "targets.tsv"))
    ap.add_argument("--set", action="append", default=[], help="override a parameter, name=value (diagnostics)")
    ap.add_argument("--no-figure", action="store_true")
    a = ap.parse_args(argv)

    p = load_parameters(os.path.join(a.inputs, "parameters.tsv"))
    for kv in a.set:
        k, v = kv.split("=")
        p[k] = float(v)
    p["pi_A"] = (1.0 - p["phi"]) / (p["r"] + p["delta"])
    os.makedirs(a.out, exist_ok=True)

    m, sol, xs, lam = calibrate(p, T=a.T)
    res = summarize(m, sol, xs, lam)

    with open(os.path.join(a.out, "results.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["name", "ours"])
        for k, v in res.items():
            w.writerow([k, f"{v:.6g}"])

    tt = np.round(np.arange(0, 20.0001, 0.1), 4)
    yy = sol.sol(tt)
    with open(os.path.join(a.out, "path.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["t", "H", "A", "s", "alpha", "y"])
        for i, t in enumerate(tt):
            H, A, s = yy[:, i]
            w.writerow([f"{t:.1f}", f"{H:.6f}", f"{A:.6f}", f"{s:.6f}", f"{float(m.alpha(s)):.6f}",
                        f"{A ** p['eps_y']:.6f}"])

    lines, main_ok = compare(res, a.targets)
    with open(os.path.join(a.out, "checks.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))

    if not a.no_figure:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            t2 = np.linspace(0, 10, 401)
            y2 = sol.sol(t2)
            fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
            ax[0].plot(t2, y2[0], color="C0", label="Employment H")
            ax[0].set_xlabel("Years")
            ax[0].set_ylabel("H")
            b = ax[0].twinx()
            b.plot(t2, y2[1] ** p["eps_y"], color="C1", label="Labor productivity y")
            b.set_ylabel("y")
            ax[0].set_title("Employment and productivity (our run)")
            ax[1].plot(t2, m.alpha(y2[2]), color="C1")
            ax[1].set_xlabel("Years")
            ax[1].set_ylabel("job-finding rate")
            ax[1].set_title("Job-finding rate (our run)")
            fig.tight_layout()
            fig.savefig(os.path.join(a.out, "figure1-ours.png"), dpi=120)
        except ImportError:
            print("matplotlib not found: figure skipped")
    return 0 if main_ok else 1


if __name__ == "__main__":
    sys.exit(main())
