"""Tests with planted errors. Each planted error must make a check fail.
Run: python3 test/test_model.py <inputs folder>"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "code"))
from model import load_parameters, calibrate, summarize  # noqa: E402
from compare import compare, match  # noqa: E402

TARGETS = os.path.join(HERE, "targets.tsv")


def run(p, variant=None):
    p = dict(p)
    p["pi_A"] = (1.0 - p["phi"]) / (p["r"] + p["delta"])
    try:
        m, sol, xs, lam = calibrate(p, variant=variant)
    except Exception as e:  # a planted error may break the solution itself: that counts as caught
        return None, f"solution failed ({type(e).__name__}: {e})"
    res = summarize(m, sol, xs, lam)
    lines, main_ok = compare(res, TARGETS)
    n_fail = sum(1 for l in lines if l.endswith("FAILED"))
    return (main_ok, n_fail), None


PATH_CHECKS = ["kappa", "s0", "employment_loss_5y_pp", "A_gain_5y_pct", "y_gain_5y_pct",
               "A_gain_10y_pct", "y_gain_10y_pct", "y_avg_growth_10y_pct"]


def path_failures(p):
    """Main check result and the path checks (numbers that need the solved path) that fail.
    Added by the second check: the long-run level is delta/mu, so the main check cannot see an
    error in the solution; only these checks can."""
    p = dict(p)
    p["pi_A"] = (1.0 - p["phi"]) / (p["r"] + p["delta"])
    m, sol, xs, lam = calibrate(p)
    lines, main_ok = compare(summarize(m, sol, xs, lam), TARGETS)
    failed = {l.split("] ", 1)[1].split(":")[0] for l in lines
              if (l.startswith("[side]") and l.endswith("FAILED")) or (l.startswith("[path]") and "band 4%: no" in l)}
    return main_ok, sorted(failed & set(PATH_CHECKS))


def main(inputs):
    p = load_parameters(os.path.join(inputs, "parameters.tsv"))
    results = []

    # 0. the model as printed: main check passes (baseline for the planted errors)
    (ok, nf), err = run(p)
    base_fail = nf
    results.append(("0 model as printed: main number matches", ok))

    # a. base employment 1.0 in place of 0.95
    q = dict(p, H0=1.0)
    r, err = run(q)
    results.append(("a H0 = 1.0: main check fails", err is not None or not r[0]))

    # b. delta from the monthly error rate
    q = dict(p, delta=0.489)
    r, err = run(q)
    results.append(("b delta = 0.489: main check fails", err is not None or not r[0]))

    # c. replacement flow without the factor H (eq. 36)
    r, err = run(p, variant="no_H_in_replacement")
    results.append(("c no H in eq. 36: more side checks fail than in the model as printed",
                    err is not None or r[1] > base_fail))

    # d. matching function inverted
    r, err = run(p, variant="inverted_matching")
    results.append(("d inverted matching function: solution or side checks fail",
                    err is not None or r[1] > base_fail))

    # f to h (second check): planted errors that leave the main number at 23 percent (it is delta/mu)
    # but must fail at least one check that needs the solved path (kappa, s0, or a path number outside the
    # 4 percent band). 0b: none fails in the model as printed.
    ok0, f0 = path_failures(p)
    results.append(("0b model as printed: no path check fails the band", ok0 and not f0))
    for label, q in [("f b = 0.24 (leisure term left out)", dict(p, b=0.24)),
                     ("g rho = 0.347", dict(p, rho=0.347)),
                     ("h A0 = 1.14 (the productivity ratio)", dict(p, A0=1.14))]:
        okq, fq = path_failures(q)
        results.append((f"{label}: main number still matches, a path check fails ({', '.join(fq)})", okq and bool(fq)))

    # e. the comparator itself: outside the band, and inside the band but not rounding to 23
    results.append(("e1 comparator: -24.0 against -23 fails (band)", not match(-24.0, -23.0, 0)[0]))
    results.append(("e2 comparator: -22.45 against -23 fails (rounding)", not match(-22.45, -23.0, 0)[0]))
    results.append(("e3 comparator: +23.0 against -23 fails (direction)", not match(23.0, -23.0, 0)[0]))
    results.append(("e4 comparator: -23.4 against -23 passes", match(-23.4, -23.0, 0)[0]))

    for name, ok in results:
        print(f"{'PASSED' if ok else 'FAILED'}  {name}")
    return 0 if all(ok for _, ok in results) else 1


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python3 test/test_model.py <inputs folder>")
    sys.exit(main(sys.argv[1]))
