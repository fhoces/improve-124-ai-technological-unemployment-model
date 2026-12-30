"""Compare our numbers with the printed ones (kept in test/targets.tsv), by the project's match rule:
within 4 percent in levels and the same direction; and, where the target table gives rounding decimals
(numbers of one or two digits, or numbers whose band also passes a wrong reading), our number must also round to
the printed digits.

Roles: "main" is the headline (a closed formula of two printed parameters, so it does not carry the level); "path"
are the numbers of the solved path over 5 and 10 years, which carry the level (the band also passes wrong readings,
so rounding applies); "side" are other printed numbers."""
import csv


def match(ours, printed, decimals):
    same_dir = (ours > 0) == (printed > 0) or printed == 0
    band = abs(ours - printed) <= 0.04 * abs(printed) and same_dir
    if decimals is None:
        return band, band, None
    # round half away from zero, as printed numbers are read
    q = 10 ** decimals
    r = (abs(ours) * q + 0.5) // 1 / q * (1 if ours >= 0 else -1)
    rounds = abs(r - printed) < 1e-9
    return band and rounds, band, rounds


def compare(res, targets_path):
    lines = []
    main_ok = False
    path_ok = []
    with open(targets_path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            name = row["name"]
            printed = float(row["printed"])
            dec = int(row["rounding_decimals"]) if row["rounding_decimals"].strip() else None
            if name not in res:
                lines.append(f"{name}: missing from our results  FAILED")
                continue
            ours = res[name]
            ok, band, rounds = match(ours, printed, dec)
            extra = "" if rounds is None else f", rounds to printed digits: {'yes' if rounds else 'no'}"
            lines.append(f"[{row['role']}] {name}: ours {ours:.6g}, printed {row['printed']} ({row['place in the paper']}); "
                         f"band 4%: {'yes' if band else 'no'}{extra}  {'PASSED' if ok else 'FAILED'}")
            if row["role"] == "path":
                path_ok.append(ok)
                lines[-1] = lines[-1].rsplit("  ", 1)[0] + f"  {'MATCH' if ok else 'MISS'}"
            if row["role"] == "main":
                main_ok = ok
    lines.append(f"[model] largest collocation residual: {res['max_ode_residual']:.2e} (must be below 1e-5)  "
                 f"{'PASSED' if res['max_ode_residual'] < 1e-5 else 'FAILED'}")
    lines.append(f"[model] steady state residual: {res['max_ss_residual']:.2e} (must be below 1e-9)  "
                 f"{'PASSED' if res['max_ss_residual'] < 1e-9 else 'FAILED'}")
    lines.append(f"[model] some-AI steady state exists (pi_A > s_AI): "
                 f"{'PASSED' if res['pi_A_exceeds_s_AI'] == 1.0 else 'FAILED'}")
    lines.append(f"[diagnostic] share of the long-run loss reached in 5 years: {res['share_of_loss_in_5y']:.3f} "
                 f"(the abstract says about half)")
    lines.append(f"HEADLINE (long-run loss, a printed formula of two parameters; does not carry the level): {'MATCH' if main_ok else 'MISS'}")
    lines.append(f"PATH NUMBERS (5 and 10 years; carry the level): {'MATCH' if path_ok and all(path_ok) else 'MISS'} "
                 f"({sum(path_ok)} of {len(path_ok)} match by the full rule)")
    return lines, main_ok
