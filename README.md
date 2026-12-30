# Improvement of "Artificial Intelligence and Technological Unemployment" (Wang and Wong)

NBER Working Paper 33867, May 2025.

**What was improved, and how it was checked: see the report, [IMPROVEMENT-REPORT.md](IMPROVEMENT-REPORT.md).**

**Level since 29 December 2026: 5 of 6.** The census project's match rule changed that day to within 10 percent of the printed number, with no rounding condition; see the note of that date at the end of the report. 29 December 2026: level 4 to 5, match rule changed to within 10 percent of the printed number (was 4 percent and rounding).

This repository holds one improvement made by the census of quantitative analyses of AI and the US economy: Python code, written from the paper
by the census project, that solves the paper's full model (equations 35 to 37) at the parameters printed in Table 4, calibrates the vacancy cost
to the initial job-finding rate, and computes the whole equilibrium path. The long-run employment loss of 23 percent is reproduced, but it is a
closed formula of two printed parameters. The numbers that need the solved path, over the first 5 and 10 years, lie within 1 percent of the
printed ones without rounding to the printed digits. Everything is in `improved/`. It holds none of the authors' materials.

## Where to get the original materials

- **The paper**: NBER Working Paper 33867, https://www.nber.org/papers/w33867 (DOI 10.3386/w33867).
- **Code and data of the authors**: none published for this paper. Section 2 of the report lists the places searched.
- **Inputs**: no data. The thirteen parameter values are printed in Table 4 and on pages 25 to 27 of the working paper; they are typed in
  `improved/inputs/parameters.tsv`, each with its place in the paper.

## Running

Python 3.11 with NumPy, SciPy and Matplotlib. From `improved/`:

    python3 code/run_all.py inputs        # solves the model, writes out/ and the checks, about two seconds
    python3 test/test_model.py inputs     # tests with planted errors, about ten seconds

The last line printed, and the last line of `out/checks.txt`, give the verdict on the headline; the lines above it give the path numbers.
