# The full model of Wang and Wong (2025), solved from the paper

The report on this improvement is [../IMPROVEMENT-REPORT.md](../IMPROVEMENT-REPORT.md).

## What each file does

- `code/model.py`: the laws of motion of AI capability, employment and the surplus ratio (equations 35 to 37), the job-finding rate from the
  Cobb-Douglas matching function, the some-AI steady state, the saddle path from the initial state as a boundary value problem, and the
  calibration of the vacancy cost to the initial job-finding rate.
- `code/compare.py`: the census project's match rule (within 4 percent and the same direction; rounding to the printed digits where it applies).
- `code/run_all.py`: runs everything and writes `out/`.
- `inputs/parameters.tsv`: parameter values typed from Table 4 and pages 25 to 27, with the page. `inputs/SOURCES.tsv`: their source.
- `test/targets.tsv`: the printed numbers the results are checked against, with their place in the paper.
- `test/test_model.py`: planted errors that must be caught, including three that leave the headline at 23 percent but must fail a path check.
- `out/`: our results (`results.tsv`, the 20-year path `path.tsv`, `figure1-ours.png`), the checks and `choices.tsv`.
- `log/frozen.txt`: the note written before the first run; `log/diagnostics.txt`: runs made after it.

## How to run

    python3 code/run_all.py inputs
    python3 test/test_model.py inputs

Python 3.11 with NumPy 1.26 and SciPy 1.13 (`requirements.txt`).
