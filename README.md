# Room for How Many? A Logistic Model of the Philippine Population

MATH 176 Mini-Project, Group 15, UP Mindanao (1st Sem AY 2026-2027)
Abdollah Adnan G. Dimaudtang, Precious Gale C. Mandid, Marielle Clarizza C. Prado

We fit the logistic growth model

    P(t) = K / (1 + exp(-r (t - t0)))

to the Philippine population for 1960–2025 by **nonlinear least squares**. We compare
**Levenberg–Marquardt (LM)** with three baselines: **Gauss–Newton (GN)**, **damped Gauss–Newton**
and **gradient descent**. Main result: from 1681 starting guesses, GN reaches the best fit 30.3% of
the time, damped GN 71.0%, and LM 99.9%. When GN fails, it usually ends on a flat curve at the data mean.

## Quick start

1. Open MATLAB (R2016b or later; no toolboxes needed) or GNU Octave (7 or later) in this folder.
2. Run `run_population`. It takes a few minutes (about 3 in Octave).
3. Compile the report: in `report/`, run `pdflatex main.tex` twice, or upload the whole
   folder to Overleaf and compile `report/main.tex`.

## Data

`data/ph_population.csv` holds the World Bank indicator **SP.POP.TOTL** (total population,
mid-year estimates) for the Philippines, 1960–2025. There are 66 rows, with columns
`year,population`.

Source: https://github.com/datasets/population, file `data/population.csv`, rows with country
code `PHL` (accessed 15 Dec 2026). The same series is at
https://data.worldbank.org/indicator/SP.POP.TOTL?locations=PH

To re-download it on Linux or Mac:

    curl -s https://raw.githubusercontent.com/datasets/population/main/data/population.csv \
      | grep ",PHL," | awk -F, 'BEGIN{print "year,population"}{print $3","$4}' > data/ph_population.csv

## Files

| File | Purpose |
|---|---|
| `run_population.m` | Driver: reproduces every number, figure and claim in the report |
| `logistic_model.m` | Logistic curve and its analytic Jacobian |
| `gauss_newton.m` | Baseline 1: plain Gauss–Newton; each step is solved by QR (backslash) |
| `damped_gauss_newton.m` | Baseline 2: Gauss–Newton with step halving |
| `gradient_descent.m` | Baseline 3: scaled gradient descent with step halving |
| `levenberg_marquardt.m` | Levenberg–Marquardt method with Marquardt's λ update and column scaling |
| `quartiles.m`, `logf.m`, `texdef.m`, `sci_tex.m`, `save_fig.m` | Helpers for printing, LaTeX macros and figures |
| `report/main.tex` | The report, in the IEEE template given for the course |
| `report/IEEEtran.cls` | Style file of that template (github.com/epfml/OptML_course) |

## Outputs

- `results/results.txt`: every number, in readable form
- `results/results.tex`: the same numbers as LaTeX macros, read in by the report
- `figures/fig1_fit.png`: data, fitted models and residuals
- `figures/fig2_convergence.png`: error history and the map of which methods work from each starting point

## Parameters (top of `run_population.m`)

| Name | Value | Meaning |
|---|---|---|
| `beta0` | [200; 0.03; 40] | Starting guess: K = 200 M, r = 3%/yr, midpoint in 2000 |
| `tol` | 1e-10 | Stop when ‖δ‖ ≤ tol·(1 + ‖β‖) |
| `maxit` | 200 | Iteration limit for GN, damped GN and LM |
| `maxGD` | 20000 | Iteration limit for gradient descent |
| `tolS` | 1e-6 | A run is a success if its relative error is below this |
| `T0s` | 0, 20, ..., 100 | Starting midpoints for the second study (21 × 21 grid each) |
| `ysplit` | 2010 | Prediction test: fit on years up to 2010, test on later years |
| `K0s`, `r0s` | 41 × 41 grid | Starting points for the robustness study |

Units: population in millions; t = year − 1960.

## Contributions of team members

- **Abdollah Adnan G. Dimaudtang:** mathematical content; derived the Jacobian, the Gauss–Newton and
  Levenberg–Marquardt steps and the flat-model failure.
- **Precious Gale C. Mandid:** written report; collected the data and wrote the first version of the report.
- **Marielle Clarizza C. Prado:** coding; wrote the model, Gauss–Newton and Levenberg–Marquardt functions
  and the first version of `run_population.m`.
