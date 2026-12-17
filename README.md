# Clinical Trial Design and Simulation

Moshood A. Garuba | Doctoral biostatistics portfolio | Georgia Southern University

**Entirely synthetic educational Phase III oncology-style superiority trial.** No real patients, drug, cancer subtype, clinical efficacy claim, treatment recommendation, or operational protocol is represented. The assumed endpoint is progression-free survival (time to a simulated composite progression/death event, not actual adjudicated events).

## Design and statistical analysis

- Randomize 1:1 to hypothetical treatment or control.
- Two-sided log-rank test at alpha=0.05; 80% target power at treatment/control hazard ratio (HR)=0.70.
- Exponential proportional hazards; arbitrary control median 12 months; uniform 18-month accrual and 12 additional months of follow-up (analysis at calendar month 30).
- Independent exponential dropout, probability 5% by 12 months. The observed time is the minimum of event, dropout and administrative censoring times.
- Analyze all randomized synthetic participants according to assigned arm. The primary test is unstratified log-rank; report Cox HR and approximate 95% Wald confidence interval. Kaplan–Meier estimates are descriptive.

## Sample size calculation

Schoenfeld's proportional-hazards event approximation (equal allocation):

D = ceiling[(z_(1-alpha/2)+z_(1-beta))^2 / (0.25*log(HR)^2)]

Using z=1.959964 and 0.841621, HR=0.70, D=247 required events. The control hazard is log(2)/12 per month; the treatment hazard is 0.70 times that. For event hazard lambda and dropout hazard delta, integrate over 18 months of uniform accrual:

p_event = lambda/(lambda+delta) * [1 - (exp(-(lambda+delta)*12) - exp(-(lambda+delta)*30))/(18*(lambda+delta))].

Expected observed event probabilities are 0.664693 (control) and 0.541090 (treatment). N = 2*ceiling(247/(0.664693+0.541090)) = 410, or 205 per arm; expected events = 247.185. This converts an event target to a fixed-calendar sample size using assumed rates. Actual event counts vary; the trial does not stop upon reaching 247 events.

## Monte Carlo operating characteristics

2,000 independent trials per scenario, 10,000 trials total, each with 410 synthetic participants. Rejection rates use the two-sided log-rank test; at HR=1 this estimates type I error, otherwise power. The approximate 95% Monte Carlo intervals are Wald intervals for the rejection proportion.

| True HR | Mean events | Rejection rate | 95% MC interval | Cox Wald CI coverage |
|---:|---:|---:|---:|---:|
| 1.00 | 272.51 | 5.75% | 4.73–6.77% | 94.35% |
| 0.85 | 260.75 | 27.05% | 25.10–29.00% | 94.30% |
| 0.75 | 252.21 | 60.60% | 58.46–62.74% | 94.25% |
| 0.70 | 247.18 | 80.25% | 78.51–81.99% | 94.90% |
| 0.65 | 242.12 | 93.00% | 91.88–94.12% | 95.05% |

![Monte Carlo operating characteristics](results/power.svg)

An independent example trial (seed 2028, separate from simulation seed 2027) yielded 236 events, HR=0.6172 (95% CI 0.4764–0.7996), log-rank p=0.0002259. A single synthetic example is not a clinical result, and its effect is not the input design HR.

![Example Kaplan–Meier plot](results/example_km.svg)

## Reproduce

Python 3.12, pinned packages:
```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python src/trial.py
```

The Python implementation and all five unit tests were successfully executed locally. It uses a binary-arm Cox partial-likelihood Newton solver for continuous times without ties, and the score test at beta=0 as the log-rank test. Tests check the event formula, event probability by quadrature, a hand-computed log-rank example, Kaplan–Meier and simulation reproducibility.

Run the companion R analysis of the included synthetic example:
```sh
Rscript R/analyze.R
```
Requires R with survival. The R script compares Cox HR, confidence interval and log-rank p with Python estimates and prints a proportional-hazards diagnostic. In SAS 9.4 / SAS Studio, open sas/analyze.sas, set the repository path and run; PROC LIFETEST and PROC PHREG analyze the same CSV. R and SAS were unavailable in the local Python execution environment. The GitHub Actions Python and R checks subsequently passed on implementation commit 016ae41 ([workflow run](https://github.com/Abizmorsh/Clinical-Trial-Design-Simulation/actions/runs/50084202304)), including the R-versus-Python example comparison. SAS runtime validation remains pending.

## Files

- src/trial.py: design formulas, simulation and analysis
- tests/test_trial.py: five deterministic tests
- R/analyze.R and sas/analyze.sas: cross-platform example analysis
- data/synthetic_trial.csv: 410 generated records, with simulated ID, randomized arm, time of enrollment, observed follow-up and event status
- results/: design estimates, power, bias, coverage, example results and SVG plots

## Limitations

This is a learning exercise using arbitrary assumptions, fixed calendar analysis, an unadjusted PH model, continuous event times and independent censoring. It excludes nonproportional hazards, prognostic stratification, competing risks, interim analyses, informative dropout, safety endpoints, missing assessments and real PFS adjudication. No conclusions about real patients, therapeutic efficacy or a recommended real trial size are warranted. No redistribution license is asserted.

## Reference

Schoenfeld DA. Sample-size formula for the proportional-hazards regression model. Biometrics. 1983;39(2):499–503. https://pubmed.ncbi.nlm.nih.gov/6354290/
