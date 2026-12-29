# Does a box for two plateau edges survive new noise?

A 95% box for the two planted corners of a Hall plateau held both on 379 of 400 simulated traces (94.75%, 95% binomial interval 92.1–96.5%) when the noise was of the kind it assumes. Box and estimator were then frozen and tried on noise laws chosen by a separate party. **The box did not carry over to every law.** With its fitted noise model it failed clearly on telegraph switching with shallow ramps (53/64, 95% binomial interval 71.8–90.1%) and on slow wander (33/64, 39.6–63.4%). On the second-order autoregression (64/64), heavy tails (63/64) and field-dependent noise (58/64) it missed the band fixed beforehand, by margins that 64 traces cannot tell apart from 95%.

![Coverage of the simulated corner pair under six new conditions](report/figures/a07-coverage.png)

Each row gives the share of sweeps on which a single box covered both planted corners. The grey strip is the range fixed before testing. The horizontal lines are Wilson intervals for the simulated shares. Orange means the interval excludes the nominal rate. A count outside the strip can still be compatible with that rate.

[![Explore an individual sweep](report/figures/experiment.jpg)](report/experiment.html)

[Open the offline experiment](report/experiment.html) · [Article](article.md) · [Technical report](report/report.pdf) · [One page](report/summary.pdf) · [Slides](report/slides.pdf) · [All figures and data](report/README.md)

Save the experiment and open it locally without a server. Select slow wander and compare the estimated edges with the planted ones.

## Why an ordinary looking sweep matters

![A simulated sweep almost hides its clean curve](report/figures/a03-sweep.png)

The fitted line can follow a displaced ramp. Then little of the displacement may remain in the residuals used to generate new traces. This is a possible explanation for the failure under slow wander. The conditions change the ramps as well as the noise, so they cannot identify the cause.

![Intervals on the same sweep miss zero error on both sides](report/figures/a09-miss.png)

A check added after the results kept the simulated traces and changed the resampling seeds. Under heavy tails and field dependent noise this changed whether the fitted box met the band. The original decisions stand.

## Check the numbers

Use the environment in [the notes](NOTES.md#reproduce) with the dependencies in requirements.txt.

```sh
python -m unittest
python verify_holdout.py
python report/quoted.py --check
```

[HOLDOUT.md](HOLDOUT.md) records the design changes. The [trial rows](holdout/trials.csv) keep every sealed sweep. The [added controls](holdout/added.csv) supply the straight lines needed to judge false detections. No sealed count depends on them, but every recommendation does. [JOINT.md](JOINT.md) gives the earlier construction.

## What remains unknown

The measured workbook can establish that the saved rows were read correctly. It has no known corners. A threshold edge depends on the smoothing rule and can be defined even where a sharp corner is absent. Neither success on the simulated curves nor agreement with a stored row validates an uncertainty statement for a measured sweep.
