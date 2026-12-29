# Two edges, one box, and noise it was not built for

Every trace in this article is simulated. Under slow wander, a nominal 95% box held both ends of a Hall plateau on barely half the sweeps.

Follow the resistance as a magnetic field rises [1]. On the way up, the line settles into a long flat stretch. Mark where it starts and where it ends. The blue observations sit so close to the clean curve that a reader could easily trust both marks.

![The first slow wander miss in seed order. The simulated points follow the clean ramp closely](report/figures/a03-sweep.svg)

*The first slow wander miss in seed order. The simulated points follow the clean ramp closely. Data: [values drawn](report/data/03-sweep.csv).*

Now magnify the disagreement at each end. The error bars below come from the same sweep. Each row has its own origin, the field where the simulation placed that corner. Both bars stop short of zero.

![The estimates sit 12 and 11 mT outside their planted positions. Neither interval reaches zero error](report/figures/a09-miss.svg){width=88%}

*The estimates sit 12 and 11 mT outside their planted positions. Neither interval reaches zero error. Data: [values drawn](report/data/09-miss.csv).*

## When an ordinary sweep defeats the box

A joint box gives a range of plausible fields for each end. A point inside it represents a pair of fields that meet both limits at once. Across repeated sweeps the fraction of boxes that contain the planted pair is called coverage. In the earlier experiment a joint box held both on 379 of 400 simulated sweeps under its assumed noise.

![Fitted corner pairs. The grey band marks the acceptance range. Orange Wilson intervals exclude 95%](report/figures/a07-coverage.svg)

*Fitted corner pairs. The grey band marks the acceptance range. Orange Wilson intervals exclude 95%. Data: [values drawn](report/data/07-coverage.csv).*

The test then changed the noise and ramp geometry together. **The box did not carry over to every law.** With its fitted noise model it failed clearly on telegraph switching with shallow ramps (53/64, 95% binomial interval 71.8–90.1%) and on slow wander (33/64, 39.6–63.4%). On the second-order autoregression (64/64), heavy tails (63/64) and field-dependent noise (58/64) it missed the band fixed beforehand, by margins that 64 traces cannot tell apart from 95%.

Slow wander is the instructive case. A likely reason for the failure is that noise correlated over a long stretch of field moves part of a flank up or down, the corner moves with it, and the residuals about the fit show little of it. Resampling from those residuals then cannot reproduce the shift. This explanation was not tested separately.

## Where does the plateau begin?

On the sharp simulated plateau the central resistance is $h/(2e^2)$, where $h$ is the Planck constant and $e$ the elementary charge. The **corners** $L$ and $R$ mark the changes of slope. The following expression turns off each ramp where it meets the flat stretch.

$$
y(x)=h/(2e^2)+m_1\min(x-L,0)+m_2\max(x-R,0).
$$

Here x is field in tesla and the two slopes are in ohms per tesla. The central value is half the resistance quantum.

A second definition accepts grid samples after local quadratic smoothing. It requires level within 40 Ω of the plateau and slope magnitude at most 150 Ω/T, with length and flank checks. The first and last accepted samples on the clean grid define the threshold target.

## One box from paired errors

Fit the three-piece ramp by least squares. Draw 399 new noise traces around the fit and estimate both boundaries on each. Each resample gives one *pair* of errors ($\delta_L$, $\delta_R$) measured from the fitted curve. For fitted noise multiply each pair by the observed noise scale divided by its resampled scale. The scale is the noise standard deviation times $\sqrt{(1+\rho)/(1-\rho)}$ for lag correlation $\rho$. Let $s_L$ and $s_R$ be their root mean squares. The larger scaled error controls whether the pair fits. Choose a cutoff $c$ so that the inequality below holds for the required fraction of draws.

$$
\max\left(\frac{|\delta_L|}{s_L},\frac{|\delta_R|}{s_R}\right)\le c
$$

Sort the scores of the $n$ usable draws and take rank $\lceil0.95(n+1)\rceil$. The box is ($\hat L \pm c s_L$, $\hat R \pm c s_R$). An interval for the separation uses the same rank of $|\delta_R-\delta_L|$. The two are separate 95% statements.

Two ways to draw the noise are compared. **Fitted** assumes Gaussian noise with lag-one correlation, estimates its size and correlation from the residuals, corrects for the five fitted parameters and re-estimates them in every resample. The **block method** draws runs of eight residuals. [JOINT.md](JOINT.md) has the details.

## What was held out

The [design](HOLDOUT.md) records what was fixed before opening the [settings](holdout/settings.json). Each sweep has 161 samples over 2 to 4 T. The straight lines and rounded ramps were added after opening, before simulation. Without the line controls the code cannot recommend any cell.

A box must exist on at least 90% of traces. Among those, coverage must lie in the 92 to 98% band and the Wilson interval [3] must include 95%. Each line control permits at most 5% false detections.

## Where does the fit go wrong?

Read the coverage chart from top to bottom. C1 is the white noise control. C2 has memory of the preceding two steps. C3 allows unusually large shocks. In C4 noise grows with field. C5 combines shallow ramps with switching between two states. In C6 the disturbance can persist along a flank. Only C1 met the full rule for the fitted corner box.

The block method preserves short stretches of noise without assuming a Gaussian distribution. Its cost becomes visible on C4, where it holds both corners only 44 times in 64 sweeps. On C6 that count falls to 21.

![Resampling residual blocks also falls short when noise grows with field](report/figures/a08-blocks.svg)

*Resampling residual blocks also falls short when noise grows with field. Data: [values drawn](report/data/08-blocks.csv).*

### Can a new draw change the decision?

The observed sweeps stay fixed when the computer draws a new set of errors around the fit. This check was added after the results were seen. It keeps the traces, estimator and box, and draws the resamples from ten other seeds for C1 to C4 ([script](reseed.py), [counts](holdout/reseed.json)). With the fitted model C3 holds 62 to 63 pairs and is inside the band in 7 of 10 runs. C4 holds 58 to 59 and is inside in 6. With residual blocks C2 holds 57 to 60 and is inside in 3, C3 holds 57 to 59 and is inside in 6. The verdicts of these four cells depend on the seed. C1 with blocks holds 59 to 62 and stayed inside in all 10, C2 with the fitted model held 64 every time, and C4 with blocks held 43 to 46.

![Later streams reuse the same traces. The shaded counts meet the band. Coincident points overlap](report/figures/a12-reseed.svg){width=92%}

*Later streams reuse the same traces. The shaded counts meet the band. Coincident points overlap. Data: [values drawn](report/data/12-reseed.csv).*

Which side misses? On C4, where the noise grows with field, all 6 misses of the fitted box are on the right, the noisier side. A single noise size for the whole trace would explain that, but no run tested the explanation. On C6 there are 8 misses on the left only, 19 on the right only and 4 on both.

## When a boundary must land on a sample

![Fitted threshold boxes on sharp plateaus at a span of 0.36 T](report/figures/a14-threshold.svg)

*Fitted threshold boxes on sharp plateaus at a span of 0.36 T. Data: [values drawn](report/data/14-threshold.csv).*

On C1, 54 of the 64 threshold pairs equal the target. Even if the fitted curve moves a little, the same sample can remain the first acceptable one. All 64 fitted boxes cover, above the limit.

C7 is a warning about definitions. The rule finds a plateau on every clean trace, so a threshold target exists. With the fitted model no box was produced on any of the 64 noisy traces: 8 had no three-piece fit, 7 no threshold estimate and 49 fewer than 80% usable resamples. With blocks a box exists on 46, and holds the pair on 41 of them (89.1%, 77.0–95.3%), or 41 of all 64 (64.1%, 51.8–74.7%). The settings define no corner target on C7. Its slope does change at both ends, but the part between them is tilted, and the fitted model assumes a flat one. Blocks still returned a corner box on 50 traces, with no target to judge it against.

With rounded corners (R1) there is no true corner, and both methods returned a corner box on 64 of 64 traces.

## How much does pairing help?

The separation $R-L$ can survive a common shift of both corners. For the six sharp conditions the pairing check found little change. Taking the left and right errors from different resamples changes the fitted corner separation count by at most 2 of 64 on any of these conditions, and leaves the box count unchanged. The estimated left and right errors are only weakly correlated, between 0.00 and 0.31 in size.

**The measured sweep.**

For the measured workbook [2], 2,582 rows match and all 10 exploratory boundary pairs were reproduced. No true edges are known. No independently annotated sweep was available.

## Limits

To separate the effect of shallow ramps from switching, repeat the comparison at fixed slopes. To isolate the box construction, draw errors from the actual noise law used to simulate each sweep. Neither comparison was run. For a new experiment, name the edge definition and ask which tests resemble the expected disturbances before quoting a joint confidence level.

[Try the experiment offline](report/experiment.html) or [read the technical report](report/report.md).

\begingroup\setlength{\parskip}{1pt}

## Tables

### Results: the fitted corners

Each entry gives hits over returned intervals, the percentage and its 95% Wilson limits. C1 is white noise. C2 through C6 follow the order of the coverage chart.

\begingroup\footnotesize\setlength{\tabcolsep}{3pt}

| Condition | Fitted | Blocks | Separate, fitted |
|---|---|---|---|
| C1 | 62/64, 96.9% (89.3–99.1) | 61/64, 95.3% (87.1–98.4) | 56/64, 87.5% (77.2–93.5) |
| C2 | 64/64, 100.0% (94.3–100.0) | 59/64, 92.2% (83.0–96.6) | 64/64, 100.0% (94.3–100.0) |
| C3 | 63/64, 98.4% (91.7–99.7) | 58/64, 90.6% (81.0–95.6) | 61/64, 95.3% (87.1–98.4) |
| C4 | 58/64, 90.6% (81.0–95.6) | 44/64, 68.8% (56.6–78.8) | 55/64, 85.9% (75.4–92.4) |
| C5 | 53/64, 82.8% (71.8–90.1) | 37/64, 57.8% (45.6–69.1) | 45/64, 70.3% (58.2–80.1) |
| C6 | 33/64, 51.6% (39.6–63.4) | 21/64, 32.8% (22.6–45.0) | 25/64, 39.1% (28.1–51.3) |

\endgroup

### Results: the threshold boundaries

\begingroup\footnotesize\setlength{\tabcolsep}{3pt}

| Condition | Fitted | Blocks |
|---|---|---|
| C1 | 64/64, 100.0% (94.3–100.0) | 64/64, 100.0% (94.3–100.0) |
| C2 | 64/64, 100.0% (94.3–100.0) | 63/64, 98.4% (91.7–99.7) |
| C3 | 60/64, 93.8% (85.0–97.5) | 60/64, 93.8% (85.0–97.5) |
| C4 | 63/64, 98.4% (91.7–99.7) | 63/64, 98.4% (91.7–99.7) |
| C5 | 57/64, 89.1% (79.1–94.6) | 55/64, 85.9% (75.4–92.4) |
| C6 | 58/64, 90.6% (81.0–95.6) | 56/64, 87.5% (77.2–93.5) |
| C7 | no box on 64 | 41/46, 89.1% (77.0–95.3) |
| R1 | 64/64, 100.0% (94.3–100.0) | 64/64, 100.0% (94.3–100.0) |

\endgroup

### Separation and width

Coverage of separation intervals.

\begingroup\footnotesize\setlength{\tabcolsep}{3pt}

| Condition | Corners fitted | Corners blocks | Rule fitted | Rule blocks |
|---|---|---|---|---|
| C1 | 62/64, 96.9% (89.3–99.1) | 62/64, 96.9% (89.3–99.1) | 64/64, 100.0% (94.3–100.0) | 64/64, 100.0% (94.3–100.0) |
| C2 | 64/64, 100.0% (94.3–100.0) | 59/64, 92.2% (83.0–96.6) | 63/64, 98.4% (91.7–99.7) | 64/64, 100.0% (94.3–100.0) |
| C3 | 63/64, 98.4% (91.7–99.7) | 59/64, 92.2% (83.0–96.6) | 62/64, 96.9% (89.3–99.1) | 61/64, 95.3% (87.1–98.4) |
| C4 | 61/64, 95.3% (87.1–98.4) | 55/64, 85.9% (75.4–92.4) | 62/64, 96.9% (89.3–99.1) | 62/64, 96.9% (89.3–99.1) |
| C5 | 58/64, 90.6% (81.0–95.6) | 48/64, 75.0% (63.2–84.0) | 61/64, 95.3% (87.1–98.4) | 59/64, 92.2% (83.0–96.6) |
| C6 | 38/64, 59.4% (47.1–70.5) | 30/64, 46.9% (35.2–58.9) | 60/64, 93.8% (85.0–97.5) | 60/64, 93.8% (85.0–97.5) |

\endgroup

Mean full widths in mT, ordered left, right and separation.

\begingroup\footnotesize\setlength{\tabcolsep}{3pt}

| Condition | Fitted | Blocks |
|---|---|---|
| C1 | 3.1 / 2.8 / 3.4 | 2.7 / 2.5 / 3.0 |
| C2 | 19.1 / 13.0 / 18.5 | 10.0 / 6.5 / 9.8 |
| C3 | 12.4 / 11.5 / 13.7 | 9.1 / 8.6 / 9.9 |
| C4 | 21.7 / 16.6 / 21.6 | 13.2 / 10.0 / 13.2 |
| C5 | 46.3 / 38.7 / 47.8 | 29.7 / 24.6 / 31.4 |
| C6 | 16.2 / 14.2 / 16.8 | 10.9 / 9.5 / 11.6 |

\endgroup

\endgroup

\begingroup\footnotesize\setlength{\parskip}{1pt}

## References

1. D. Tong, *The Quantum Hall Effect*, lecture notes, 2016, [arXiv:1606.06687](https://arxiv.org/abs/1606.06687).
2. W. Hussain, data sets for "Topological Protection in a Landau Flat Band at v=7/11", 2025, [Zenodo 16236508](https://doi.org/10.5281/zenodo.16236508), CC BY 4.0.
3. H.-C. Kao and J. P. Reiter, *Interval Estimation for Binomial Proportions Under Differential Privacy*, 2026, [arXiv:2511.02227](https://arxiv.org/abs/2511.02227).

\endgroup
