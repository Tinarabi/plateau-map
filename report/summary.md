# Does one box cover both edges?

A Hall plateau is reported as a pair of fields. A simulated sweep counts as a hit only when both planted corners fall inside the same box.

![Coverage across six conditions](figures/a07-coverage.svg){width=84%}

*Fitted noise model. Counts out of 64 simulated traces per row. Lines are 95% Wilson intervals. Grey shows the preset band of 92 to 98%.*

**What changed.** On Gaussian noise of the assumed kind the fitted box held both corners on 379 of 400 traces. The box and estimator were frozen. A separate set of conditions changed the noise and ramp geometry together.

**What failed.** With telegraph switching and shallow ramps the box covered 53 of 64 pairs. With slow wander it covered 33 of 64. Both intervals lie below 95%. A slowly displaced ramp may move the fitted corner without leaving large residuals. That explanation remains untested.

**What is unresolved.** Only white noise passed the full rule among the six sharp conditions. Autoregression and heavy tails exceeded the upper limit. Noise growing with field fell below the lower limit. All three intervals include 95%. Later changes to resampling seeds switched some verdicts without adding new sweeps.

**Use.** State which edge definition and noise conditions were checked. The measured workbook has no known true edges. No coverage rate is available for it.
