# A box for both ends of a Hall plateau

A simulation study of how often the same uncertainty rule works after the noise and ramp geometry change.

## Summary

![Can both corners be trusted at once? The drawings show the idea. All coverage counts are simulated.](figures/01-story.svg)

*Figure 1. Can both corners be trusted at once? The drawings show the idea. All coverage counts are simulated.*

Follow a simulated Hall sweep from low field to high field. The resistance climbs, levels off and eventually climbs again. A reader might draw a vertical stroke at each bend. A paper might then report a field range. How much could the two strokes move if the sweep were repeated?

The answer is a property of the entire measurement procedure. If both endpoints matter, the natural score for a repeat is a single yes or no. A miss on either side costs the whole sweep. Even two good individual intervals can miss on different sweeps.

**Slow wander exposes the failure.** The fitted box is a pair of intervals intended to capture both planted corners on 95% of sweeps. With the assumed noise it held both on 379 of 400 simulated sweeps. Under slow wander on new ramps it held only 33 of 64. Telegraph switching on shallow ramps gave 53 of 64. In each case even the upper limit of a 95% Wilson interval for the hit rate fell below 95%.

**How far does the evidence reach?** Only white noise passed the full rule among six new sharp conditions. Three other failures of the preset band remain compatible with the nominal rate. The slopes changed along with the noise. The measured workbook has no known corners against which to score a box.

## Reading the field sweep

Pass a current along a thin sample. Apply a magnetic field perpendicular to it and read the voltage between contacts on opposite sides. Dividing this voltage by the current gives the Hall resistance. Plot the resistance as the field rises. Where the curve levels off, a range of fields gives nearly the same reading. This flat stretch is the plateau.

![A Hall measurement in outline. The curve at right sketches what the simulation represents.](figures/00-sample.svg)

*Figure 2. A Hall measurement in outline. The curve at right sketches what the simulation represents.*

## Two meanings of an edge

![The planted corners describe the underlying ramp. The threshold pair describes what a rule would accept on a clean grid.](figures/02-targets.svg)

*Figure 3. The planted corners describe the underlying ramp. The threshold pair describes what a rule would accept on a clean grid.*

Write the clean resistance as

$$
y(x)=h/(2e^2)+m_L\min(x-L,0)+m_R\max(x-R,0).
$$

Here $x$ is magnetic field in tesla and $L$ and $R$ are the planted fields. The two $m$ values are the slopes outside the plateau in ohms per tesla. The central value is half the resistance quantum, with $h$ the Planck constant and $e$ the elementary charge. The expression turns off each ramp once it reaches the flat part. The fit allows a free plateau level.

A different reader may care about which field samples look flat enough. The local rule fits a quadratic over a span of 0.36 T. At an accepted sample the level must be within 40 Ω of the reference and the magnitude of the slope at most 150 Ω/T. The rule also requires a unique long run and rising flanks. Its target comes from applying the rule to the noiseless samples on the same grid.

![One simulated slow wander trace, seed 301373. The clean curve is shown in orange. The observations are blue.](figures/03-sweep.svg)

*Figure 4. One simulated slow wander trace, seed 301373. The clean curve is shown in orange. The observations are blue. Data in `data/03-sweep.csv`.*

A corner can fall between two field samples. A threshold edge can move only in whole sample steps. At a sharp change in slope, smoothing reaches into the ramp even from points on the plateau. Thus the rule can leave out points that are on the flat piece by construction. A reader comparing methods needs to choose the target first.

## Building the box

Fit the ramp by least squares, choosing the parameters that minimise the sum of squared vertical gaps between observations and curve. These gaps are the residuals. Imagine a new sweep centred on that fitted curve. Its two estimated corners will generally move together or apart. Save both changes before making another sweep. Now a cloud of paired errors is available, each from one possible repeat.

![The two errors from one draw share the same noise. A common cutoff sets both half widths.](figures/04-pairs.svg)

*Figure 5. The two errors from one draw share the same noise. A common cutoff sets both half widths.*

For a usable repeat let the signed errors be $\delta_L$ and $\delta_R$. Each is the estimate on the repeat minus the corresponding estimate on the clean fitted curve. For the fitted method first multiply both errors by the ratio of observed to resampled noise scale. This scale is the noise standard deviation times $\sqrt{(1+\rho)/(1-\rho)}$, where $\rho$ is the estimated lag correlation. The block method leaves the errors in their original units. Form

$$
u=\max(|\delta_L|/s_L,|\delta_R|/s_R).
$$

The scales $s_L$ and $s_R$ are root mean square errors over usable repeats. Scaling gives the two sides comparable influence when one ramp is steeper. The larger scaled error decides whether both sides fit. Sort these scores and take rank $\lceil0.95(n+1)\rceil$ for $n$ usable draws. Call that score $c$.

The full rectangle has sides

$$
[\hat L-cs_L,\hat L+cs_L]\quad\text{and}\quad
[\hat R-cs_R,\hat R+cs_R].
$$

The hats mark the original fitted corners. A sweep supplies 399 draws. Fewer than 80% usable draws leave the pair without a region. A failed fit can prevent even reaching this step.

### Resampling models

The fitted method treats the residual noise as Gaussian with memory of the preceding sample. It estimates the scale and lag correlation after fitting the ramp. The alternative draws blocks of eight residuals. Blocks preserve nearby runs of errors within a block. Neither construction guarantees that a fluctuation extending along a whole ramp will recur in a resample.

For the length of the plateau an error on one edge can cancel an error on the other. The interval for separation uses the same rank applied to $|\delta_R-\delta_L|$. It has its own score. A successful separation interval need not put either corner in the right place.

## What worked originally

![Earlier primary family, 400 simulated traces. Bars show 95% Wilson intervals. Grey marks the preset coverage band. Separate bars must both succeed.](figures/05-earlier.svg)

*Figure 6. Earlier primary family, 400 simulated traces. Bars show 95% Wilson intervals. Grey marks the preset coverage band. Separate bars must both succeed. Data in `data/05-earlier.csv`.*

The earlier primary geometry placed the bends at 2.6 and 3.4 T with slopes of 650 and 950 Ω/T. Gaussian noise had standard deviation 3 Ω and lag correlation 0.65. This gave the resampling model the kind of noise it assumed.

The joint corner box covered 379 of 400 pairs. The separate percentile intervals together covered 338. The box was also wider. To isolate pairing, the later analysis compared results after taking the two errors from different resamples. On the six sharp test conditions the fitted corner box counts did not change. The direct separation counts changed by at most 2 of 64.

The earlier separation interval covered 380 of 400. The threshold box contained both target samples on 397 of 400 sweeps, too often for the preset upper limit of 98%. A confidence label should tell a reader what frequency to expect. An interval that routinely contains more cases than promised can also give a misleading impression of precision.

![An analogy for transfer. A fence chosen for brief gusts may fail under a sustained push.](figures/05-weather.svg)

*Figure 7. An analogy for transfer. A fence chosen for brief gusts may fail under a sustained push.*

A fence has the same height on a calm day and in a storm. Here the rule for building a box stays fixed, though its width depends on the data. A disturbance that shifts an entire flank might escape the rule even when the small fluctuations around the fit look familiar.

## The transfer test

![Order of decisions according to the design record. The added controls are separate from the sealed conditions.](figures/06-freeze.svg)

*Figure 8. Order of decisions according to the design record. The added controls are separate from the sealed conditions.*

The estimator and box stayed fixed. A separate party supplied the settings, including new positions and slopes. The generator was written after the settings were opened. Each condition has 64 seeds and each trace has 161 field samples from 2 to 4 T. The interior grid positions have small random shifts. The [design](../HOLDOUT.md) records the changes and preserves the earlier files. Its clock cannot be verified independently here.

### What would count as failure?

A recommendation needs a box on at least 90% of all traces. Among traces with a box, the fraction covering the target must lie between 92 and 98% and its 95% Wilson interval must include 95%. Finally each straight line control must produce an apparent plateau at most 5% of the time. A failure of any requirement rejects the recommendation for that condition and target.

The sealed settings did not supply a negative control. After opening and before generating traces, the study added lines of 350 Ω/T under each noise law and a rounded plateau. The line controls all gave no fit. They were easy negatives compared with the limit of 150 Ω/T. Without them the code cannot recommend any cell. The sealed counts themselves stay the same.

### What the sample size can resolve

![Fitted noise model on six sharp conditions. Each dot counts joint hits out of 64. Lines show 95% Wilson limits. Grey spans 92 to 98%.](figures/07-coverage.svg)

*Figure 9. Fitted noise model on six sharp conditions. Each dot counts joint hits out of 64. Lines show 95% Wilson limits. Grey spans 92 to 98%. Data in `data/07-coverage.csv`.*

The Wilson interval collects candidate rates $p$ consistent with the observed fraction $\hat p$ under the binomial score inequality

$$
n(\hat p-p)^2\le z^2 p(1-p).
$$

Here $n$ counts returned boxes and $z$ is the usual central 95% normal cutoff. These intervals describe variation across simulated sweeps. The original rectangle describes uncertainty about the two corners within a sweep. Mixing those questions would make a small sample of sweeps appear more informative than it is.

White noise, with independent errors of equal variance, gave 62 hits and passed. An autoregression with memory of two preceding steps gave 64. Heavy tails, which allow occasional large shocks, gave 63. Both exceed the upper band edge. Field dependent noise gave 58, below the lower edge. All three of these failures remain compatible with 95% by the Wilson check. A few percentage points are hard to resolve with 64 sweeps.

## Failures that stand out

The fitted method covered 53 of 64 pairs with telegraph switching and shallow ramps. In that condition a switching signal alternates between two levels against a background of Gaussian noise. Its Wilson limits were 71.8 to 90.1%. Under slow wander a disturbance can persist along a flank. The count fell to 33 of 64 and the limits were 39.6 to 63.4%. Even the upper limits fall short of the nominal rate. These are individual comparisons with the nominal coverage, without an adjustment for searching across conditions.

![Blocks of residuals, same six conditions. Each bar is a 95% Wilson interval for the hit rate on 64 simulated sweeps.](figures/08-blocks.svg)

*Figure 10. Blocks of residuals, same six conditions. Each bar is a 95% Wilson interval for the hit rate on 64 simulated sweeps. Data in `data/08-blocks.csv`.*

Using residual blocks brings the autoregressive case into the band. With noise growing across the field it holds only 44 pairs. Under telegraph switching on shallow ramps it holds 37 and under slow wander only 21. None of these three Wilson intervals reaches 95%. A less restrictive way to generate noise can still lose information when the residuals themselves omit a slow component.

### A sweep that misses twice

![The same sweep as Figure 4. Each blue estimate and its orange interval are shown relative to the corresponding planted field. Zero marks truth.](figures/09-miss.svg)

*Figure 11. The same sweep as Figure 4. Each blue estimate and its orange interval are shown relative to the corresponding planted field. Zero marks truth. Data in `data/09-miss.csv`.*

The first slow wander miss in seed order is useful because neither side reaches the target. The fitted left corner falls about 12 mT too early. The right corner falls about 11 mT too late. In the full trace the discrepancy is barely visible. The error plot subtracts a different planted field on each row so the two misses can be compared on the same scale.

![A proposed mechanism for a displaced corner. The sketches describe a possibility without measuring its contribution.](figures/10-wander.svg)

*Figure 12. A proposed mechanism for a displaced corner. The sketches describe a possibility without measuring its contribution.*

Imagine raising several neighbouring points on a rising flank. The fitted line can follow them by crossing the plateau level earlier. Part of the noise now appears as a change of position. What is left after subtracting the fit may be a poor guide to the original disturbance.

This explanation would be easier to test by holding the ramp geometry fixed and changing only the slow component. The settings did neither. The comparison that would resample from the true noise generator was absent from the sealed methods and was never run. The data cannot apportion blame between the fitted noise model and the box construction.

## Which side is vulnerable?

![Counts of misses on 64 sweeps per row. The three portions distinguish left only, right only and both. Each failed pair counts once.](figures/11-sides.svg)

*Figure 13. Counts of misses on 64 sweeps per row. The three portions distinguish left only, right only and both. Each failed pair counts once. Data in `data/11-sides.csv`.*

When noise grows with field, all 6 fitted misses are on the right. A common noise scale could understate the error at the noisier end. Only a separate intervention could establish that explanation. With slow wander, 8 miss on the left alone, 19 on the right alone and 4 on both sides. Looking at the larger of the two marginal miss counts would leave out failures.

## A later check of the draws

![Ten new streams per condition after the main results. Fitted method on the same 64 sweeps. The shaded counts meet the band. Some white and heavy tail points coincide.](figures/12-reseed.svg)

*Figure 14. Ten new streams per condition after the main results. Fitted method on the same 64 sweeps. The shaded counts meet the band. Some white and heavy tail points coincide. Data in `data/12-reseed.csv`.*

There are two sources of sampling variation. Drawing a different sweep changes the observations. Keeping that sweep and drawing fresh noise around the fit changes the estimated cutoff. The later check holds the first source fixed. It cannot narrow the Wilson intervals as if there were more independent sweeps.

With heavy tails, the fitted box held 62 to 63 pairs and landed inside the band in 7 of 10 runs. With noise growing across the field the count was 58 to 59 and the band was met in 6. The white control stayed inside and the second order autoregression stayed above. The later check did not include the two largest fitted failures. No original verdict was replaced.

## How wide is the box?

![Mean full width of the left side in millitesla, 64 sweeps per condition. A line connects methods within each row.](figures/13-width.svg)

*Figure 15. Mean full width of the left side in millitesla, 64 sweeps per condition. A line connects methods within each row. Data in `data/13-width.csv`.*

The fitted model gives wider left intervals than blocks throughout this comparison. With telegraph switching and shallow ramps the mean left width is 46.3 mT against 29.7 mT for blocks. Yet the fitted box still fails clearly. A shallow slope turns a given shift in resistance into a larger displacement along the field axis. The slopes and the switching law changed together.

With slow wander the fitted left interval averages 16.2 mT. Its smaller size next to the telegraph case offers little reassurance. Precision has meaning only together with the frequency of covering the target.

## The other definition of a plateau

![Threshold pairs on the six sharp conditions. Fitted method at 0.36 T span. Each line shows 95% Wilson limits from 64 sweeps.](figures/14-threshold.svg)

*Figure 16. Threshold pairs on the six sharp conditions. Fitted method at 0.36 T span. Each line shows 95% Wilson limits from 64 sweeps. Data in `data/14-threshold.csv`.*

On the white control, 54 of 64 estimated threshold pairs equal their clean targets exactly. A range of fitted curves can leave the same grid samples on the accepted side of the rule. All 64 boxes cover. The corner result on this same condition passed the rule. The threshold result fails at the upper end.

### A tilted middle

The tilted condition supplies a threshold target and no defined corner target. Its central slope of 136 Ω/T is close to the limit. The fitted threshold procedure returned no box in 64 trials. There were 8 fit failures and 7 missing threshold estimates. On the remaining 49 the usable draws fell below the required fraction.

Blocks gave 46 threshold boxes. Of those, 41 covered. Reporting 41 of 46 answers the conditional question. Reporting 41 of 64 tells a reader how often a sweep supplied a successful box at all. The absence of a box is part of the performance of a method.

The added rounded case reverses the trap. Both methods return corner boxes on every sweep even though a sharp corner has no definition there. Before asking whether an interval is calibrated, check whether its intended target exists.

## What the workbook can check

![Exploratory edges in the measured workbook. Each segment connects two fields at one level and smoothing span. These are not confidence intervals.](figures/15-workbook.svg)

*Figure 17. Exploratory edges in the measured workbook. Each segment connects two fields at one level and smoothing span. These are not confidence intervals. Data in `data/15-workbook.csv`.*

The stored comparison reports that 2,582 rows agree with the deposited workbook and that all 10 exploratory boundary pairs match. The level is given in units of the resistance quantum. The paired fields describe where a rule marked the trace. There is no independent label saying where a physical plateau should start or end.

The source is the [published workbook](https://doi.org/10.5281/zenodo.16236508), CC BY 4.0, credited in [the study notes](../NOTES.md). Its exploratory rules differ from the simulated acceptance test around half the resistance quantum. No measured sweep is counted as a coverage trial.

### Why repeated readings would help

Reading the same file twice checks whether the annotations can be reproduced. Repeating the physical sweep would instead reveal how those annotations move between acquisitions. Even that would leave a common bias invisible. A check of coverage needs independently established boundaries for the same target, including the rule used to define an edge.

## Limits and use

The small number of sweeps limits the precision of each coverage estimate. The two clear failures concern specific combinations of geometry and noise. A run with the actual noise generator would help separate errors in the resampling model from errors in the box construction. Until then a new sample needs its own check at realistic slopes. Report how many sweeps return no box as well as how many returned boxes cover.

## Checking the results

The [sealed rows](../holdout/trials.csv) keep the method and span with the seed. Pick the fitted rows at zero span for the corner calculation. Compare each planted field with its own pair of limits and count the rows that pass both comparisons. For threshold pairs select the 0.36 T rows instead. A missing interval stays in the all trace denominator.

The [added controls](../holdout/added.csv) are separate. The recount uses a tolerance for rounded endpoints.

Run these commands from the study root using the dependencies in requirements.txt.

~~~sh
python verify_holdout.py
python -m unittest
python report/quoted.py --check
python report/figures.py
~~~

The [offline experiment](experiment.html) uses stored results. Repeating the measured check requires the workbook. Without it, running the check overwrites the saved status.

## References

* [The Quantum Hall Effect](https://arxiv.org/abs/1606.06687) gives the physical setting for the plateau.
* [The deposited workbook](https://doi.org/10.5281/zenodo.16236508) supplies the measured sweep under CC BY 4.0. [Source credits](../article.md#references) accompany the article.
* [The interval reference](https://arxiv.org/abs/2511.02227) cited in the article gives background on binomial intervals.

![A decision map for a new sweep. The count refers to the fitted model and the sharp corner target.](figures/16-closing.svg){width=73%}

*For a new sweep, check the target and the noise before quoting fitted corner limits.*
