# Joint regions for both boundaries

Written before any evaluation trace was generated. All traces here are simulated. The measured sweep has no known boundaries and gets no coverage statement.

**Question.** When a plateau is reported as a pair of boundaries, how often does one region contain both, and how often does an interval for the separation contain the true separation?

## Targets

They are never pooled.

1. **Threshold pair.** First and last field sample accepted by the local rule on the clean trace of the same grid. Main span 0.36 T, kept from the earlier [protocol](PROTOCOL.md). The spans 0.12, 0.18, 0.24 and 0.30 T are sensitivity checks and cannot replace it.
2. **Threshold separation.** Right minus left of target 1, in T.
3. **Corner pair.** The planted 2.6 and 3.4 T, for sharp ramps only. Rounded ramps have no corner, so this target is undefined there.
4. **Corner separation.** 0.8 T, sharp ramps only.

## Region

Fit the three-piece ramp, then make 399 resampled traces around it. For each one record the left and right error together: estimate on the resample minus estimate on the noiseless fitted ramp. A resample is one trace, so both errors belong to the same noise.

For each side let s be the root mean square of the errors. Take the smallest c for which max(|left error|/s_left, |right error|/s_right) ≤ c in at least 95% of resamples, by the rank ceil(0.95 (m + 1)) of m finite pairs. The region is the box estimate ± c s. The interval for the separation uses the same rank of |right error − left error|. It is a separate statement: box and separation interval are not jointly 95%.

Three ways to resample:

| Name | Noise in the resamples | Role |
|---|---|---|
| fitted | Gaussian AR(1), standard deviation and lag-one correlation estimated from the residuals and corrected for the five fitted parameters | Main method |
| known | Gaussian AR(1) with the true values of the family | Benchmark. Not available for real data |
| blocks | Circular blocks of eight residuals, as in the archived study | Comparison |

In the main method the noise is estimated again in every resample. Errors are divided by the noise scale sd √((1 + ρ)/(1 − ρ)) of their own resample and multiplied by that of the observed trace. This pays for not knowing the noise.

For each method the two separate 2.5–97.5% percentile intervals of the archived study are also stored, and their joint count is reported.

No region exists if the ramp fit fails, if the estimate is missing or if fewer than 80% of resamples give a pair. Such traces stay in the denominator. A target within 1e-9 T of an end counts as inside.

## Traces

Noise is Gaussian with a standard deviation of 3 Ω. The grid has 161 points over 2–4 T with ±3 mT jitter unless stated.

| Family | First seed | Traces | Change |
|---|---:|---:|---|
| primary | 40000 | 400 | 650 and 950 Ω/T ramps, lag-one correlation 0.65 |
| slopes | 41000 | 100 | 400 and 1200 Ω/T |
| descending | 42000 | 100 | 241 irregular points, falling field |
| smoother | 43000 | 100 | correlation 0.85 |
| white | 44000 | 100 | correlation 0 |
| rounded | 45000 | 100 | softplus corners, scale 0.05 T |
| line | 46000 | 100 | 350 Ω/T everywhere, no plateau |
| tilted | 47000 | 100 | 200 Ω/T between the corners, above the 150 Ω/T flatness limit |

Resampling seeds are 1, 2 or 3 million plus the trace seed. Development used seeds 20000–27039 and nothing from the table.

## Decision

A method is recommended for a target and family only if all four hold:

* a region exists for at least 90% of traces,
* the region contains the target in 92–98% of the traces that have one,
* the 95% Wilson interval of that rate contains 95%,
* its estimator reports a plateau on at most 5% of the line traces.

With 400 traces the Wilson interval is about ±2 points wide. With 100 it is about ±4 to 5 points, so a stress family can show a failure but a pass there is weak. Rates over all traces are listed beside the conditional ones. The tilted family is an extra attack and is reported whatever it shows. A failure is kept. No span, method or threshold is changed after the run.

## Known before the run

Development on 400 primary traces gave the main method 382 of 400 corner pairs and 393 of 400 threshold pairs. The threshold boundary can only sit on field samples, 250 of 400 estimates equalled their target exactly, and a box in steps of 12.5 mT cannot be tuned to 95%. Its count may therefore be above the allowed 98%.

An earlier version without the noise rescaling held 186 of 200 corner pairs and 183 of 200 separations. The rescaling was added for that reason.
