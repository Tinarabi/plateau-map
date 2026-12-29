# Held-out test of the joint region

Written before the held-out conditions were opened. All held-out traces are simulated.

**Question.** The box of [JOINT.md](JOINT.md) held both planted corners about 95% of the time for Gaussian noise with lag-one correlation. Does it still do so under a noise family that was not used to build it, and where does it fail?

## Fixed

* The estimator, the three resampling methods (fitted, known, blocks), the box, the separation interval and the plateau rule are those of JOINT.md, unchanged. `holdout.py` reproduces the saved rows of the earlier study when given its traces.
* The conditions, planted corners, noise laws, seeds, spans and resample count come from a settings file chosen by a separate party. It is copied to `holdout/settings.json` unchanged. No condition is dropped or replaced.
* The generator `holdout_gen.py` is written after that file is opened and only transcribes its formulas. "known" draws resampling noise from the true law of the condition, without rescaling. It is a benchmark and is not available for real data.
* Trace streams are seeded by (4, 0, condition number, seed), resampling streams by (4, method number, condition number, seed).

## Targets and counting

Corner pair and separation exist only where the settings say a corner exists. The threshold pair and its separation are what the rule accepts on the clean trace of the same grid. They are never pooled.

A trace without a region stays in the all-run denominator, with its reason: no fit, no estimate, or fewer than 80% usable resamples.

## Fixed limits

A method is recommended for a target and condition only if a region exists for at least 90% of traces, it holds the target in 92–98% of those, the 95% Wilson interval of that rate contains 95%, and the estimator reports a plateau on at most 5% of the traces of every no-plateau control. A control is a condition without a corner whose clean traces have no threshold pair at 0.36 T.

## What would falsify the earlier statement

The earlier statement is about the fitted corner pair from the fitted method on sharp ramps. It does not carry over to a held-out noise family if that pair fails any part of the rule above on a sharp-corner condition. That would be reported as a failure of transfer, with the side that missed. The known-noise benchmark helps separate a wrong noise model from a box that is wrong even with the right one.

## Diagnostics, not decisions

The correlation of left and right errors, and the same box and interval with the left and right errors taken from different resamples. The latter shows how much pairing changes the result.

## Measured sweep

`measured_check.py` recomputes the stored field rows and exploratory boundaries of the measured sweep. No corner is known there, so no coverage is stated. The simulation's flatness rule is in ohm around h/(2e²) and is not applied to that sweep.

## Pilot

Seeds 30000–30002 of the earlier primary, line and rounded families. No held-out condition had been seen.
