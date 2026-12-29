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

## Deviation, 2026-12-25

Written after the settings file was opened and before any held-out trace was generated. The file has no rounded condition and no no-plateau control, so the false-detection limit would have been empty. `holdout/controls.json` adds, after the sealed conditions and with the same seeds:

* L1 to L7: a 350 Ω/T line under the noise law of C1 to C7. These are the no-plateau controls.
* R1: the rounded corners of the earlier study (scale 0.05 T, Gaussian noise, 3 Ω, correlation 0.65).

`holdout.py` and `verify_holdout.py` were changed to append these conditions. No sealed condition, seed or limit changed.

## Changes after a first complete run, 2026-12-25

After a first complete run of all 960 traces, whose counts had been seen, the rows of the added controls were moved to a separate file and the recount was given a 1e-8 T allowance for rows rounded to ten decimals (without it the recount rejected rows whose separation interval has zero length). The traces were then run a second time. Every per-trace result was identical to the first run. All the sections below were also written after the first run.

## Addition kept apart

The rows of the sealed conditions are in `holdout/trials.csv`, those of the added controls in `holdout/added.csv`. Without the addition the frozen code has no control to test and marks no cell as recommended. Every "recommended" here therefore depends on the addition. No count of a sealed condition does.

The settings list the fitted and blocks methods only, so the known-noise benchmark described above was not run.

## What 64 seeds resolve

The settings give 64 seeds per condition. Near 95% the 95% binomial interval of a rate is about ±5 points, so only a large failure can show. The frozen limit of 92–98% also rejects 63 or 64 hits of 64, which cannot be told apart from 95% at this size. Such a cell failed the rule, and no more is claimed for it.

## Resampling seeds, added after the results

`reseed.py` repeats the fitted corner pair on C1 to C4 with ten other resampling streams, seeded by (6, stream, method number, condition number, seed). It was chosen after the counts and their distance from the limits were known. Its output is `holdout/reseed.json`. It replaces no verdict.

## The frozen files

`holdout/protocol.sha256` lists the SHA-256 of the files hashed at 2026-12-25T08:21:02Z, before the settings were opened. `joint.py`, `plateau.py`, `joint_study.py` and `measured_check.py` are unchanged from that list. The frozen `HOLDOUT.md`, `holdout.py` and `verify_holdout.py`, which were changed later as described above, are kept in `holdout/frozen/`. The time comes from the computer that ran the study and cannot be checked from these files.
