# Does a box for two plateau edges survive new noise?

A 95% box for the two fitted corners of a Hall plateau held both on 379 of 400 simulated traces (94.75%, 95% binomial interval 92.1–96.5%) when the noise was of the kind it assumes. Box and estimator were then frozen and tried on noise laws chosen by a separate party. **The box did not carry over to every law.** With its fitted noise model it failed clearly on telegraph switching with shallow ramps (53/64, 95% binomial interval 71.8–90.1%) and on slow wander (33/64, 39.6–63.4%). On the second-order autoregression (64/64), heavy tails (63/64) and field-dependent noise (58/64) it missed the band fixed beforehand, by margins that 64 traces cannot tell apart from 95%.

![Share of traces with both boundaries in the box for each held-out condition, with binomial intervals](holdout/coverage.png)

| Noise, fitted corner pair, 64 traces each | Both corners in the box (95% binomial interval) |
|---|---|
| White, easy control | 62/64, 96.9% (89.3–99.1) |
| Second-order autoregression | 64/64, 100.0% (94.3–100.0) |
| Heavy tails | 63/64, 98.4% (91.7–99.7) |
| Level grows with field | 58/64, 90.6% (81.0–95.6) |
| Telegraph switching, shallow ramps | 53/64, 82.8% (71.8–90.1) |
| Slow wander | 33/64, 51.6% (39.6–63.4) |

With 64 traces a rate near 95% is resolved to about ±5 points, so only the last two are clearly different from 95%. A check added after the results [repeats the resampling with ten other seeds](holdout/reseed.json): the heavy-tail and field-dependent cells then pass the band in some runs and fail it in others. All of it is simulated. No measured sweep has known corners, and none of these rates applies to one.

[Read the article](article.md) · [Try the page](holdout/index.html) · [Frozen design and deviations](HOLDOUT.md) · [Every held-out trial](holdout/trials.csv) · [Added controls](holdout/added.csv)

After the install steps [below](#reproduce), rebuild it as follows. The measured check needs the published workbook. Without it, `measured_check.py` overwrites `holdout/measured.json` with a result that records the workbook as not checked.

```sh
mkdir -p local
curl -fL --max-filesize 500000 'https://zenodo.org/records/16236508/files/Fig1.xlsx?download=1' -o local/Fig1.xlsx
export OPENBLAS_NUM_THREADS=1
python holdout.py
python verify_holdout.py
python measured_check.py
python holdout_page.py
python reseed.py
```

The study took a few minutes with two processes on a shared laptop, and `reseed.py` about as long again.

---

# Does one region hold both plateau boundaries?

A plateau is usually reported as two fields. If each gets its own interval, how often are both right at once? Here one 95% box is built from left and right errors that come from the same resample, and tested on **400 simulated traces** whose corners are known (650 and 950 Ω/T ramps, 3 Ω noise with lag-one correlation 0.65).

**The box for the two fitted corners held both planted corners on 379 of 400 traces (94.75%, 95% Monte Carlo interval 92.1–96.5%).** A direct interval for their separation held 0.8 T on 380 of 400 (95.00%, 92.4–96.7%). The two separate percentile intervals, taken together, held both on 338 of 400. They are narrower than the box (mean widths 11.4 and 7.8 mT against 14.6 and 10.0 mT), and alone they held the left corner on 372 and the right on 364 of 400. So the gain is not evidence for pairing by itself.

![Left: share of simulated traces with both boundaries inside one box, for the threshold pair and the fitted corner pair in six trace families. Right: estimated separation under the two definitions on the primary traces.](joint/joint.png)

The same box is **not calibrated for the threshold boundaries** (first and last samples passing the flatness rule at 0.36 T span). It held that pair on 397 of 400 traces (99.25%) and the threshold separation on 394 of 400 (98.50%). Both are above the 98% limit fixed beforehand, so neither is offered as a 95% region. These boundaries can only sit on field samples.

| Primary traces, noise estimated from each trace | Both inside one box | Separation inside | Rule fixed beforehand |
|---|---:|---:|---|
| Fitted corner pair | 379/400 | 380/400 | passed |
| Threshold pair, 0.36 T span | 397/400 | 394/400 | failed: too wide |

[Explore every family, method and span](joint/index.html) offline.

## Limits of the joint box

* Simulation only. The measured sweeps have no known boundaries, and nothing here gives them a coverage.
* The box and the separation interval are two separate 95% statements, not one.
* The corner result is for sharp three-piece ramps with this noise. In four other sharp-ramp families of 100 traces each, the box held both corners on 93 to 97. A family of 100 traces resolves only about ±5 points. The separation interval held 0.8 T on 100 of 100 traces with 400 and 1200 Ω/T slopes, too often for a 95% statement.
* **Rounded corners have no true corner.** The fit still returned a box on 100 of 100 such traces. A returned box does not show that a corner exists.
* **No plateau found.** On 100 straight-line traces and 100 traces tilted by 200 Ω/T between the corners (flatness limit 150 Ω/T) no plateau was reported and no region exists. Coverage is undefined there.
* Resampling blocks of eight residuals, as in the earlier study below, held the corner pair on only 300 of 400.

[Frozen design](JOINT.md) · [Counts, rates and lengths for all 80 cells](joint/summary.json) · [Every trial](joint/trials.csv)

## Rebuild the joint study

After the install steps [below](#reproduce), run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python joint_study.py
python verify_joint.py
python joint_page.py
```

The first command simulates 1,100 traces with 399 resamples each. It took roughly 20 minutes on one low-power core of a shared machine. It saves one file per trace under local/ and continues from them if stopped. The second recounts the saved table without the fitting code.

---

# Earlier result: a narrower plateau on the same trace

How far can a smoothing choice shift the inferred Hall resistance boundaries?

![Synthetic field sweep showing segmented corners and local derivative edges with bootstrap bands above the movement of each edge with window width](demo/branch0/window0.png)

In **200 fresh simulations** at 0.36 T smoothing span, residual bands included the left and right boundaries of the noiseless flatness rule in 200 and 199 cases. **Neither band included its planted corner even once.** A stable boundary can be a poor answer to a different scientific question.

[Explore the precomputed sweep](demo/branch0/index.html) locally. Move the span to 0.36 T and switch interval methods. The example trace stays fixed. The table changes to show errors and coverage for the independent ensemble. The plot always shows residual bands. Compare the [measured field scan](#measured-magnetic-field-sweep) separately.

| Seed 17 | Left edge (T) | Right edge (T) |
|---|---:|---:|
| Planted | 2.6000 | 3.4000 |
| Segmented corners | 2.5986 | 3.4004 |
| Threshold, 0.12 T | 2.6253 | 3.3620 |
| Threshold, 0.36 T | 2.6741 | 3.3128 |

## Two definitions, two reference values

The **threshold boundary** is the first or last sampled field passing the local level and slope tests in an eligible run. Its reference applies exactly the same tests to the clean trace on the same irregular grid. A **segmented corner** is where a ramp meets a flat segment in a continuous model. In this experiment the planted corners are known. Relative to those corners the 0.36 T threshold has signed biases +74.58 and −96.89 mT, compared with −0.57 and +2.06 mT relative to its own clean reference.

| Estimator and reference | Interval | Left hits / 200 | Right hits / 200 | Mean widths in mT, left / right |
|---|---|---:|---:|---:|
| Threshold, clean rule | Residual percentiles | 200 | 199 | 12.28 / 10.24 |
| Threshold, clean rule | AR(1) basic | 192 | 180 | 18.23 / 12.53 |
| Segmented, planted corners | Residual percentiles | 164 | 169 | 8.14 / 5.70 |
| Segmented, planted corners | AR(1) basic | 185 | 188 | 11.00 / 7.56 |

Each interval was available in all 200 runs. The AR(1) method assumes known noise. Its right threshold coverage was 90.0% (95% Wilson interval 85.1–93.4%). Rounded transitions defeated the sharp-corner model. See [coverage and failure counts](demo/targets.json), the [trial table](demo/trials.csv), [design](PROTOCOL.md) and [derivation](METHODS.md#two-targets-on-fresh-grids).

## Reproduce

With dependencies installed run `python study.py`. The example took 6.07 s including initial font setup on ARM64 Linux with one BLAS thread. For a fresh install and [the annotation notebook](annotations.ipynb) run

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python -m unittest
python calibration.py
python calibration.py --replication
python coverage_study.py --pilot
python coverage_study.py
python study.py
python study.py --seed 6 --out local/another
python -m pip install ipykernel==7.0.1 ipython==9.6.0
python -Xfrozen_modules=off notebook_check.py
```

For a short run, skip both calibration commands and both coverage commands. The viewer reads the saved calibration table. On ARM64 Linux with one BLAS thread the three-trace timing pilot took 1.16 seconds, and all 296 fresh traces took about 108 seconds. The [original run](demo/coverage.json) retains seeds 0–23. The [replication](demo/replication.json) uses 40–63. Both have zero threshold coverage of the planted corners at all five spans. Segmented corner coverage changed from 18/24 and 20/24 to 20/24 and 22/24.

[Annotations](demo/annotations.csv) give zero-based raw data indices and field coordinates. See [the methods](METHODS.md) for all thresholds, [trace results](demo/results.json) and [coverage counts](demo/coverage.json). Tests recover noiseless corners and reject a sloping trace, an incorrect plateau level and duplicate fields.

## Measured magnetic field sweep

![Two measured Hall steps with segmented boundaries and local estimates at two smoothing widths](measured/field.png)

On the 7.6 mK sweep, increasing the full quadratic window from 40 to 240 mT narrows the interval near Rxy = h/e² by **177 mT**. The first accepted sample moves from 3.466 to 3.554 T and the last from 4.992 to 4.903 T. Near 1.5 h/e² the corresponding narrowing is 102 mT. The published field includes a 0.5% rescaling. At the 3.466 T threshold, longitudinal resistance is still 0.48775 kΩ. Neither plateau has known true edges. The simulation cannot establish coverage here.

The [processed sweep](measured/field.json) selects rows, preserves the original units and adds field annotations from [Waseem Hussain, Fig. 1, July 2025](https://doi.org/10.5281/zenodo.16236508), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The notebook repeats the local analysis. To rebuild both fits and the block intervals from the published table run

```sh
mkdir -p local
curl -fL --max-filesize 500000 'https://zenodo.org/records/16236508/files/Fig1.xlsx?download=1' -o local/Fig1.xlsx
python field_trace.py local/Fig1.xlsx
```

## Measured gate sweeps

![Two measured gate sweeps on device D2 at fixed 18 T and 19 T showing differences between Hall contact pairs and edge rules](measured/gates.png)

At fixed **19 T**, changing the top gate with the back gate at −1 V gave a candidate near h/(2e²). On contacts 15→3, the segmented boundaries were −2.074 and −1.768 V. The local rule with a 0.12 V window gave −2.025 and −1.8125 V. It returned a unique interval in only **115 of 199** bootstrap resamples. These exploratory annotations cannot establish precise quantization. Compare [both contacts and fields](measured/annotations.csv) or rerun the analysis on the bundled [subset and diagnostics](measured/traces.json) in the notebook.

Measured rows are adapted from Dohun Kim, Youngwook Kim, Jin Seyoung and Gil Young Cho, [Observation of 1/3 fractional quantum Hall physics in balanced large angle twisted bilayer graphene](https://doi.org/10.5281/zenodo.14280303), 5 December 2024. The [alternative trace audit](measured/alternative.json) uses Yifan Zhao, [Raw data for 3D Quantum Anomalous Hall Effect in Magnetic Topological Insulator Trilayers of Hundred-Nanometer Thickness](https://doi.org/10.5281/zenodo.12747633), 16 July 2024. Both datasets are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The adaptations select rows, convert units, estimate slopes and mark eligibility. These terms apply to the source data.

To reproduce from the published archives, save them in local/ under the original filenames. The readers verify published MD5 values and read selected members without extracting or executing content.

```sh
python gate_trace.py 'local/Source data.zip'
python check_alternative.py 'local/Fig.1.zip'
```

All six DAT headers in the first archive identify **two voltage axes**. Ten Monte Carlo spreadsheets were excluded. The alternative archive provides four Fig. 1b traces with a constant field setpoint in each. Neither source supplies the per-sample calibrated magnetic field needed to verify the synthetic boundaries experimentally. The [methods](METHODS.md) detail these checks.

## Import a separate calibrated field sweep

The following importer expects a single field column and a meter column with the same scaling convention as the Kim et al. record. It is tested on synthetic DAT tables. The original dual-gate maps use gate_trace.py instead. The included candidate targets positive resistance h/(2e²). A fractional plateau or a scan at fixed field requires a separately declared target or axis.

1. Review the record, attribution, license and acquisition notes. Run `python inspect_source.py 'local/Source data.zip'` to check the published archive digest and inventory names without extracting files. Exclude spreadsheets. Check that the selected DAT table contains a field sweep from its headers and experimental notes.
2. Supply one tab-separated UTF-8 table with the first line containing unique column names. Retain the original file locally. Document any necessary header cleanup. Use a single measurement session with one candidate per branch. Set the field unit to T or mT and verify Q from the documented meter sensitivity. Record actual source details in `local/config.json` using this schema.

```json
{
  "file": "local/trace.dat",
  "field": "B",
  "field_unit": "T",
  "axis": "magnetic field",
  "meter": "meter",
  "q_mv": 20,
  "sweep": "example field sweep",
  "record": "record identifier, version, authors and archive checksum",
  "terms": "verified terms for this input"
}
```

3. Run `python study.py --config local/config.json`. Inspect the saved raw rows, metadata, input checksum and directions in `local/results/results.json`. Review the flags in annotations.csv before opening any resolved branch folder. Do not mix independent scans, infer the axis from filenames or treat the illustrative sensitivity as verified.
