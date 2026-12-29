# Data behind the figures

The box is scored on simulated sweeps. The measured workbook supplies a row check only.


Run report/figures.py from the study root. The article versions use the same rows. T denotes tesla, mT millitesla, and ohm is the unit of resistance. Limits called low and high on coverage plots are Wilson limits in percent. Hits require both edges unless the label specifies separation. The denominator is the number of returned intervals. Every sharp corner case plotted returned a box.

The earlier comparison uses [joint results](../../joint/summary.json). Coverage by law, misses by side and mean left widths in mT use the [held-out summary](../../holdout/summary.json). The example sweep and signed errors use [one simulated miss](../../holdout/miss.json). Subtraction of the planted field and conversion to mT were made for this report. Later counts use [resampling streams](../../holdout/reseed.json) in the order of the four conditions in [settings](../../holdout/settings.json). The [workbook check](../../holdout/measured.json) gives exploratory edges and the level as a multiple of the resistance quantum.


[`03-sweep`](03-sweep.csv)  
One simulated slow wander trace, seed 301373. The clean curve is shown in orange. The observations are blue.  
Fields in order are `field_T`, `observed_ohm`, `clean_ohm`.

[`05-earlier`](05-earlier.csv)  
Earlier primary family, 400 simulated traces. Bars show 95% Wilson intervals. Grey marks the preset coverage band. Separate bars must both succeed.  
Fields in order are `label`, `hits`, `traces`, `percent`, `low`, `high`.

[`07-coverage`](07-coverage.csv)  
Fitted noise model on six sharp conditions. Each dot counts joint hits out of 64. Lines show 95% Wilson limits. Grey spans 92 to 98%.  
Fields in order are `label`, `hits`, `traces`, `percent`, `low`, `high`.

[`08-blocks`](08-blocks.csv)  
Blocks of residuals, same six conditions. Each bar is a 95% Wilson interval for the hit rate on 64 simulated sweeps.  
Fields in order are `label`, `hits`, `traces`, `percent`, `low`, `high`.

[`09-miss`](09-miss.csv)  
The same sweep as Figure 3. Each blue estimate and its orange interval are shown relative to the corresponding planted field. Zero marks truth.  
Fields in order are `side`, `error_mT`, `low_mT`, `high_mT`.

[`11-sides`](11-sides.csv)  
Counts of misses on 64 sweeps per row. The three portions distinguish left only, right only and both. Each failed pair counts once.  
Fields in order are `law`, `left_only`, `right_only`, `both`.

[`12-reseed`](12-reseed.csv)  
Ten new streams per condition after the main results. Fitted method on the same 64 sweeps. The shaded counts meet the band. Some white and heavy tail points coincide.  
Fields in order are `stream`, `C1`, `C2`, `C3`, `C4`.

[`13-width`](13-width.csv)  
Mean full width of the left side in millitesla, 64 sweeps per condition. A line connects methods within each row.  
Fields in order are `law`, `fitted`, `blocks`.

[`14-threshold`](14-threshold.csv)  
Threshold pairs on the six sharp conditions. Fitted method at 0.36 T span. Each line shows 95% Wilson limits from 64 sweeps.  
Fields in order are `label`, `hits`, `traces`, `percent`, `low`, `high`.

[`15-workbook`](15-workbook.csv)  
Exploratory edges in the measured workbook. Each segment connects two fields at one level and smoothing span. These are not confidence intervals.  
Fields in order are `target_RK`, `span_mT`, `left_T`, `right_T`.
