# Reading guide

The box is scored on simulated sweeps. The measured workbook supplies a row check only.


[Overview](../README.md) · [Article](../article.md) · [Article PDF](article.pdf) · [Article offline](article.html) · [Report PDF](report.pdf) · [Report offline](report.html) · [Report source](report.md) · [Summary](summary.pdf) · [Slides](slides.pdf) · [Experiment](experiment.html) · [Data dictionary](data/DATA.md) · [Number sources](numbers.json)

## Figures

[`01-story`](figures/01-story.svg) · [PNG](figures/01-story.png) · [editable drawing](figures/01-story.excalidraw)  
Can both corners be trusted at once? The drawings show the idea. All coverage counts are simulated.

[`00-sample`](figures/00-sample.svg) · [PNG](figures/00-sample.png) · [editable drawing](figures/00-sample.excalidraw)
A Hall measurement in outline. The curve at right sketches what the simulation represents.

[`02-targets`](figures/02-targets.svg) · [PNG](figures/02-targets.png) · [editable drawing](figures/02-targets.excalidraw)  
The planted corners describe the underlying ramp. The threshold pair describes what a rule would accept on a clean grid.

[`03-sweep`](figures/03-sweep.svg) · [PNG](figures/03-sweep.png) · [CSV](data/03-sweep.csv) · [article](figures/a03-sweep.svg)  
One simulated slow wander trace, seed 301373. The clean curve is shown in orange. The observations are blue.

[`04-pairs`](figures/04-pairs.svg) · [PNG](figures/04-pairs.png) · [editable drawing](figures/04-pairs.excalidraw)  
The two errors from one draw share the same noise. A common cutoff sets both half widths.

[`05-earlier`](figures/05-earlier.svg) · [PNG](figures/05-earlier.png) · [CSV](data/05-earlier.csv)  
Earlier primary family, 400 simulated traces. Bars show 95% Wilson intervals. Grey marks the preset coverage band. Separate bars must both succeed.

[`05-weather`](figures/05-weather.svg) · [PNG](figures/05-weather.png) · [editable drawing](figures/05-weather.excalidraw)
An analogy for transfer. A fence chosen for brief gusts may fail under a sustained push.

[`06-freeze`](figures/06-freeze.svg) · [PNG](figures/06-freeze.png) · [editable drawing](figures/06-freeze.excalidraw)  
Order of decisions according to the design record. The added controls are separate from the sealed conditions.

[`07-coverage`](figures/07-coverage.svg) · [PNG](figures/07-coverage.png) · [CSV](data/07-coverage.csv) · [article](figures/a07-coverage.svg)  
Fitted noise model on six sharp conditions. Each dot counts joint hits out of 64. Lines show 95% Wilson limits. Grey spans 92 to 98%.

[`08-blocks`](figures/08-blocks.svg) · [PNG](figures/08-blocks.png) · [CSV](data/08-blocks.csv) · [article](figures/a08-blocks.svg)  
Blocks of residuals, same six conditions. Each bar is a 95% Wilson interval for the hit rate on 64 simulated sweeps.

[`09-miss`](figures/09-miss.svg) · [PNG](figures/09-miss.png) · [CSV](data/09-miss.csv) · [article](figures/a09-miss.svg)  
The same sweep as Figure 3. Each blue estimate and its orange interval are shown relative to the corresponding planted field. Zero marks truth.

[`10-wander`](figures/10-wander.svg) · [PNG](figures/10-wander.png) · [editable drawing](figures/10-wander.excalidraw)  
A proposed mechanism for a displaced corner. The sketches describe a possibility without measuring its contribution.

[`11-sides`](figures/11-sides.svg) · [PNG](figures/11-sides.png) · [CSV](data/11-sides.csv)  
Counts of misses on 64 sweeps per row. The three portions distinguish left only, right only and both. Each failed pair counts once.

[`12-reseed`](figures/12-reseed.svg) · [PNG](figures/12-reseed.png) · [CSV](data/12-reseed.csv) · [article](figures/a12-reseed.svg)  
Ten new streams per condition after the main results. Fitted method on the same 64 sweeps. The shaded counts meet the band. Some white and heavy tail points coincide.

[`13-width`](figures/13-width.svg) · [PNG](figures/13-width.png) · [CSV](data/13-width.csv)  
Mean full width of the left side in millitesla, 64 sweeps per condition. A line connects methods within each row.

[`14-threshold`](figures/14-threshold.svg) · [PNG](figures/14-threshold.png) · [CSV](data/14-threshold.csv) · [article](figures/a14-threshold.svg)  
Threshold pairs on the six sharp conditions. Fitted method at 0.36 T span. Each line shows 95% Wilson limits from 64 sweeps.

[`15-workbook`](figures/15-workbook.svg) · [PNG](figures/15-workbook.png) · [CSV](data/15-workbook.csv)  
Exploratory edges in the measured workbook. Each segment connects two fields at one level and smoothing span. These are not confidence intervals.

[`16-closing`](figures/16-closing.svg) · [PNG](figures/16-closing.png) · [editable drawing](figures/16-closing.excalidraw)  
A decision map for a new sweep. The count refers to the fitted model and the sharp corner target.
