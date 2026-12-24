# Figure and reporting standards

## Reading a result

Download **图件包** from a completed web job, or follow `figure_package.url` in the MCP `get_job` response. The same authenticated job route serves all downloads. Keep `run.json` and the underlying result tables with the figures. The last line of `figure-notes.txt` identifies the corresponding run record by SHA-256. Counts refer to that run. A matching digest identifies a file but does not establish the validity of a scientific claim.

* The catalog contains 43 analysis workflows and one batch coordinator. Availability depends on the connector mode, inputs and software installed on the host. The coordinator links to individual sample results. Metadata-only GEO records have no expression missingness plot.
* A figure archive contains matching PNG, SVG and PDF files for each rendered plot. Study reports can contain multiple plots, and spatial analyses may have one set per section. GEO import and identifier annotation can run without Matplotlib and then supply an SVG alone. Older jobs keep their original downloads.
* Generated labels and notes use English. User-specified names and units remain as submitted. Where a plot uses a compact identifier, consult its output table for the mapping. Chinese web instructions and HTML reports remain available.
* Print figures target 183 mm width and 450 dpi. Tall pages above 10 inches and the separate slide preset use 300 dpi. SVG keeps labels as text. PDF embeds TrueType glyphs. Dense point clouds may use raster layers beneath vector axes and labels.
* Check sample identity, missing data, contrast direction, replication and the units before interpreting an effect. The workflow-specific notes explain the denominator or reference. Inspect the actual labels at final reproduction size, especially for custom names and densely populated panels.

## Typography

The package includes the original regular and semibold [Adobe Source Sans 3](https://github.com/adobe-fonts/source-sans/tree/6ff242b93a9b863cbe55a27630e0d2d26bcc11de) fonts under the [SIL Open Font License 1.1](../scripts/fonts/LICENSE.md). The workbench serves them from the same host. PDF embeds glyphs and PNG preserves the rendered appearance. Install the supplied fonts on the editing machine for matching SVG typography. Standalone HTML uses installed system fonts when Source Sans 3 is unavailable. Chinese labels require CJK font coverage.

## Evidence behind the defaults

The [Nature figure specifications](https://research-figure-guide.nature.com/figures/preparing-figures-our-specifications/) and [export guidance](https://research-figure-guide.nature.com/figures/building-and-exporting-figure-panels/) inform page width, text size and editable lettering. These are working defaults. A journal may require other dimensions, resolution or file types.

Small-sample distributions show individual observations where possible, following [Weissgerber et al., PLOS Biology, 2015](https://doi.org/10.1371/journal.pbio.1002128). Directional volcano plots use distinct shapes and hues. Continuous measurements and categorical labels use different encodings, following [Crameri et al., Nature Communications, 2020](https://doi.org/10.1038/s41467-020-19160-7). The survival plot follows [KMunicate, BMJ Open, 2019](https://doi.org/10.1136/bmjopen-2019-030215). Each column partitions the group into those still at risk and cumulative events and censoring immediately before that time. Ties remain at risk. Two-group figures show pointwise 95% limits using Greenwood variance and the log-log transformation at interior probabilities. Curves for three or more groups omit the bands to avoid overlapping regions. The reference check compares the bounds to R survival.

The proteomics plate places missingness and distributions above pairwise correlations and PCA to make differences in observation coverage visible alongside sample structure. See the multi-panel comparisons in [HarmonizR, Nature Communications, 2022](https://doi.org/10.1038/s41467-022-31007-x). Cell values are printed for up to eight samples. If all finite correlations exceed 0.5, the sequential color scale starts at the minimum rounded down to a tenth, capped at 0.9. Other matrices use a diverging scale from −1 to 1. Use the printed scale for each plate. The differential figures pair a complete volcano plot with up to eight tested effects ranked by increasing BH-adjusted P, then decreasing absolute change and identifier. Long IDs include their rank and abbreviated ends. Non-ASCII IDs are shown by rank. Protein and metabolite intervals come from the underlying tests and are nominal, without correction for selection or multiplicity. A rank alone does not imply significance.

## Verification

GitHub Actions exercises job submission, browser downloads, MCP responses and existing numerical reference tests. The print-artwork job independently reads exported PDFs and SVGs, checks text size, page boundaries, PNG resolution and archive integrity on selected examples, and publishes contact sheets for visual review. The structure package separately checks the browser and MCP paths against public 2XHT data. Automated checks cannot establish that arbitrary user labels will fit, that a method suits a particular study or that a figure is ready for submission.
