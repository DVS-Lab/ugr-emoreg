# Differences in other-directed emotion regulation track connectivity between amygdala and prefrontal regions during fairness decisions

This repository contains behavioral analyses and figure files for an Ultimatum Game study of 138 adults. The R code uses trial records, survey scores and previously extracted brain measures. It does not run whole-brain analyses.

## Find the results

- [Analysis notes](docs/analysis.md) explain the trial-level models, saved participant slopes and separate recomputation.
- [R Markdown](code/BehavioralMainAnalyses_Figures.Rmd) reads the two CSVs in [data](data/). The [archived HTML report](BehavioralMainAnalyses_Figures.html) preserves earlier output. Its figure labels and explanation of slope differences predate the analysis notes.
- The six complete main TIFFs are in [figures/assembled/](figures/assembled/). The [figures/](figures/) directory holds the plot PDFs and five supplemental TIFFs.

## Verify the imaging results

The [imaging checks](docs/imaging.md) compare existing FSL outputs with [reference values from the public images](results/imaging_reference.json). They use Python 3.9 or later and run independently of the behavioral models. The reference values include cluster extents, peak Z statistics and MNI coordinates. Checking the original cluster probabilities requires the corresponding fitted reports.

## Render the analysis

Use a working copy. Rendering replaces the HTML report, plot PDFs and supplemental TIFFs. The assembled main figures are prepared separately.

Run this command from the repository root. Rendering requires R with Cairo graphics, Pandoc, `rmarkdown` and the packages in the setup chunk.

```sh
Rscript -e 'rmarkdown::render("code/BehavioralMainAnalyses_Figures.Rmd", output_dir = ".")'
```

## Related resources

[Study preprint](https://doi.org/10.64898/2026.05.14.724908) · [Parent dataset on OpenNeuro](https://doi.org/10.18112/openneuro.ds005123.v1.1.2) · [Statistical maps and masks on NeuroVault](https://neurovault.org/collections/23412/)
