# Sacred Sites Analysis

This folder is now a Quarto project for the sacred-sites analysis workflow.

## Structure

```text
sacred_sites_analysis/
├── R/
│   └── spatial_helpers.R
├── reports/
│   ├── data-preparation.qmd
│   ├── density-diversity.qmd
│   └── net-forest-change.qmd
├── scripts/
│   ├── analyze_density_diversity_spatial.R
│   ├── analyze_net_forest_change.R
│   ├── plot_legacy.R
│   ├── prepare_data.R
│   └── regression_legacy.R
├── _quarto.yml
├── index.qmd
└── sacred_sites_analysis.Rproj
```

## Purpose

- `R/` stores reusable functions.
- `scripts/` stores analysis pipelines and legacy scripts.
- `reports/` stores Quarto pages documenting the workflow.

## Render

From this directory:

```bash
quarto render
```
