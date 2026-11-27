# gpsw_paper

Scripts to generate Figures 3–5 and Supplementary Figure S1 of the GPSW manuscript.

## Create and activate the environment

```bash
mamba env create -f environment.yaml
mamba activate gpsw_2026
```

## Run the scripts

From the repository root:

```bash
Rscript figure_3.R
Rscript figure_4.R
Rscript figure_5.R
Rscript supplementary_figure_s1.R
```

The figures are written to `figures/`.
