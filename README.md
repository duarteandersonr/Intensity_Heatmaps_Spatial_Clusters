# Intensity Heatmaps for the Delineation of Irregular Spatial Clusters

Official **R** implementation and simulation workflows accompanying the paper:

> **Moura, F. R., Duczmal, L. H., Quinino, R. C., Duarte, A. R., & Martins, H. S. R. (2026).** *Intensity Heatmaps for the Delineation of Irregular Spatial Clusters.* Journal of Statistical Computation and Simulation (forthcoming).

## Overview

Spatial cluster visualization frameworks based on circular scanning windows often suffer from spatial overestimation and boundary dilution when delineating irregularly shaped risk patterns. This repository provides the R source code for the **Selective Intensity Function (SIF)**—a non-parametric plausibility delineation framework that integrates data-driven **Selective Sets** and the **Circular Occupancy (CO)** compactness metric into a multi-objective optimization model—alongside the classical **Circular Intensity Function (CIF)** for comparative evaluation.

The repository includes both general-purpose standalone implementations of CIF and SIF and reproducible Monte Carlo simulation scripts for the **US Northeast benchmark** ($m = 245$ counties), evaluating spatial recovery via the **Soft Overlap Coefficient (SOC)** and **Soft Balanced Accuracy (SBA)**.

## Repository Structure

* `Script_CIF.R` – General standalone R implementation of the Circular Intensity Function (CIF).
* `Script_SIF.R` – General standalone R implementation of the Selective Intensity Function (SIF) using Selective Sets, Circular Occupancy, and Pareto front extraction.
* `CIF_HA_NE-US.R` – Monte Carlo simulation script evaluating CIF under the alternative hypothesis ($H_A$) across artificial clusters on the US Northeast benchmark, outputting summary metrics (SOC, SBA, inner MC runtime), `.rds`/`.txt` reports, and PDF heatmaps.
* `SIF_HA_NE-US.R` – Memory-safe, vectorized R simulation script evaluating SIF under $H_A$ on the US Northeast benchmark, paired with `CIF_HA_NE-US.R` under identical random seeds.
* `ne_aux.txt` – Spatial dataset for the US Northeast benchmark ($m = 245$ counties), containing region IDs, centroid coordinates (`x`, `y`), at-risk population, and baseline case counts.

## Requirements

The scripts were developed and tested in **R**. Before running the code, install the required packages:

```r
# Required for general standalone scripts (Script_CIF.R, Script_SIF.R)
install.packages("dplyr")

# Additional packages required for US Northeast simulations and PDF heatmaps
install.packages(c("smerc", "sf", "ggplot2", "scales"))
