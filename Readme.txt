Quantitative Spatial Analysis of D-Day Airborne Drops

This repository contains the datasets and R scripts used to analyze the spatial dispersion of the 82nd and 101st Airborne Divisions during Operation Neptune (June 6, 1944). The study applies Spatial Point Pattern Analysis (SPPA) and DBSCAN clustering to evaluate tactical cohesion.

Repository Structure
1. Root Directory Scripts
data_processing.R: Handles initial data cleaning, coordinate transformation (unifying Map 1 and Map 2 systems), and outlier correction. It generates the unified drops.txt and PZ.txt files.

spatial_analysis.R: The core analytical script. It performs:

CSR Tests (Quadrant and Kolmogorov-Smirnov) to evaluate randomness.

KDE (Kernel Density Estimation) for tactical heatmaps.

PERMANOVA & Dunn tests for multivariate spatial variance.

DBSCAN Clustering (eps=0.5/1.0, minPts=20) to identify tactical nuclei.

2. The /data Folder
This subfolder contains all the necessary inputs for the analysis:

Drop Zones (Drop Zone [A-T].csv): Raw coordinates (x, y) for each individual landing zone.

Planned Zones (Elipse_[A-T].csv): Digitized coordinates defining the theoretical target areas (ellipses).

Centroids (centroids_82.csv & centroids_101.csv): Theoretical target centers for each division used for error quantification.

Processed Data:

drops.txt: Unified landing dataset (output of the processing script).

PZ.txt: Unified planned zones dataset (output of the processing script).

Requirements
To run these scripts, you will need R and the following packages:
tidyverse, spatstat, ggplot2, vegan, FSA, dbscan, plotrix, and pairwiseAdonis.

Workflow & Reproducibility
Preparation: Ensure the /data folder contains all the raw CSV files shown in the file structure.

Step 1: Execute data_processing.R. This script reads the raw data from the subfolder and exports drops.txt and PZ.txt to the same folder.

Step 2: Execute spatial_analysis.R. It uses the processed files to run the statistical models and generate the final visualizations (Violin plots, KDE maps, and DBSCAN clusters).