# qRAT — qPCR Relative Expression Analysis Tool <img src="www/logo.svg" align="right" height="150" />

[![R-shiny](https://img.shields.io/badge/Shiny-v1.14.0-blue?logo=shiny&logoColor=white)](https://shiny.posit.co/)
[![BioConductor](https://img.shields.io/badge/BioConductor-v3.23-green)](https://bioconductor.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://img.shields.io/badge/DOI-10.1186/s12859--022--04823--7-blue)](https://doi.org/10.1186/s12859-022-04823-7)

**qRAT** is a comprehensive, R-based application designed to bridge the gap between raw qPCR data and publication-ready results. It automates the entire data processing, from data parsing and quality control to statistical validation and visualization, requiring **zero programming knowledge**.

---

## ✨ Features

* **Single and multiple plates** with inter-plate calibration, one quality filter (Cq range, replicate SD, minimum valid replicates, wells excluded by hand), a replicate overview and an MIQE check of the technical replicates
* **Relative quantification** (dCq, ddCq, fold change) with one or several reference genes; optional **primer efficiency correction** per gene (equivalent to the Pfaffl method), with the efficiency calculated from a dilution series if wanted
* **Reference gene finder** with geNorm, NormFinder and BestKeeper
* **Statistics** with limma (default), Welch t-test or Wilcoxon test, matched samples, a global test for three or more samples, adjusted p-values
* **Sample overview** with heatmap and PCA as quality check
* **Plots** as bar chart, dot plot or box plot, with colour-blind safe palette, SD or SEM, symmetric or asymmetric error bars, single replicates, log axes; export as PDF, SVG or PNG
* **Report** of an analysis as one HTML file (parameters, tables, plots, software versions) and **settings files** to repeat an analysis
* Reads text, Excel and RDML files or pasted tables with sample, gene/target and Cq/Ct (well optional), e.g. exports from QuantStudio/StepOne and Bio-Rad CFX, also with one column per gene; unknown columns are assigned in a dialog; example data can be loaded with one click

---

## 🌐 Web Application

The easiest way to use qRAT is via the hosted web interface:
👉 **[Launch qRAT on shinyapps.io](https://qrat.shinyapps.io/qrat/)**

---

## 💻 Local Installation (using R)

To run qRAT locally, follow these steps:

### 1. Install Dependencies
Ensure you have the latest version of [R](https://cran.r-project.org/) and [RStudio](https://posit.co/download/rstudio-desktop/) installed. Open RStudio and run:

```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

pkgs <- c(
  "shiny", "shinyWidgets", "shinyjqui", "bslib", "bsicons",
  "ggplot2", "ggiraph", "htmlwidgets", "svglite", "dplyr", "tidyr", "data.table", "DT", "rlang",
  "scales", "RColorBrewer", "viridisLite", "ctrlGene", "jsonlite", "htmltools", "readxl", "xml2", "zip", "pkgload",
  "Biobase", "ddCt", "limma"
)

BiocManager::install(pkgs)
```

### 2. Install and Run qRAT

```r
shiny::runGitHub("qRAT", "DaniFlat")
```

---

## Example Data

Not sure where to start? Download the [Sample Dataset (.zip)](https://github.com/DaniFlat/qRAT/raw/main/example_data/qRAT_example_data.zip) to explore qRAT's functionalities immediately. The single files and a short description are in the [example_data](example_data) folder.

---

## 📝 Citation

If you use qRAT in your research, please cite our paper:

> Flatschacher, D., Speckbacher, V. & Zeilinger, S. **qRAT: an R-based stand-alone application for relative expression analysis of RT-qPCR data.** *BMC Bioinformatics* 23, 286 (2022). [https://doi.org/10.1186/s12859-022-04823-7](https://doi.org/10.1186/s12859-022-04823-7)

---

## 🛠 Support & Documentation

* **Manual:** The [qRAT User Guide (PDF)](https://github.com/DaniFlat/qRAT/blob/main/www/qRAT_User_Guide.pdf) is also available within the app's "Help" tab.
* **Homepage:** [Official qRAT Website](https://www.uibk.ac.at/microbiology/services/qrat/)
* **Issues:** Found a bug? Please open an [Issue on GitHub](https://github.com/DaniFlat/qRAT/issues).

Developed with ❤️ at the University of Innsbruck.
