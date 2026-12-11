# CosmxFlow

CosmxFlow is a browser-based R Shiny application for Bruker CosMx Spatial Molecular Imager (SMI) data. It takes the CosMx flat files of one or several samples, with the morphology images, cell polygons and transcript positions, through quality control, clustering, annotation, spatial statistics and downstream analyses, without writing code. It is designed for biologists who do not have programming experience.

CosmxFlow is one of the six [SpatioProfiler](https://github.com/GudaLab/SpatioProfiler) applications ([XeniumFlow](https://www.gudalab-rtools.net/XeniumFlow), [MerscopeFlow](https://www.gudalab-rtools.net/MerscopeFlow), [CosmxFlow](https://www.gudalab-rtools.net/CosmxFlow), [GeomxFlow](https://www.gudalab-rtools.net/GeomxFlow), [TetonFlow](https://www.gudalab-rtools.net/TetonFlow), [VisiumFlow](https://www.gudalab-rtools.net/VisiumFlow)).

![CosmxFlow workflow](docs/CosmxFlow_workflow.jpg)

## Features

1. **CosMx Analysis**
    - **Data Upload**: one ZIP per sample, separate files, a built-in example or a saved object
    - **Quality Control**: QC plots, a spatial QC map and cell filters
    - **Normalization and PCA**: LogNormalize or SCTransform; Harmony, CCA or RPCA integration
    - **Clustering and UMAP**: Louvain, SLM or Leiden; sketch-based clustering for large data
    - **Doublet Review**: scDblFinder, with plots before and after removal
    - **Cell Annotation**: SingleR, GPTCelltype (your own API key), marker-based or manual labels
    - **Markers and DE**: Wilcoxon, limma or MAST; volcano plots and heatmaps
    - **Gene Plots**: dot, violin, ridge, feature and spatial plots
    - **Condition Comparison**: cell-level tests or replicate-aware edgeR pseudobulk
2. **Spatial Analysis**
    - **Spatial Images**: cells, segmentation polygons and transcripts on the tissue image
    - **Interactive ROI**: lasso or box selection of cells, saved as regions
    - **Spatial Statistics**: Moran's I, Geary's C and Ripley's L
    - **Neighborhoods and Niches**: niche composition and neighbourhood interaction tests
    - **Spatial Domains**: BANKSY domains with their composition and markers
    - **Spatial Gradients**: genes that change with distance from a region
3. **Advanced Analysis**
    - **Subclustering**: re-cluster and annotate chosen clusters
    - **Trajectory and Pseudotime**: Monocle 3 on the UMAP and on the tissue
    - **Cell-Cell Communication**: CellChat with spatial distance limits and a spatial ligand-receptor screen
    - **Gene Network**: Spearman co-expression networks
    - **GO Enrichment, GSEA and Pathway Analysis**: GO, KEGG, Reactome, WikiPathways and Hallmark against the measured panel, with every enrichment plot style
    - **Pathway and TF Activity**: PROGENy and CollecTRI with decoupleR, or your own signatures with UCell
4. **Outputs**
    - Every figure can be downloaded as JPG, PNG, TIFF, PDF, SVG, BMP, EPS or PS, and every table as CSV.
    - **Bulk Downloads**: one ZIP with a folder for each menu, the run report, the console log and the session information; the analysis object and per-cell data.
    - **Run Log**: every step with its parameters, start time and duration, a live console and Cancel running analysis.
    - **Manual** and **Session Info** pages.

## Use CosmxFlow online

CosmxFlow is available at https://www.gudalab-rtools.net/CosmxFlow

This website is free and open to all users and there is no login requirement.

## Launch CosmxFlow locally

### Prerequisites

- R (>= 4.5; tested with R 4.6)
- Bioconductor (>= 3.22)
- Shiny (>= 1.11)
- RStudio (optional)

Optional:

- Python 3 with NumPy and Pillow (JPEG-2000 support), only for previews of native OME-TIFF pyramid images.

### Installation

Missing R packages are installed automatically the first time the app starts. To install them in advance, run this from the app folder:

```bash
Rscript setup/install_packages.R
```

## Start the app

#### Option 1: Run directly from GitHub

Run the following code in RStudio or R:

```r
install.packages('shiny')
shiny::runGitHub('CosmxFlow', 'GudaLab')
```

#### Option 2: Download the source code from GitHub and run

Download the code (Code > Download ZIP, or `git clone https://github.com/GudaLab/CosmxFlow.git`), then run:

```r
library(shiny)
runApp('/path/to/CosmxFlow', launch.browser = TRUE)
```

Replace `/path/to/CosmxFlow` with the folder that holds `global.R`, `ui.R` and `server.R`.

## Usage

Open **CosMx Analysis > Data Upload**, upload your files or choose a built-in example, and follow the pages in the sidebar. Each page unlocks when the step it needs has finished. A detailed manual, with the result and run time of a reference run for every page, is under the **Manual** tab of the app (https://www.gudalab-rtools.net/CosmxFlow).

## Input data

| Input | Contents |
| --- | --- |
| One ZIP per sample | expression matrix and cell metadata flat files; optionally the morphology images, polygons, transcripts and FOV positions |
| Separate files | the same CosMx files, each in its own upload box |
| Sample manifest (CSV, optional) | sample, condition, batch and donor of each ZIP |
| Saved CosmxFlow object (.rds) | to resume an earlier analysis |

## Example datasets

- **Human liver, normal vs hepatocellular carcinoma**: [Bruker CosMx human liver dataset](https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/human-liver-rna-ffpe-dataset/), FOV001 of each sample, 1,371 cells
- **Normal liver with morphology images**: one sample of the same dataset with its microscopy images

The examples are not stored in this repository. They are downloaded automatically from the CosmxFlow website the first time they are chosen. The same per-sample ZIP files and manifest can be downloaded from the Data Upload page and used as templates for your own data.

## Tested platforms

Windows 10 and 11, and Linux.

## Citation

A paper describing CosmxFlow and the SpatioProfiler suite is in preparation. Until it is published, please cite this repository:

Jagadesan S, Guda C. CosmxFlow (2026). https://github.com/GudaLab/CosmxFlow

## Developers

Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. Part of [Gudalab-Rtools](https://www.gudalab-rtools.net).

Questions and bug reports: please open an issue in this repository.

## License

This project is licensed under the GPL-3.0 License - see the [LICENSE](LICENSE)
