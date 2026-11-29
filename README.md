# GI_PDOs_glycoprofiling_CGR_2026

R code and supporting files for the manuscript:

> **Region-resolved glycomics of human gastrointestinal organoids reveals terminal O-glycan remodeling and matrix-associated signatures**
>
> José Pires, Marina Sanges-Ametlle, Eric Rochat, Aleksander J. Nowak, Luisa Marie Schmidt, Pilar Samperio-Ventayol, Sally Dabelsteen, Sergey Y. Vakhrushev, Jesper V. Olsen, Noortje de Haan, Sina Bartfeld, Hans H. Wandall
>
> Center for Glycocalyx Research (CGR), University of Copenhagen

## About the study

We profiled patient-derived organoids (PDOs) from human stomach, jejunum and colon. Each was grown in maintenance (N) and lineage-commitment (LC) medium. We used mass spectrometry-based proteomics, O-glycomics and N-glycomics, together with lectin staining and public single-cell RNA-seq data.

- Proteomics showed that the PDOs keep their regional epithelial identity.
- O-GalNAc glycans differed by region. Gastric PDOs had more short, fucosylated glycans. Intestinal PDOs had more sialylated and longer core-2 glycans. Mature core-3 glycans from the colon were poorly represented.
- N-glycan profiles were strongly affected by leftover Matrigel.

This repository matches the revised manuscript version of 24 November 2026.

## Repository contents

| Folder / file | What it contains | Figures |
|---|---|---|
| `1. Proteomics (R)/` | `Proteomics_analysis.R`, input reports and gene lists | Fig. 1c–e, Fig. 4b, Suppl. Fig. 1a, c, d |
| `2. O-glycomics (R)/` | `Oglycans_analysis_classification.R` | Fig. 2b, c, e, Fig. 3b, Suppl. Fig. 2a, b |
| `3. N-glycomics (R)/` | `Nglycans_analysis_classification.R` | Fig. 4d–e, Fig. 5a, c–e, Suppl. Fig. 3b–d |
| `4. Skyline Exports (sky)/` | Skyline documents with the curated O- and N-glycan transition lists | Input for the glycomics |
| `mirage_filled_JosePires_GI_PDO_glycomics.xlsx` | MIRAGE checklist (sample prep, LC, MS) for the glycomics data | – |

Each analysis folder has its own README (`README_*.txt`). It lists the input files, the settings, the processing steps and the outputs. Please read it before running a script. The glycomics READMEs call the scripts `Oglycans_analysis.R` and `Nglycans_analysis.R`. These are the same scripts as the `*_classification.R` files in this repository.

## How to run

All scripts were written for R 4.4.1. Each script checks for the packages it needs, but does not install them. The package lists are in each folder's README.

```bash
# Proteomics: set the input paths and OUTPUT_ROOT at the top of the script first
Rscript "1. Proteomics (R)/Proteomics_analysis.R"

# O-glycans: folder with the Skyline reports, then an output folder
Rscript "2. O-glycomics (R)/Oglycans_analysis_classification.R" /path/to/reports /path/to/O_Glycan_Output

# N-glycans: input root folder, then an output folder
Rscript "3. N-glycomics (R)/Nglycans_analysis_classification.R" /path/to/input /path/to/N_Glycan_Output
```

Use a new output folder for each run, as files with the same name are overwritten.

Notes:

- The proteomics script expects `Proteins_to_highlight.xlsx`. In this repository the file is called `2. Proteins_to_highlight.xlsx`. Rename it or change `HIGHLIGHT_FILE` in the script.
- `1. Proteomic files names.xlsx` is a reference key that links raw file names to donors and conditions. The script does not read it.
- The Skyline reports (CSV/Excel) used by the glycomics scripts are exported from the `.sky` documents. The raw glycomics data are on GlycoPOST (see below).

## Sample labels

- **N** = maintenance medium (NM). **LC** = lineage commitment (NIC for gastric, EIF for intestinal PDOs).
- Donors: stomach #1.1 and #1.2, jejunum #2, colon #3.1 and #3.2.
- Each donor was sampled across three to four passages. Technical replicates and passages are averaged before analysis. They are not independent donors.

## Data availability

- Proteomics raw data: ProteomeXchange / PRIDE, **PXD079586**
- Glycomics raw data: GlycoPOST, **GPST000721**
- Processed glycan lists, transition lists and supplementary tables: Supplementary Data of the manuscript

Native-tissue single-cell RNA-seq panels, microscopy and lectin flow cytometry are not part of this repository. Structure drawings and extracted-ion chromatograms (Suppl. Fig. 2d) were made outside R. Final graph formatting was done in GraphPad Prism 8.4.2.

## Contact

For questions about the code, please open an issue in this repository.
