# Alysandratos_iAEC2s

Analysis code for:

> **Patient-specific iPSCs carrying an *SFTPC* mutation reveal the intrinsic alveolar epithelial dysfunction at the inception of interstitial lung disease**
> Alysandratos KD, Russo SJ, Petcherski A, Taddeo EP, Acín-Pérez R, Villacorta-Martin C, Jean JC, Mulugeta S, Rodriguez LR, Blum BC, Hekman RM, Hix OT, Minakin K, Vedaie M, Kook S, Tilston-Lunel AM, Varelas X, Wambach JA, Cole FS, Hamvas A, Young LR, Liesa M, Emili A, Guttentag SH, Shirihai OS, Beers MF, Kotton DN
> *Cell Reports* 2021;36(9):109636
> DOI: [10.1016/j.celrep.2021.109636](https://doi.org/10.1016/j.celrep.2021.109636) · PMID: [34469722](https://pubmed.ncbi.nlm.nih.gov/34469722/) · PMCID: [PMC8432578](https://pmc.ncbi.nlm.nih.gov/articles/PMC8432578/)

---

## 1. CReM Project ID(s)

| CReM Project ID | Timepoint | Samples | Libraries |
|---|---|---|---|
| `18_03_21_kostas` | D114 | B2, C11 | 3 (B2, C11, C11_b) |
| `18_09_25_kostas` | D30 | B2, C11 | 2 |
| `19_10_29_kostas` | D113 | B2, C11 | 2 |

Each directory in this repository is named for its CReM Project ID, matching the
Bioinformatics Core project index.

## 2. Data availability

| Data | Repository | Accession |
|---|---|---|
| Single-cell RNA-seq | NCBI GEO | [GSE160801](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160801) |
| Proteomics | PRIDE | [PXD022334](https://www.ebi.ac.uk/pride/archive/projects/PXD022334) |

No data files are stored in this repository.

## 3. Interactive exploration

<!-- TODO: add the ShinyCell / cellxplorer instance for this dataset if one exists -->

## 4. Figure-to-code map

<!-- TODO: map each directory's scripts to the manuscript panels they produce.
     Reviewers and readers arrive asking "which code made Figure 4C"; this table
     is the single most useful thing in the README. -->

| Figure | Script | Produces |
|---|---|---|
| | | |

### Single-cell transcriptomics

| Directory | Timepoint | Contents |
|---|---|---|
| `18_03_21_kostas/` | D114 | 2 samples across 3 libraries (B2, C11, C11_b) |
| `18_09_25_kostas/` | D30 | 2 samples, 2 libraries (B2, C11) |
| `19_10_29_kostas/` | D113 | 2 samples, 2 libraries (B2, C11) |

### Proteomics

Processed with [Omics_Notebook](https://github.com/cnsb-boston/Omics_Notebook)
(BU Center for Network Systems Biology).

## 5. Environment

<!-- TODO: R version and key package versions used for the published analysis.
     `sessionInfo()` output pasted here is enough if renv was not used. -->

## 6. How to reproduce

```bash
git clone https://github.com/CReM-BU/Alysandratos_iAEC2s.git
cd Alysandratos_iAEC2s
# download the GSE160801 processed matrices into data/
```

<!-- TODO: order of execution -->

## 7. Contact

- Corresponding author: Darrell N. Kotton (dkotton@bu.edu)
- Bioinformatics Core: https://crem-bu.shinyapps.io/CReM-BioinformaticsCore/

## 8. How to cite

Cite the paper above. To cite the code, use the `Cite this repository` button
(from `CITATION.cff`).

---

Produced by the [CReM Bioinformatics Core](https://crem.bu.edu/), Boston University.
