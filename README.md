# OCCUPOMICS

[![Project Website](https://img.shields.io/badge/Website-OCCUPOMICS-2980b9)](https://sites.google.com/view/occupomics)
[![Funding](https://img.shields.io/badge/Horizon%20Europe-Grant%20101180633-003399)](https://cordis.europa.eu/project/id/101180633)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.1-276DC3)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

**OCCUPOMICS** is an open-source R pipeline for estimating individual calendar dates and reconstructing archaeological site occupation spans from ancient DNA (aDNA) admixture linkage disequilibrium (LD) decay.

By coupling single-individual admixture dating in **DATES (v4010)** with a minimal subset of direct radiocarbon ($^{14}\text{C}$) measurements (as few as **3–6 dates per site**), OCCUPOMICS projects absolute calendar dates for undated genomes, generates site-wide Summed Probability Distributions (SPDs), and flags discordant or potentially compromised radiocarbon determinations.

<!-- Optional: add your Fig. 1 workflow schematic here once exported to docs/
![OCCUPOMICS Workflow](docs/fig1_workflow.png)
-->

---

## Key Features & Built-in Safeguards

- **Minimal Radiocarbon Anchoring:** Estimates an inverse-variance-weighted site-wide admixture anchor from a small subset of radiocarbon-dated individuals, reducing destructive sampling and AMS costs by ~65–85%.
- **Empirical Target SNP Coverage Guards:** Counts each target individual's own non-missing SNPs directly from the genotype dataset *prior* to modeling or helper pairing:
  - **`≥ 300,000` SNPs (Optimal):** Reliable single-individual unassisted and helper-assisted modeling.
  - **`150,000–299,999` SNPs (Transitional):** Modeling proceeds with an automated coverage warning (unassisted models are evaluated first and retained where passing).
  - **`< 150,000` SNPs (Below Floor):** Skipped by default (`--min_target_snps 150000`, user-configurable) to prevent unreliable decay fits.
- **Automated Helper Screening (Optional Module):**
  - **Helper-Alone Null Check:** Pre-filters candidate helpers from the major ancestral source to `≥ 150,000` SNPs and runs DATES on each helper *alone* against `Source1 + Source2`. Any **self-passing helper** whose own background LD or substructure independently yields a passing decay curve (`Z ≥ 2.0`, `nrmsd ≤ 0.7`, `SE ≤ 15`) is automatically disqualified.
  - **Coverage-Aware 8-Target Pre-Screening:** Screens all eligible helpers against 8 target individuals drawn preferentially from above the coverage floor (reducing helper-selection runtime by up to ~95% compared to exhaustive site-wide screening). If the selected helper fails to outperform the unassisted (`No Helper`) baseline, the pipeline automatically retries on fresh target subsets (up to 2 retries) or falls back cleanly to unassisted modeling.
- **Genetic-Only & Integrated Site SPDs:** Produces both strictly genetic SPDs (for direct benchmarking against radiocarbon ranges) and integrated site occupation spans (incorporating direct $^{14}\text{C}$ dates where available), alongside automated individual-level $^{14}\text{C}$ concordance checks.
- **Parallelized & Resumable:** Multi-core execution via `parallel::mclapply`, safe checkpoint resumption (`--overwrite FALSE`), and deterministic seeding (`101180633`).

---

## Requirements

### External Software
- **[DATES (v4010)](https://github.com/MoorjaniLab/DATES_v4010)** (`dates` binary available on your `$PATH` or specified via `--dates_bin`)
- **[EIGENSOFT / ADMIXTOOLS](https://github.com/DReichLab/EIG)** (`convertf`, optional if converting between `EIGENSTRAT` and `PACKEDANCESTRYMAP`)

### R Environment (`R ≥ 4.1`)
```r
install.packages(c(
  "data.table",
  "dplyr",
  "tidyr",
  "stringr",
  "ggplot2",
  "ggridges",
  "scales",
  "patchwork",
  "optparse"
))
```
*(Standard base/recommended packages `parallel`, `stats`, and `utils` are also used.)*

---

## Installation

```bash
git clone https://github.com/danimfernandes/occupomics.git
cd occupomics
```

Verify that `dates` is accessible from your terminal:
```bash
which dates
```

---

## Input Files

1. **Genotype Dataset:** Standard `PACKEDANCESTRYMAP` (recommended for speed) or `EIGENSTRAT` triplet (`<prefix>.geno`, `<prefix>.snp`, `<prefix>.ind`) containing your target site individuals and the two reference source populations.
2. **Sample Metadata Table (TSV):** Tab-delimited file listing target individuals and any available calibrated radiocarbon 95% intervals (`calBCE` / `calCE`, e.g., as formatted in the AADR):

| Individual_ID | Site | DateInterval |
| :--- | :--- | :--- |
| `IND001` | `Example_Site_EN` | `5208-4996 calBCE` |
| `IND002` | `Example_Site_EN` | `5195-4960 calBCE` |
| `IND003` | `Example_Site_EN` | `NA` |
| `IND004` | `Example_Site_EN` | `NA` |

---

## Usage

---

## Citation

If you use **OCCUPOMICS** in your research, please cite:

> Fernandes, D. M. et al. (2026). *OCCUPOMICS: Reconstructing archaeological site occupation spans from ancient DNA admixture dating.* (Manuscript in preparation).

Please also cite **DATES (v4010)**, which OCCUPOMICS builds upon:
- Chintalapati, M., Patterson, N., & Moorjani, P. (2022). The spatiotemporal patterns of major human admixture events during the European Holocene. *eLife*, 11, e77625.
---

## Funding & Acknowledgements

This project has received funding from the European Union's Horizon Europe research and innovation programme under the Marie Skłodowska-Curie / ERA Fellowship grant agreement **No. 101180633** ([OCCUPOMICS](https://sites.google.com/view/occupomics)), hosted at the Research Centre for Anthropology and Health (CIAS), University of Coimbra, Portugal.

---

## Contact & License

For questions, bug reports, or feature requests, please open an [issue](https://github.com/danimfernandes/occupomics/issues) or contact me directly at daniel.fernandes[at]uc.pt.

Released under the **MIT License** (see `LICENSE` for details).
