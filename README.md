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
  "ggplot2",
  "patchwork",
  "rcarbon",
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
2. **Sample Metadata Table (TSV):** Tab-delimited file listing target individuals and any available uncalibrated radiocarbon dates (`BP` and `SD`):

| Individual_ID | Site | C14_BP | C14_SD |
| :--- | :--- | :---: | :---: |
| `IND001` | `Example_Site_EN` | `6120` | `35` |
| `IND002` | `Example_Site_EN` | `6085` | `30` |
| `IND003` | `Example_Site_EN` | `NA` | `NA` |
| `IND004` | `Example_Site_EN` | `NA` | `NA` |

---

## Usage

> **Note:** The modular release scripts are currently being finalized alongside the OCCUPOMICS methods manuscript. The command-line interface below reflects the upcoming `v1.0` release.

### 1. Standard Run (Unassisted + Automated Helper Screening)
```bash
Rscript run_occupomics.R \
  --geno data/example_dataset \
  --meta data/example_metadata.tsv \
  --site Example_Site_EN \
  --source1 Turkey_N \
  --source2 WHG_pooled \
  --use_helper TRUE \
  --threads 8 \
  --outdir results/Example_Site_EN
```

### 2. Unassisted Baseline Only (No Helper)
```bash
Rscript run_occupomics.R \
  --geno data/example_dataset \
  --meta data/example_metadata.tsv \
  --site Example_Site_EN \
  --source1 Turkey_N \
  --source2 WHG_pooled \
  --use_helper FALSE \
  --threads 8 \
  --outdir results/Example_Site_EN_nohelper
```

---

## Key Parameters & Recommended Defaults

| Parameter | Default | Description |
| :--- | :---: | :--- |
| `--min_target_snps` | `150000` | Minimum target-only called SNPs (1240k panel) required to run DATES; targets below this floor are skipped. |
| `--warn_target_snps` | `300000` | Coverage threshold below which targets receive a transitional-zone warning. |
| `--max_se` | `10` | Maximum allowable DATES standard error (in generations) for QC-passing models. |
| `--min_z` | `2.0` | Minimum allowable DATES Z-score for QC-passing models. |
| `--max_nrmsd` | `0.7` | Maximum allowable normalized root-mean-square deviation (`nrmsd`) of the decay curve fit. |
| `--use_helper` | `TRUE` | Enable automated helper-alone null screening and coverage-aware 8-target helper selection. |
| `--helper_null_max_se` | `15` | SE buffer used in the helper-alone null check to disqualify self-passing helpers. |
| `--n_screen_targets` | `8` | Number of target individuals sampled per replicate during fast helper pre-screening. |
| `--gen_time` | `28` | Generation time in years used to convert DATES generation estimates to calendar years. |
| `--cal_curve` | `intcal20` | Radiocarbon calibration curve passed to `rcarbon::calibrate()`. |
| `--threads` | `4` | Number of CPU cores for parallel DATES execution. |
| `--overwrite` | `FALSE` | Skip already-completed DATES runs for safe checkpoint resumption. |

---

## Main Outputs

All outputs are written to `--outdir`:

- `OCCUPOMICS_individual_results.tsv` — Per-individual SNP counts, coverage tier flags, DATES decay estimates (`Mean`, `SE`, `Z`, `nrmsd`), QC status, projected calendar dates (mean & 95% CI), direct $^{14}\text{C}$ dates (if available), and $^{14}\text{C}$–genetic concordance flags.
- `OCCUPOMICS_helper_null_check.tsv` — Helper-alone null-check diagnostics listing eligible vs. disqualified self-passing helpers.
- `OCCUPOMICS_site_summary.tsv` — Site-wide Universal Admixture Anchor, passing sample counts, concordance rates, and 50%/95% occupation spans (direct $^{14}\text{C}$, genetic-only SPD, and integrated SPD).
- `OCCUPOMICS_site_waterfall.pdf/.png` — Publication-ready plot comparing individual direct $^{14}\text{C}$ distributions, projected genetic dates, and composite site SPDs.

---

## Citation

If you use **OCCUPOMICS** in your research, please cite:

> Fernandes, D. M. et al. (2026). *OCCUPOMICS: Reconstructing archaeological site occupation spans from ancient DNA admixture dating.* (Manuscript in preparation).

Please also cite the underlying tools that OCCUPOMICS builds upon:
- **DATES (v4010):** Chintalapati, M., Patterson, N., & Moorjani, P. (2022). The spatiotemporal patterns of major human admixture events during the European Holocene. *eLife*, 11, e77625; Narasimhan, V. M. et al. (2019). The formation of human populations in South and Central Asia. *Science*, 365(6457), eaat7487.
- **rcarbon:** Crema, E. R., & Bevan, A. (2021). Inference from large sets of radiocarbon dates: software and methods. *Radiocarbon*, 63(1), 23–39.

---

## Funding & Acknowledgements

This project has received funding from the European Union's Horizon Europe research and innovation programme under the Marie Skłodowska-Curie / ERA Fellowship grant agreement **No. 101180633** ([OCCUPOMICS](https://sites.google.com/view/occupomics)), hosted at the Research Centre for Anthropology and Health (CIAS), University of Coimbra, Portugal.

---

## Contact & License

For questions, bug reports, or feature requests, please open an [issue](https://github.com/danimfernandes/occupomics/issues) or visit the [OCCUPOMICS project website](https://sites.google.com/view/occupomics).

Released under the **MIT License** (see `LICENSE` for details).
