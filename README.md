# Capstone: Differential Expression Analysis of Lung Adenocarcinoma (GSE10072)

## Biological Question

Which genes show statistically robust expression differences between primary lung adenocarcinoma tumors and non-involved lung tissue in the public Landi et al. dataset (`GSE10072`), and how much of that signal holds up after multiple-testing control, matched-patient pairing, and smoking-status stratification?

## Dataset

- **Source:** NCBI GEO accession [`GSE10072`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10072) (*Gene expression signature of cigarette smoking and its role in lung adenocarcinoma development and survival*, Landi et al., *PLoS ONE* 2008, PMID `18297132`).
- **Platform:** Affymetrix Human Genome U133A Array (`GPL96`), `22,283` probes, RMA log2-normalized.
- **Samples (`N = 107` from `74` unique subjects):**
  - `58` Adenocarcinoma of the Lung (`24` Current Smokers, `18` Former Smokers, `16` Never Smoked; `35` Male, `23` Female)
  - `49` Normal Lung Tissue (`16` Current Smokers, `18` Former Smokers, `15` Never Smoked; `34` Male, `15` Female)
  - `33` subjects contribute **both** a tumor and a matched non-tumor lung sample (`66` paired samples); `41` subjects contribute only one tissue (`25` tumor-only, `16` normal-only).

The untouched NCBI GEO gzip files are stored in [`data/`](data/) so the analysis reproduces directly from disk without network calls.

## Statistical Approach & Multiple-Testing Control

Because RMA expression values are already on a log2 scale, group differences (`mean(Tumor) - mean(Normal)`) correspond directly to `log2` fold-changes (`log2FC`).

1. **Primary test:** Two-sided **Welch's t-test** (unequal variances) across all `22,283` probes (`Tumor n=58` vs. `Normal n=49`), computing exact Student's $t$ p-values via the regularized incomplete beta function.
2. **Multiple-testing control:** Applied **Benjamini-Hochberg FDR** (`q < 0.05`) across all `22,283` tests and compared it against naive `p < 0.05` and strict **Bonferroni** (`p < 2.24e-06`), combined with a practical effect-size filter (`|log2FC| >= 1.0`, i.e., >= 2-fold difference).
3. **Sensitivity checks for confounders:**
   - **Matched-patient pairing (`n = 33` pairs):** Paired t-test on within-subject `(Tumor - Normal)` differences (`df = 32`) with BH FDR control, removing inter-individual variation (age, sex, germline genetics, cumulative smoking exposure).
   - **Never-smoked subgroup (`16` Tumor vs. `15` Normal):** Welch's t-test with BH FDR control to verify whether tumor-vs-normal hits persist without active or former smoking.
   - **Smoking effect in Normal lung (`Current n=16` vs. `Never n=15`):** Welch's t-test with BH FDR control as both a positive biological control and a measure of smoking-driven variance in non-tumor tissue.

## Key Results

Full summary metrics are saved in [`results/analysis_summary.txt`](results/analysis_summary.txt), top hits in [`results/top_differentially_expressed_probes.csv`](results/top_differentially_expressed_probes.csv), smoking-in-normal hits in [`results/top_smoking_normal_probes.csv`](results/top_smoking_normal_probes.csv), and all 22,283 probes in [`results/differential_expression_all_probes.csv`](results/differential_expression_all_probes.csv).

| Comparison | Naive `p < 0.05` | BH FDR `q < 0.05` | Bonferroni `p < 2.24e-6` | FDR `< 0.05` & `\|log2FC\| >= 1` |
|---|---:|---:|---:|---:|
| Tumor (`58`) vs. Normal (`49`) | `12,061` | `11,058` | `4,937` | `859` |
| Paired Tumor–Normal (`33` pairs) | — | `10,309` | — | `817` |
| Never-Smoked Tumor (`16`) vs. Normal (`15`) | — | `6,498` | — | — |
| Normal Lung: Current (`16`) vs. Never (`15`) | `4,003` | `440` | — | — |

- **Why multiple-testing control is decisive in subtler contrasts:** In the tumor-vs-normal contrast, nearly half the array shifts strongly (`11,058` probes at BH `q < 0.05`), so combining FDR with `|log2FC| >= 1.0` (`859` probes) is needed to focus on large changes rather than tiny statistically non-zero shifts. By contrast, when comparing `Current` vs. `Never` smokers in normal lung, **`4,003` probes pass naive `p < 0.05`**, but **only `440` survive BH `q < 0.05`** (~89% of naive hits fail FDR). Reassuringly, the top three smoking-associated probes in normal lung are all independent probes for **`CYP1B1`** (`log2FC = +1.44` to `+2.20`, `q = 8.87e-07` to `6.51e-05`), a classic polycyclic aromatic hydrocarbon metabolism enzyme induced by tobacco smoke.
- **Robustness across pairing and smoking stratification:** All `859 / 859` (`100%`) full-cohort `FDR < 0.05 & |log2FC| >= 1.0` probes remain significant in the paired-patient analysis (`paired_fdr_q < 0.05`), and `840 / 859` (`97.8%`) remain `q < 0.05` when restricting strictly to never-smokers.

### Representative Top Hits

| Probe | Gene | Direction | `log2FC` | Welch `p` | BH `q` | Paired `q` | Biological context |
|---|---|---|---:|---:|---:|---:|---|
| `209875_s_at` | `SPP1` | Up | `+4.36` | `1.78e-37` | `3.97e-34` | `6.32e-14` | Secreted phosphoprotein 1 (osteopontin); ECM & macrophage/tumor signaling |
| `201577_at` | `NME1` | Up | `+1.75` | `1.95e-31` | `6.88e-29` | `6.32e-13` | Nucleoside diphosphate kinase A; nucleotide metabolism / proliferation |
| `212353_at` | `SULF1` | Up | `+2.36` | `2.28e-26` | `2.91e-24` | `8.91e-10` | Extracellular sulfatase; stromal / growth-factor remodeling |
| `209074_s_at` | `FAM107A` | Down | `-3.37` | `6.64e-44` | `1.48e-39` | `8.34e-18` | Frequently down-regulated in solid lung tumors |
| `210081_at` | `AGER` | Down | `-4.42` | `4.77e-38` | `1.52e-34` | `6.09e-16` | Alveolar type I epithelial cell marker (RAGE) |
| `204677_at` | `CDH5` | Down | `-2.62` | `1.32e-40` | `9.78e-37` | `6.09e-16` | Vascular endothelial VE-cadherin |
| `208982_at` | `PECAM1` | Down | `-1.81` | `3.36e-39` | `1.87e-35` | `3.74e-16` | Endothelial CD31 (also confirmed by `208981_at`, `log2FC = -1.69`) |
| `202112_at` | `VWF` | Down | `-2.26` | `1.46e-37` | `3.97e-34` | `6.09e-16` | Endothelial von Willebrand factor |

## Cautious Interpretation, Limitations, and Confounders

1. **Cell-type composition drives much of the apparent "down-regulation":** Several of the strongest down-regulated genes (`AGER`, `CDH5`, `PECAM1`, `VWF`, `FABP4`) are canonical markers of normal alveolar type I epithelium and dense alveolar capillary endothelium. Healthy lung parenchyma is predominantly air-filled alveoli lined by thin capillary beds, whereas solid adenocarcinoma displaces that architecture with densely packed tumor epithelium and fibrotic stroma. Lower bulk expression of endothelial and alveolar markers therefore reflects **tissue cellularity shifts** rather than active transcriptional repression inside tumor cells; similarly, high `SPP1` can originate from infiltrating tumor-associated macrophages as well as tumor cells.
2. **"Normal" controls are adjacent non-tumor tissues from cancer patients:** Every `Normal Lung Tissue` sample in `GSE10072` also carries a cancer stage label (`IA`–`IV`). These are histologically uninvolved resection margins, not healthy donor lungs, so field cancerization, local inflammation, and prior treatment/smoking exposure are present in the control arm.
3. **Partial pairing and independence assumptions:** Because `33` subjects contribute both a tumor and a normal sample while `41` contribute only one, the full-cohort Welch test treats paired observations as independent (underestimating within-subject correlation). Running the separate paired t-test on the `33` matched pairs addresses that bias for the paired subset, though a mixed-effects model would use all `107` arrays simultaneously without splitting the sample.
4. **Covariate imbalance & platform constraints:** Current smokers (`41.4%` vs. `32.7%`) and female patients (`39.7%` vs. `30.6%`) are slightly more common in the tumor group than the normal group; smoking stratification checks that the main signature is not smoking-driven, but does not jointly adjust for age, sex, and tumor stage in a single regression. Finally, Affymetrix `GPL96` arrays measure fixed probe intensities (subject to cross-hybridization and multiple probes per gene, e.g., two `PECAM1` and three `CYP1B1` probes) and cannot distinguish causal tumor drivers from downstream tissue remodeling.

## How to Run

Requires Python 3.10+ (standard library only; no third-party dependencies).

Run the full analysis from the repository root:

```bash
python analyze_gse10072.py
```

Run the statistical unit tests:

```bash
python -m unittest discover -s tests -v
```
