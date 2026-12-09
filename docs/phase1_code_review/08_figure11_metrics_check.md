# 8. Check of thesis Figure 11 (FDR and FPR)

**Conclusion.** Thesis Figure 11 plots FDR and FPR computed with the wrong formulas in `a_validate_tool.py` (issue B26). Sensitivity and FNR are correct. Recomputed with the standard formulas, FDR changes a lot for small genome numbers, especially in *F. oxysporum* and *S. cerevisiae*; FPR barely changes. The thesis sentence "when the number of input genomes is relatively small (10-20), the FDR is relatively high (> 0.1)" (p19) still holds with the corrected values.

## 8.1 Evidence

1. **Formulas in the code** [code] `a_validate_tool.py:396-419` (original repository, commit `f7ffb5a`):
   ```python
   true_negative = gene_num - num_BS_genes          # :407
   sensitivity   = true_positive / num_BS_genes
   fnr           = false_negative / num_BS_genes
   fdr           = false_positive / num_BS_genes    # :416
   fpr           = false_positive / (false_positive + true_negative)   # :419
   ```
   `num_BS_genes` is the size of the true set, i.e. `TP + FN`.
2. **Definitions in the thesis** [thesis p13]: "true negatives (TN): loci found in neither set". The standard definitions are
   `FDR = FP / (TP + FP)`, `TN = genes − TP − FP − FN`, `FPR = FP / (FP + TN)`.
   So the code's FDR divides by the true-set size instead of the number of reported genes, and its TN still contains the false positives.
3. **The plotting script uses these columns directly** [verified]. `Thesis_genetics/data/Genome/Analysis/test_pipeline_statistics.R` reads `{species}_test_summary.csv`, pivots the `Sensitivity, FNR, FDR, FPR` columns and plots them with no recomputation. The FDR panel uses `ylim = c(0, 1.8)`, which only makes sense because some plotted "FDR" values are above 1; a real FDR cannot exceed 1.
4. **The CSV values match the code formulas** [verified]. For every row of all four `{species}_test_summary.csv` files, `FDR == FP / (TP + FN)` and `FPR == FP / (FP + TN_csv)` to within 1e-9.

## 8.2 Corrected formulas applied to the CSVs

From the CSV columns:

- `FDR_corrected = FP / (TP + FP)` (no row has `TP + FP = 0`)
- `TN_corrected = TN_csv − FP`
- `FPR_corrected = FP / (FP + TN_corrected) = FP / TN_csv`

Mean over the 12 replicates for each genome number (the "Old" columns are what Figure 11 shows):

### *Aspergillus fumigatus* (true set: 61 genes)

| Genomes | Sensitivity | FDR old | FDR corrected | FPR old | FPR corrected |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.624 | 0.198 | **0.230** | 0.0013 | 0.0013 |
| 15 | 0.684 | 0.128 | **0.160** | 0.0008 | 0.0008 |
| 20 | 0.716 | 0.115 | **0.149** | 0.0007 | 0.0007 |
| 30 | 0.853 | 0.104 | **0.109** | 0.0007 | 0.0007 |
| 50 | 0.772 | 0.057 | 0.069 | 0.0004 | 0.0004 |
| 75 | 0.918 | 0.082 | 0.081 | 0.0005 | 0.0005 |
| 100 | 0.955 | 0.052 | 0.051 | 0.0003 | 0.0003 |
| 150 | 0.963 | 0.057 | 0.055 | 0.0004 | 0.0004 |
| 200 | 0.990 | 0.025 | 0.024 | 0.0002 | 0.0002 |
| 300 | 1.000 | 0.011 | 0.011 | 0.0001 | 0.0001 |

### *Aspergillus flavus* (true set: 541 genes)

| Genomes | Sensitivity | FDR old | FDR corrected | FPR old | FPR corrected |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.697 | 0.226 | 0.242 | 0.0092 | 0.0093 |
| 15 | 0.702 | 0.178 | 0.200 | 0.0073 | 0.0073 |
| 20 | 0.791 | 0.171 | 0.175 | 0.0070 | 0.0070 |
| 30 | 0.865 | 0.172 | 0.159 | 0.0070 | 0.0071 |
| 50 | 0.879 | 0.123 | 0.119 | 0.0050 | 0.0050 |
| 75 | 0.918 | 0.066 | 0.066 | 0.0027 | 0.0027 |
| 100 | 0.926 | 0.066 | 0.065 | 0.0027 | 0.0027 |
| 150 | 0.946 | 0.048 | 0.047 | 0.0020 | 0.0020 |
| 200 | 0.965 | 0.057 | 0.055 | 0.0023 | 0.0023 |
| 250 | 0.972 | 0.027 | 0.027 | 0.0011 | 0.0011 |
| 300 | 0.990 | 0.014 | 0.014 | 0.0006 | 0.0006 |

### *Fusarium oxysporum* (true set: 733 genes)

| Genomes | Sensitivity | FDR old | FDR corrected | FPR old | FPR corrected |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.725 | **1.078** | **0.546** | 0.0478 | 0.0511 |
| 15 | 0.622 | 0.621 | 0.461 | 0.0283 | 0.0294 |
| 20 | 0.693 | 0.452 | 0.378 | 0.0209 | 0.0214 |
| 30 | 0.768 | 0.451 | 0.351 | 0.0208 | 0.0214 |
| 50 | 0.818 | 0.355 | 0.282 | 0.0165 | 0.0168 |
| 75 | 0.819 | 0.242 | 0.218 | 0.0113 | 0.0115 |
| 100 | 0.856 | 0.184 | 0.166 | 0.0086 | 0.0087 |
| 150 | 0.877 | 0.179 | 0.158 | 0.0084 | 0.0085 |
| 200 | 0.868 | 0.121 | 0.112 | 0.0057 | 0.0057 |
| 250 | 0.880 | 0.098 | 0.093 | 0.0046 | 0.0047 |
| 300 | 0.906 | 0.078 | 0.073 | 0.0037 | 0.0037 |

The largest single old "FDR" value is 2.27 (10 genomes), above the plot's upper limit of 1.8.

### *Saccharomyces cerevisiae* (true set: 57 genes)

| Genomes | Sensitivity | FDR old | FDR corrected | FPR old | FPR corrected |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.589 | **0.775** | **0.537** | 0.0073 | 0.0074 |
| 15 | 0.654 | 0.646 | 0.487 | 0.0061 | 0.0062 |
| 20 | 0.692 | 0.513 | 0.391 | 0.0049 | 0.0049 |
| 30 | 0.768 | 0.481 | 0.368 | 0.0046 | 0.0046 |
| 50 | 0.763 | 0.360 | 0.310 | 0.0034 | 0.0034 |
| 75 | 0.771 | 0.253 | 0.228 | 0.0024 | 0.0024 |
| 100 | 0.861 | 0.253 | 0.206 | 0.0024 | 0.0024 |
| 150 | 0.876 | 0.222 | 0.175 | 0.0021 | 0.0021 |
| 200 | 0.896 | 0.241 | 0.199 | 0.0023 | 0.0023 |
| 250 | 0.939 | 0.175 | 0.142 | 0.0017 | 0.0017 |
| 300 | 0.943 | 0.167 | 0.137 | 0.0016 | 0.0016 |

## 8.3 What this means

- **Sensitivity and FNR**: unchanged; the thesis statements about sensitivity (about 75–80% at 30 genomes, 80–90% above 100) are not affected by this issue.
- **FDR**: when the pipeline reports fewer genes than the true set, the old formula underestimates FDR (A. fumigatus at 10–20 genomes: 0.20 → 0.23, 0.13 → 0.16, 0.11 → 0.15). When it reports more genes than the true set, the old formula overestimates it and can exceed 1 (F. oxysporum at 10 genomes: 1.08 → 0.55). The qualitative statement "FDR > 0.1 at 10–20 genomes" remains true in all four species.
- **FPR**: TN is so much larger than FP that removing FP from TN changes FPR very little (the largest change is F. oxysporum at 10 genomes, 0.048 → 0.051).
- **Sub-sampling sizes**: the A. fumigatus CSV has no 250-genome rows, matching the thesis list on p13; the other three species include 250 (see `07` 7.3).
- **Phase 3**: the validation tool will use the standard formulas, with a unit test that checks them on a small hand-made example.

## 8.4 How to reproduce

```python
import pandas as pd
df = pd.read_csv("aspergillus_fumigatus_test_summary.csv")
df["FDR_corrected"] = df.FP / (df.TP + df.FP)
df["FPR_corrected"] = df.FP / df.TN          # TN column = genes − true set
print(df.groupby("Assembly_number")[["Sensitivity", "FDR", "FDR_corrected", "FPR", "FPR_corrected"]].mean())
```

Input files: `Thesis_genetics/data/Genome/Test_pipeline/{species}_test_summary.csv` on Zhaoqi Leng's computer (not in either repository).
