# aida-celltypist-bias

Does the ethnic composition of a single-cell reference atlas affect CellTypist annotation accuracy, and does this effect generalise across Asian ethnic groups?

## Background

Yang et al. (2026) reported that major single-cell atlases are demographically skewed: European ancestry is overrepresented in HCA, HTAN, and PsychAD relative to reference populations ([*Cell Genomics*](https://doi.org/10.1016/j.xgen.2026.101300); see also [my reproduction and reanalysis](https://github.com/andytsmd14-code/single-cell-omics-reproduction)). Their paper did not ask whether this imbalance changes cell type annotation accuracy. This project does.

I use the **AIDA dataset** (Kock et al., *Cell* 2025), an Asian immune cell atlas of over 1.26M PBMCs whose `self_reported_ethnicity` field covers seven groups. Reference-based tools such as CellTypist train a classifier on a labeled reference and apply it to a query, so a reference that does not match the query population could lower accuracy. The question here is narrower: when reference and query are both Asian, does the specific ethnic subgroup in the reference still matter?

For each ethnic cohort, I vary the proportion of same-ethnicity donors in an all-Asian reference panel and measure CellTypist annotation accuracy at each step.

---

## Experiment

**Per-cohort design (identical across cohorts):**

- **Query**: 20 same-ethnicity donors, fixed (`seed=42`)
- **Reference**: 60 donors per run. A set share of them (the same-ethnicity proportion) comes from the remaining same-ethnicity donors; the rest are drawn at random from all other ethnic groups combined. At 30%, for example, an SG Chinese reference has 18 SG Chinese donors and 42 others.
- **Proportions**: 0% to 100% in 10% steps, or up to the highest proportion the cohort's donor count allows
- **Repeats**: independent runs per proportion (see table)
- **Tool**: CellTypist trained on the `cell_type` labels (Cell Ontology, 32 labels) using 2,000 highly variable genes
- **Metric**: macro-F1 (unweighted mean of per-label F1 over all 32 labels) and per-cell-type F1/precision/recall. Training and evaluation both use all 32 labels.
- **Effect size**: OLS slope of F1 per +10% same-ethnicity donors, fitted on every run (all proportions × repeats). This uses all proportion points instead of only the two endpoints, and allows comparison between cohorts that stop at different maximum proportions.

**Cohorts:**

| Cohort | Same-ethnicity reference candidates | Proportions run | Runs per proportion | Macro-F1 at 0% | Macro-F1 at max |
|---|---|---|---|---|---|
| SG Chinese | 65 | 0–100% | 33–36 | 0.811 | 0.822 |
| Japanese | 129 | 0–100% | 25–26 | 0.799 | 0.819 |
| Korean | 145 | 0–100% | 24 | 0.808 | 0.819 |
| Thai | 39 | 0–60% *(donor-limited)* | 16 | 0.782 | 0.806 |
| Singaporean Malay | 41 | 0–60% *(donor-limited)* | 8 | 0.801 | 0.822 |
| Singaporean Indian | 50 | 0–80% *(donor-limited)* | 16 | 0.797 | 0.809 |
| Indian | 10 | 0–10% *(donor-limited; excluded)* | 8 | 0.092 | 0.171 |

Candidates are the cohort's donors left after the 20 query donors are removed. A proportion is feasible only if 60 × proportion ≤ candidates; Thai, for example, has 39 candidates, enough for 60% (36 donors) but not 70% (42).

---

## Results

### 1. Macro-F1 rises with same-ethnicity proportion; in Korean the gain comes only from coarse labels

Each cell is the slope of macro-F1 in percentage points (pp) per +10% same-ethnicity donors, with its 95% CI in brackets. For example, Japanese +0.18 means macro-F1 rises by about 0.18 pp for each +10%, or about 1.8 pp from 0% to 100% (0.799 → 0.819). A CI that excludes zero means the trend is unlikely to be run-to-run noise.

- **Full range** uses every proportion the cohort reached; **0–60%** uses only the range all six cohorts cover, so it is the fair basis for comparing cohorts. Thai and Singaporean Malay stop at 60%, so their two ranges are identical.
- **32 labels** is the headline macro-F1. **26 fine labels** averages F1 over the fine-grained labels only, dropping the six coarse labels `B cell`, `T cell`, `natural killer cell`, `myeloid cell`, `plasma cell`, and `platelet`. This split is applied at analysis time to the saved reports; the model was not retrained, and it still predicts coarse labels.

| Cohort | Full range, 32 labels | Full range, 26 fine labels | 0–60%, 32 labels | 0–60%, 26 fine labels |
|---|---|---|---|---|
| SG Chinese | +0.06 [0.03, 0.09] | +0.10 [0.06, 0.13] | +0.12 [0.06, 0.17] | +0.13 [0.06, 0.19] |
| Japanese | +0.18 [0.15, 0.20] | +0.18 [0.15, 0.20] | +0.21 [0.15, 0.26] | +0.16 [0.10, 0.22] |
| Korean | +0.08 [0.04, 0.12] | **−0.04 [−0.09, 0.01]** | +0.06 [−0.02, 0.13] | **−0.12 [−0.21, −0.02]** |
| Thai | +0.32 [0.24, 0.40] | +0.33 [0.24, 0.42] | same as full range | same as full range |
| Singaporean Malay | +0.40 [0.23, 0.57] | +0.40 [0.20, 0.59] | same as full range | same as full range |
| Singaporean Indian | +0.22 [0.15, 0.30] | +0.25 [0.17, 0.33] | +0.29 [0.17, 0.41] | +0.29 [0.16, 0.42] |

Over the full range with all 32 labels, every cohort has a positive macro-F1 slope with a CI that excludes zero. The effect is small: roughly +0.4 to +2.4 pp from 0% to 60%.

The fine-label columns exist because the coarse labels are unreliable as a measure of the same-ethnicity effect. The Indian donors in every reference pool are labeled only at the coarse level (Result 3), so coarse-label F1 also shifts as those donors leave the reference. In the other cohorts, four of the coarse labels (`B cell`, `T cell`, `natural killer cell`, `myeloid cell`) consist of 74–98% cells that AIDA flagged in QC, mostly `flagged_platelet_sum`. `plasma cell` and `platelet` are ordinary labels with no finer subtype in AIDA; counting them as fine labels instead leaves every conclusion below unchanged (Korean fine-label slope −0.03 pp [−0.08, 0.01]). Dropping the coarse labels removes their own F1 from the average. It does not remove their full influence: a `naive B cell` predicted as `B cell` still counts as a `naive B cell` error.

Restricted to the 26 fine labels, the trend holds in five cohorts. **Korean is the exception:** its gain comes entirely from the coarse labels. Its fine-label slope is indistinguishable from zero over the full range (CI includes zero) and significantly negative over 0–60%.

The SG Chinese and Japanese slopes are steeper over 0–60% than over the full range, so the curves rise early and then flatten. The SG Chinese curve is not monotonic (0.811, 0.813, 0.818, 0.818, 0.821, 0.816, 0.819, 0.814, 0.815, 0.821, 0.822).

### 2. Which cell types change consistently

Per-cell-type F1 slope (F1 per +10%), averaged with equal weight over the six usable cohorts. "Sig." means the cohort's 95% CI excludes zero. Support is the smallest number of query cells of that type in any cohort.

| Cell type | Mean slope | Positive in | Sig. positive | Sig. negative | Min. support |
|---|---|---|---|---|---|
| natural killer cell *(coarse)* | +0.0087 | 6 / 6 | 6 | 0 | 203 |
| CD4-positive, alpha-beta T cell | +0.0041 | 5 / 6 | 5 | 0 | 791 |
| CD8-positive, alpha-beta T cell | +0.0024 | 6 / 6 | 5 | 0 | 1,365 |
| CD8-positive, alpha-beta memory T cell | +0.0017 | 6 / 6 | 6 | 0 | 727 |
| naive thymus-derived CD8-positive, alpha-beta T cell | +0.0009 | 6 / 6 | 6 | 0 | 1,614 |
| naive B cell | +0.0007 | 6 / 6 | 5 | 0 | 680 |
| double negative T regulatory cell | +0.0089 | 6 / 6 | 4 | 0 | **4** |
| innate lymphoid cell | +0.0056 | 5 / 6 | 4 | 1 | 16 |
| hematopoietic stem cell | +0.0103 | 3 / 6 | 1 | 2 | **1** |
| B cell *(coarse)* | +0.0016 | 4 / 6 | 1 | 2 | 75 |
| CD16-negative, CD56-bright NK cell | +0.0005 | 3 / 6 | 2 | 3 | 109 |
| platelet *(coarse)* | −0.0007 | 2 / 6 | 1 | 3 | 181 |

The consistent gains are in generic NK cells and several T cell subsets. Each gain is small, but its direction agrees across cohorts. Double negative T regulatory cells move in the same direction everywhere, but with as few as 4 query cells the estimate is not robust. Hematopoietic stem cells, B cells, and CD56-bright NK cells change in opposite directions in different cohorts. The full table for all 32 labels is `outputs/summary_v2/celltype_summary.csv`.

### 3. The Indian sub-cohort is annotated only at the coarse level

The Indian cohort's 20 query donors carry only six labels: `T cell` (18,054 cells), `natural killer cell` (6,335), `myeloid cell` (3,307), `B cell` (2,543), `platelet` (459), and `plasma cell` (42). The other 25 labels have zero query cells. They appear only in predictions, so their F1 is 0, and this pulls macro-F1 down to 0.09–0.17. The low score reflects label granularity, not poor annotation: F1 for the six labels present rises from 0.28–0.88 at 0% to 0.58–0.96 at 10%.

This matters beyond the Indian cohort itself. The 30 Indian donors are part of the "other ethnicities" pool for every other cohort, so a 0% reference contains about three of them on average. Their cells add many coarse-labeled training examples, and raising the same-ethnicity proportion removes them. The per-cell-type results for coarse labels are partly affected by this.

**Example: SG Chinese generic B and NK cells.** As the SG Chinese proportion grows, generic `B cell` F1 falls (−0.51 pp per +10% [−0.62, −0.39]) and generic `natural killer cell` F1 rises (+0.46 pp [0.35, 0.57]). Both trends were first explained as ethnic differences in label composition, since SG Chinese donors carry fewer generic B and NK cells than the other-ethnicity pool. Most of that contrast comes from Indian donors, whose B and NK cells all carry the generic label:

| Generic share | SG Chinese | Other, with Indian | Other, without Indian | Range across other groups (without Indian) |
|---|---|---|---|---|
| `B cell` / all B cells | 4.8% | 11.6% | 6.8% | 4.5% (Japanese) – 10.6% (Korean) |
| `natural killer cell` / all NK cells | 6.7% | 13.6% | 8.1% | 3.7% (Japanese) – 11.1% (Korean) |

Without Indian donors, the B cell gap shrinks from 2.4× to 1.4× and rests largely on Korean donors; Japanese donors have fewer generic B cells than SG Chinese. For NK cells, 43.6% of the pool's generic NK cells were labeled `NK_unknown`, which looked like an NK population absent from SG Chinese donors. All 9,199 of them come from Indian donors (the only other 336 are from donors of unknown ethnicity, who are in no reference pool), so `NK_unknown` is the Indian cohort's coarse NK label, not an NK subtype. Without Indian donors, generic NK cells in every group are QC-flagged and differ only in flag type: SG Chinese 66% `flagged_NK_low_exp` and 34% `flagged_platelet_sum`, other groups 28% and 72%. This points to sample processing rather than biology. Whether the two F1 trends persist without Indian donors in the reference cannot be tested without retraining. Label counts are from `aida_A_checks.ipynb`.

---

## Limitations

- **Indian donors in every reference pool.** Their coarse-only labels affect the coarse-label results. Reference donor lists were not saved, so their effect cannot be removed after the fact without re-running.
- **Ethnicity is confounded with sampling site.** The three Singaporean cohorts were collected in Singapore, and each other cohort comes from its own country (to be confirmed against the `institute` field). Same-ethnicity references are also same-site, same-batch references, so this design cannot separate ethnicity from batch effects.
- **Training set size changes with proportion.** Donors contribute different numbers of cells on average, from 1,442 (Indian) to 2,226 (Korean). The reference size therefore shifts with the proportion, in different directions for different cohorts. An SG Chinese reference shrinks by about a fifth from 0% to 100% (1,538 cells per SG Chinese donor vs about 1,960 in the pool), so its F1 gain occurs despite less training data. Korean (+25%) and Thai (+14%) references grow, so part of their gain could come from more training cells.
- **One fixed query per cohort.** All runs share the same 20 query donors; the confidence intervals describe this query only.
- **QC-flagged cells as training and query labels.** About 7% of non-Indian cells carry a coarse label, and most of those (74–98% for B, T, NK, and myeloid cells) are cells AIDA flagged in QC. They remain in the headline macro-F1. The fine-label analysis drops them only when averaging; cells the model predicts as coarse labels still lower the fine labels' recall. Removing the effect fully would need retraining without Indian donors.
- **Rare cell types.** Several labels have fewer than 30 query cells.
- **CellTypist expression warning.** CellTypist warned on every run that the input does not look like log1p-normalised counts (training used `check_expression=False`). `AIDA.h5ad` `.X` is log1p-normalised to 10,000 counts per cell (maximum 8.08, non-integer, back-transformed row sums about 10,000), so the input is correct. The warning most likely arises because the check sees only the 2,000 highly variable genes, whose counts do not sum to 10,000.

## Future work

- Re-run with Indian donors removed from the reference pool.
- Use a same-site, different-ethnicity reference (for example SG Malay and SG Indian donors for an SG Chinese query) to separate ethnicity from site.
- Down-sample each reference to a fixed number of cells.
- Repeat with several query draws per cohort.

---

## Data

`AIDA.h5ad` is not included because of its size. Download it from [CellxGene](https://cellxgene.cziscience.com/) and place it in the project root.

> Kock et al. "Asian Immune Diversity Atlas reveals distinct immune cell distributions across ethnic groups." *Cell* (2025).

---

## Setup

```bash
pip install -r requirements.txt
jupyter notebook
```

In each cohort notebook, the long training cell is marked with a ⚠️ warning. Skip it: pre-computed results in `outputs/<cohort>/` let you run every analysis cell directly. The summary notebook runs no training.

---

## Notebooks

### Dose-response experiments (one per cohort)

| Notebook | Cohort | Status |
|---|---|---|
| `aida_sg_chinese_full_curve.ipynb` | SG Chinese | Complete (0–100%) |
| `aida_japanese_full_curve.ipynb` | Japanese | Complete (0–100%) |
| `aida_korean_full_curve.ipynb` | Korean | Complete (0–100%) |
| `aida_thai_full_curve.ipynb` | Thai | Complete (0–60%, donor-limited) |
| `aida_singaporean_malay_full_curve.ipynb` | Singaporean Malay | Complete (0–60%, donor-limited) |
| `aida_singaporean_indian_full_curve_1.ipynb` | Singaporean Indian | Complete (0–80%, donor-limited) |
| `aida_indian_full_curve.ipynb` | Indian | Complete (0–10%, donor-limited); excluded from comparisons |

### Cross-cohort summary

| Notebook | Description |
|---|---|
| `aida_summary_analysis_v2.ipynb` | Runs per proportion, dose-response curves, macro-F1 slopes (all / fine / coarse labels), per-cell-type slopes and consistency, Indian label support. Outputs to `outputs/summary_v2/`. |

### Data checks

| Notebook | Description |
|---|---|
| `aida_A_checks.ipynb` | Metadata checks on `AIDA.h5ad`, no training: expression normalisation, Indian label granularity, `NK_unknown` / `B_unknown` origin, donors and cells per group, generic B and NK shares with and without Indian donors, QC flags among coarse labels |
