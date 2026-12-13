# PRECISE on single-cell datasets: predicting treatment response across studies

This repository applies the PRECISE pipeline (Pinhasi & Yizhak, *npj Precision Oncology*, 2025)
to seven published single-cell RNA-seq datasets, compares how well it predicts treatment outcome in
each, and asks what the model is actually using when it works.

PRECISE trains an XGBoost classifier on individual cells, labelling each cell with its sample's
outcome. A held-out sample is scored as the fraction of its cells predicted as responders, and
performance is the AUC of these sample scores under leave-one-out cross-validation.

## Summary

- **Performance varies widely between datasets** ([ROC curves](#roc-curves)). PRECISE separates
  responders from non-responders well in melanoma (0.82 before treatment), breast cancer (0.82
  using T cells; 0.87 using fibroblasts, but 0.72 once likely contamination is removed) and paediatric AML (0.88 using leukaemic cells), but not in CAR-T infusion
  products (0.52-0.67) or FELINE ER+ breast cancer (0.59). In triple-negative breast cancer
  (Zhang), pre-treatment blood gives 0.76, but in tumour immune cells PRECISE (0.44) does clearly
  worse than the marker Zhang et al. identified, the share of T cells that are CXCL13+ (0.83).
- **Cohorts are small, so every AUC is uncertain** ([confidence intervals](#how-to-read-the-aucs-and-their-confidence-intervals)).
  With 14-48 samples per run, 95% intervals are typically 0.3-0.4 wide, and differences between
  runs of 0.1 are mostly within noise.
- **Good AUCs often have simpler explanations.** In melanoma, part of the paper-protocol AUC comes
  from the same patient appearing in training and test. In AML, outcome follows genetic risk
  group. In breast cancer, the all-cell score tracks cell-type composition. In CAR-T, the
  signal largely disappears once genes that identify the patient (sex chromosomes, polymorphic HLA)
  are removed ([HLA figure](#how-patient-specific-are-hla-genes)).
- **Breast cancer: fibroblasts give the highest AUC (0.87), but part of it is contamination**
  ([subtype ROC](#breast-cancer-roc-within-each-subtype), [UMAP](#breast-fibroblast-subclusters)).
  The top gene is the antibody gene IGKC, immune RNA that fibroblasts most likely pick up as ambient
  RNA or in doublets. With predicted doublets and immunoglobulin genes removed, the AUC falls to
  0.72 (0.52-0.90), below breast T cells (0.82). The signal sits mainly in triple-negative tumours
  (0.94, or 0.76 after cleaning) and is an interferon-response and immune state shared across
  fibroblast subclusters, not a fibroblast subtype.
- **Models rarely share genes but share themes** ([top genes](#top-genes-per-run),
  [pathways](#pathways-among-each-runs-important-genes)). No gene is in the top 20 of more than two
  datasets, but interferon-gamma response genes are used more than expected in five of seven datasets.
- **Single-cell resolution adds little over a sample-level model** ([pseudobulk comparison](#single-cell-precise-vs-pseudobulk)).
  A ridge regression on each sample's summed expression (standard pseudobulk) does as well as or
  better than PRECISE in 16 of 23 runs. PRECISE is ahead only in weak runs (FELINE, CAR-T Deng) and,
  not significantly, in breast fibroblasts.

## Datasets

The data are **not included** in this repository. See [`data/README.md`](data/README.md) for
download instructions and the expected file layout.

| Dataset | Cancer type | Treatment | Outcome used as the label | Samples used |
|---|---|---|---|---|
| GSE120575 (Sade-Feldman 2018) | Melanoma | Anti-PD-1 / anti-CTLA-4 | Responder vs non-responder (per biopsy) | 48 samples, 32 patients (19 pre-treatment) |
| Bassez et al. 2021 (BIOKEY) | Breast cancer | Anti-PD-1, with or without prior chemotherapy | **T-cell clonal expansion** (E vs NE), not clinical response | 40 pre-treatment samples, 1 per patient |
| GSE235923 | Paediatric AML | Chemotherapy | Continuous complete remission vs relapse | 19 diagnosis samples, 1 per patient |
| GSE151511 (Deng 2020) | Large B-cell lymphoma | CD19 CAR-T (axi-cel) | Complete response vs not at 3 months (PET) | 23 infusion products, 1 per patient |
| GSE197268 (Haradhvala 2022) | Large B-cell lymphoma | CD19 CAR-T (axi-cel, tisa-cel) | Responder (no relapse by 6 months) vs non-responder | 29 infusion products, 1 per patient; 20 pre-infusion blood samples |
| GSE158724 (FELINE, Griffiths 2021) | ER+ breast cancer | Letrozole, with or without ribociclib | Responder vs non-responder (tumour size change) | 25 day-0 biopsies (cancer cells only), 1 per patient |
| GSE169246 (Zhang 2021) | Triple-negative breast cancer | Paclitaxel, with or without atezolizumab (anti-PD-L1) | Partial response vs stable or progressive disease | Pre-treatment CD45+ immune cells: 20 blood and 14 tumour samples, 1 per patient each |

## Repository structure

```
├── README.md
├── environment.yml
├── external/
│   └── Precise_Modules/      # vendored PRECISE code, with the changes listed below
├── scripts/
│   ├── preprocess_GSE235923.R              # Seurat preprocessing that builds the AML input file
│   └── preprocess_GSE235063_reference.R    # annotated AML reference for label transfer
├── notebooks/
│   ├── 01_run_precise_GSE120575.ipynb      # melanoma
│   ├── 02_run_precise_Bassez_BC.ipynb      # breast cancer (Bassez), incl. fibroblast follow-up
│   ├── 03_run_precise_GSE235923.ipynb      # paediatric AML
│   ├── 04_eda_dataset_comparison.ipynb     # all cross-dataset figures in this README
│   ├── 05_run_precise_CAR-T_LBCL.ipynb     # CAR-T (Deng, Haradhvala)
│   ├── 06_run_precise_FELINE.ipynb         # FELINE
│   ├── 07_run_precise_Zhang_TNBC.ipynb     # TNBC (Zhang), blood and tumour
│   └── 08_pseudobulk_vs_precise.ipynb      # sample-level (pseudobulk) baselines for every run
├── data/                     # README.md (download instructions) and reference/ (gene sets); the data are not tracked
├── results/                  # per-run predictions, feature importances and summary tables
└── figures/                  # the figures discussed below; running the notebooks writes more
    ├── comp_vs_pred/         # composition of correctly vs incorrectly predicted samples
    └── roc/                  # one ROC panel per dataset
```

## Getting started

```bash
git clone https://github.com/jhouser220/Precise_scRNA_Predictions.git
cd Precise_scRNA_Predictions
conda env create -f environment.yml
conda activate precise-scrna
```

The HLA section of notebook 04 calls the R package scater through `rpy2`. It needs a separate R
installation with scater (`BiocManager::install("scater")`); set `R_HOME` if R is not on the PATH.
Without R that section is skipped.

Download the data into `data/raw/` as described in [`data/README.md`](data/README.md), or set the
`PRECISE_DATA_DIR` environment variable to another folder with the same layout. Then run notebooks
01-03 and 05-07 (in any order), then notebooks 04 and 08.

| Notebook | Runs and checks |
|---|---|
| `01_run_precise_GSE120575.ipynb` | Melanoma: all cells and T cells, each holding out one sample (paper protocol) or one patient; pre-treatment only. Therapy and timepoint checks. |
| `02_run_precise_Bassez_BC.ipynb` | Breast cancer, pre-treatment: all cells, T cells, malignant cells, fibroblasts. Subtype and cohort checks. Fibroblast follow-up: program scores, contamination checks, rerun without genotype genes, rerun without doublets (Scrublet) and immunoglobulin genes, subclustering against per-cell predictions. |
| `03_run_precise_GSE235923.ipynb` | Paediatric AML at diagnosis: all, malignant and normal cells. WHO-classification and QC checks; labels transferred from GSE235063. |
| `04_eda_dataset_comparison.ipynb` | All cross-dataset figures in this README: AUCs, ROC curves, cells per sample, composition of correct vs incorrect predictions, HLA patient-specificity, breast subtype ROC, top genes and pathways. |
| `05_run_precise_CAR-T_LBCL.ipynb` | CAR-T products (Deng, Haradhvala) and Haradhvala pre-infusion blood; reruns without genotype genes. |
| `06_run_precise_FELINE.ipynb` | FELINE day-0 cancer cells. Treatment-arm and sample-quality checks. |
| `07_run_precise_Zhang_TNBC.ipynb` | TNBC (Zhang) pre-treatment blood and tumour immune cells, up to 3,000 random cells per sample. Composition, CXCL13+ T-cell, treatment-arm and biopsy-site baselines. |
| `08_pseudobulk_vs_precise.ipynb` | For every run in notebook 04: per-sample pseudobulk with decoupler, then ridge regression and XGBoost under the same cross-validation as PRECISE. Paired bootstrap of the AUC differences. |

Cells that run the PRECISE cross-validation are tagged `heavy`. With leave-one-out on a laptop
CPU, notebook 01 takes about 8-9 hours, 02 about 9 hours, 03 about 20 minutes, 05 about 10 hours,
06 about 1.5 hours, 07 about 2 hours and 08 about 20 minutes. Setting `K_FOLDS = 10` in a notebook's first code cell cuts this
several-fold. In notebooks 02, 05, 06 and 07, setting the environment variable
`PRECISE_REUSE_RESULTS=1` reloads finished results instead of refitting.

## Changes from the original PRECISE code

The code in `external/Precise_Modules` started as a copy of the PRECISE repository. Changes:

- **XGBoost settings now follow the paper** (learning rate 0.2, max_depth 7, alpha 1,
  `scale_pos_weight` = negative/positive cells). The original `get_model` used XGBoost defaults.
  `gpu_hist`, removed in XGBoost 3, is replaced by the `device` parameter.
- **Patient-grouped cross-validation**: `cv_prediction(group_column="patient")` holds out all of
  a patient's samples together.
- **Per-cell predictions**: `cv_prediction(save_adata_with_predictions=True)` saves each cell's
  held-out prediction (used for the fibroblast subclusters).
- **AUC confidence intervals**: `auc_summary()` gives a bootstrap 95% CI and a Mann-Whitney
  p-value (see below for what they do and do not capture).
- **Interpretation helpers**: `auc_by_group()`, `covariate_auc()` and `composition_auc()` in
  `prediction_analysis.py`; gene filtering and scale checks in `utils_precise.py`.
- Samples with mixed labels and unused categorical levels are now caught instead of silently
  producing NaN samples. Reinforcement-learning step size default changed to the paper's 0.01
  (the RL step is not used here).

## Results

### The runs

Each dataset was run several ways: with all cells, with one cell type, and, where genes that
identify the patient could leak in, without them. All runs are leave-one-out; only melanoma has
several samples per patient, so only there do "one sample" and "one patient" hold-outs differ.
Summary table: `results/dataset_summary.csv`.

| Run | Held out | Samples (pos / neg) | AUC (95% CI) | p |
|---|---|---|---|---|
| Melanoma, all cells | sample (paper) | 17 / 31 | 0.85 (0.73-0.95) | 4e-5 |
| Melanoma, all cells | patient | 17 / 31 | 0.78 (0.64-0.90) | 8e-4 |
| Melanoma, pre-treatment | sample (= patient) | 9 / 10 | 0.82 (0.58-1.00) | 0.010 |
| Melanoma, T cells | sample (paper) | 17 / 31 | 0.87 (0.76-0.96) | 1e-5 |
| Melanoma, T cells | patient | 17 / 31 | 0.77 (0.63-0.90) | 1e-3 |
| Breast, all cells | patient | 12 / 28 | 0.77 (0.59-0.93) | 0.003 |
| Breast, T cells | patient | 12 / 28 | 0.82 (0.64-0.97) | 8e-4 |
| Breast, malignant cells | patient | 12 / 26 | 0.68 (0.45-0.88) | 0.038 |
| Breast, fibroblasts | patient | 12 / 27 | 0.87 (0.69-0.99) | 1e-4 |
| Breast, fibroblasts (no genotype genes) | patient | 12 / 27 | 0.87 (0.70-0.99) | 1e-4 |
| Breast, fibroblasts (no doublets, no immunoglobulin genes) | patient | 12 / 27 | 0.72 (0.52-0.90) | 0.015 |
| AML, all cells | patient | 13 / 6 | 0.87 (0.69-1.00) | 0.005 |
| AML, malignant cells | patient | 13 / 6 | 0.88 (0.69-1.00) | 0.005 |
| AML, normal cells | patient | 13 / 6 | 0.71 (0.46-0.91) | 0.087 |
| CAR-T products, Deng | patient | 9 / 14 | 0.67 (0.44-0.90) | 0.088 |
| CAR-T products, Haradhvala | patient | 15 / 14 | 0.65 (0.43-0.85) | 0.085 |
| CAR-T, Haradhvala pre-infusion blood (no sex genes) | patient | 10 / 10 | 0.46 (0.20-0.73) | 0.63 |
| CAR-T products, Deng (no genotype genes) | patient | 9 / 14 | 0.52 (0.28-0.76) | 0.46 |
| CAR-T products, Haradhvala (no genotype genes) | patient | 15 / 14 | 0.58 (0.35-0.78) | 0.25 |
| CAR-T, Haradhvala pre-infusion blood (no genotype genes) | patient | 10 / 10 | 0.46 (0.20-0.73) | 0.62 |
| FELINE, day-0 cancer cells | patient | 14 / 11 | 0.59 (0.34-0.80) | 0.23 |
| TNBC (Zhang), pre-treatment blood | patient | 9 / 11 | 0.76 (0.52-0.96) | 0.029 |
| TNBC (Zhang), pre-treatment tumour immune cells | patient | 6 / 8 | 0.44 (0.12-0.77) | 0.67 |

Positive class: responder (melanoma, FELINE), clonal expansion (breast), continuous complete
remission (AML), complete response at 3 months (Deng), no relapse by 6 months (Haradhvala),
partial response (Zhang).
"No genotype genes" runs drop sex-chromosome genes, polymorphic HLA genes and GSTM1/GSTT1, which
identify a patient rather than a cell state. Breast cell-type labels are the atlas annotations;
melanoma T-cell and AML malignant labels are transferred (93% and 97% held-out accuracy).

### How to read the AUCs and their confidence intervals

The AUC is the probability that a randomly chosen responder gets a higher score than a randomly
chosen non-responder: 0.5 is chance, 1.0 perfect separation. The PRECISE paper reports AUCs
without intervals; here every AUC has a **95% confidence interval** because with these cohort
sizes the point estimate alone is misleading.

**How the interval is computed.** A stratified bootstrap (`auc_summary`): the samples are redrawn
with replacement 2,000 times, keeping the number of responders and non-responders fixed, the AUC is
recomputed on each redraw from the same held-out scores, and the interval is the middle 95% of
those AUCs. It answers: *if a different set of patients like these had been tested, how much could
the AUC have moved?*

**Why the intervals are so wide.** The AUC is built from responder-versus-non-responder pairs, so
its precision depends on the number in the *smaller* group:

- A run with 12 positives and 28 negatives has 336 pairs, but every positive sits in 28 of them, so
  one responder scoring low moves the AUC by up to 28/336 = 0.08.
- Breast ER+ has 3 expanders and 16 non-expanders. One expander flipping moves the AUC by a third,
  and a bootstrap redraw often picks the same expander two or three times, so the interval runs from
  0.00 to 1.00: the data say nothing either way.
- With one sample in a class (breast HER2+, 1 expander), every redraw contains that same sample and
  no interval can be computed; the AUC of 1.00 there is meaningless.
- Near AUC 1 the interval is cut off at 1.00, so an upper bound of 1.00 is a ceiling, not a
  measurement.

*Worked example: breast ER+ in the fibroblast run, AUC 0.62 (0.00-1.00).* Every redraw keeps exactly
3 expanders and 16 non-expanders; what changes is *which* expanders fill the 3 places, because they
are drawn with replacement from the 3 real ones. One real expander (A) scores at or below every ER+
non-expander; the other two (B and C) score high.

| Expanders in the redraw | AUC of that redraw |
|---|---|
| A, B, C (the real data) | 0.62 |
| B, C, C | close to 1.00 |
| A, A, B | low |
| A, A, A | 0.00: every "expander" scores below every non-expander |

An AUC of 0 does not mean there were no expanders; it means every expander ranked below every
non-expander. The bootstrap treats the 3 real expanders as a sample of what ER+ expanders can look
like: a different study could have drawn mostly A-like patients or mostly B-like ones, and with only
3 there is no way to tell which is typical. Hence the interval spans everything, and the ER+ AUC
cannot be trusted in either direction. The problem is the small number of expanders, not the
imbalance: 30 expanders against 160 non-expanders (the same ratio) would give an interval of roughly
±0.1.

**What the interval does not include.** It keeps each sample's held-out score fixed. A new cohort
would also change the training sets and so every model and score; that variability is not in the
interval. The leave-one-out models also share almost all their training patients, so their errors
are correlated. Both make the intervals **optimistic**: real uncertainty is larger. (Resampling the
whole pipeline would capture it but costs a full leave-one-out run per resample.) The Mann-Whitney
p-values share these limitations.

**Practical reading.** An interval that spans 0.5 comfortably (CAR-T, FELINE, breast ER+) means no
evidence of prediction. A lower bound well above 0.5 (melanoma, breast fibroblasts, AML) is
encouraging but not proof. Two runs whose intervals overlap heavily (e.g. breast all cells 0.77 vs
fibroblasts 0.87) should not be ranked.

### ROC curves

![ROC curves by dataset](figures/ROC_by_dataset.png)

`figures/ROC_by_dataset.png`: every run, one panel per dataset (single panels in `figures/roc/`).
Each curve shows, for every possible score threshold, the share of responders called responders
(true positive rate) against the share of non-responders wrongly called responders (false
positive rate). Curves are steps because each sample moves the curve by one responder or one
non-responder.

- **Melanoma.** The paper-protocol run (0.85) reproduces the paper's 0.84. Holding out whole
  patients lowers it to 0.78 (T cells 0.87 → 0.77): when a patient's other biopsy is in training,
  the model can recognise the patient. The pre-treatment run (one sample per patient, no leakage)
  gives 0.82.
- **Breast.** Fibroblasts (0.87) and T cells (0.82) do better than all cells (0.77) and malignant
  cells (0.68). The all-cell score tracks composition: the T-cell, B-cell and fibroblast fractions
  alone give 0.73-0.78. Removing genotype genes leaves the fibroblast curve unchanged; removing
  doublets and immunoglobulin genes lowers it to 0.72 (see [fibroblast subclusters](#breast-fibroblast-subclusters)).
- **AML.** Malignant cells (0.88) carry the signal, normal cells less (0.71), but the result mostly
  reflects genetic subtype. All 9 samples with favourable-risk genetics (t(8;21), inv(16), NPM1,
  CEBPA, APL) stayed in remission and all 6 relapses are "AML with myelodysplasia-related changes"
  or "AML, NOS", so favourable risk alone gives AUC 0.85. In AML the genetic subtype shapes the
  expression of every leukaemic cell (top features include HOXA9, a marker of genetic subgroups), so
  the model can tell the groups apart almost cell by cell: many remission samples score 0.99-1.00,
  i.e. nearly every cell is called "remission". The fairer test is **within the non-favourable
  group** (10 samples: 4 remission, 6 relapse), where PRECISE gives 0.79 in all three runs, with an
  interval too wide to separate from chance. Removing subtype genes would not fix this: a subtype
  signature spans hundreds of genes, and in this cohort the genes that separate subtypes also
  separate outcomes. Separating the two would need a cohort where favourable-risk patients also
  relapse.
- **CAR-T.** Both product cohorts are modest (0.67, 0.65) and drop towards chance without genotype
  genes (0.52, 0.58). In Haradhvala, 14 of 22 men but 1 of 7 women responded, and the score
  largely followed sex. Pre-infusion blood does not predict (0.46).
- **FELINE.** Day-0 cancer cells do not predict response (0.59).
- **TNBC (Zhang).** Only immune (CD45+) cells were profiled. Pre-treatment **blood** gives 0.76
  (0.52-0.96), and no cell-type fraction explains the score (all |Spearman rho| ≤ 0.3). Its
  most-used gene is HBB (haemoglobin), most likely red-cell RNA carried over into the sample,
  and the next ones (TXNIP, TSC22D3, DDIT4, BTG1, CXCR4) mark resting or stress-responsive cells.
  Both could reflect sample handling rather than biology, so this result needs checking before it
  is trusted. The **tumour** run gives 0.44, worse than
  simple baselines, so here **PRECISE performs worse than Zhang et al.'s approach**. Their key
  finding, that pre-treatment CXCL13+ T cells mark response, turned into a one-number score (the
  share of T cells in CXCL13+ clusters), gives 0.83 (0.56-1.00); the B-cell fraction gives 0.71.
  That marker was discovered in this same cohort, so its 0.83 is optimistic, whereas PRECISE is
  scored on held-out patients; even so, the gap is large. Split by arm, the tumour score gives 0.80 with
  atezolizumab (3 vs 5) but 0.00 with paclitaxel alone (3 vs 3); blood gives 0.68 and 0.95.
  These groups are far too small to interpret. Two caveats apply to both runs. First, the
  label is not immunotherapy-specific: patients in the paclitaxel-only arm are included, and more of
  them responded. Second, the tumour samples are tiny (6 vs 8, one with only 8 cells) and 3 of the
  4 lymph-node biopsies are responders.

![Best run per dataset](figures/ROC_best_per_dataset.png)

`figures/ROC_best_per_dataset.png`: the best run of each dataset on one axis. "Best" is the
highest AUC among runs without same-patient leakage, so melanoma is represented by its
pre-treatment run, and Zhang by its blood run. The figure separates the datasets where PRECISE
works (melanoma, breast fibroblasts, AML; curves bowed to the top left) from those where it does not
(CAR-T, FELINE; curves near the diagonal). Zhang blood lies in between.

### Cells per sample

![Cells per sample](figures/cells_per_sample_boxplot.png)

`figures/cells_per_sample_boxplot.png`: cells per sample in each dataset's full run, plus the
breast fibroblast run (log scale). Melanoma (Smart-seq2) has about 300 cells per sample; breast
samples range from about 50 to 2,400 (a random third of the atlas), and fibroblasts from under 40
to about 2,000; AML has about 900-4,700. CAR-T and FELINE samples were capped at 1,500 random
cells, and Zhang samples at 3,000, so large samples do not dominate training. A sample's score is the fraction of its cells predicted
responder, so samples with few cells have noisier scores; the datasets where PRECISE works include
both small (melanoma) and large (AML) samples, so cell numbers alone do not explain performance.

### Cell-type composition of correctly and incorrectly predicted samples

![Composition, breast all cells](figures/comp_vs_pred/Bassez_pre_loo.png)

`figures/comp_vs_pred/` (one figure per all-cell run, including the CAR-T runs without genotype
genes; values in `results/comp_vs_pred.csv`). Each sample is called responder or non-responder by
cutting its score at one threshold, and marked correct (green) or incorrect (red). The threshold
is the one that maximises Youden's J (true positive rate minus false positive rate) on that run's
ROC curve; it is chosen on the same samples, so the split is descriptive. Boxes show the
cell-type make-up of the whole sample in each group.

If errors came from unusual samples (for example tumours dominated by one cell type), incorrect
samples would differ in composition. They mostly do not: no cell type differs at p < 0.01 in any
run. The largest difference is in breast (above), where incorrectly predicted samples have fewer
endothelial cells and fibroblasts (p = 0.013 and 0.075, uncorrected), consistent with the
all-cell score partly following composition.

### Breast cancer: ROC within each subtype

![ROC by subtype, all cells](figures/Breast_roc_by_subtype.png)
![ROC by subtype, fibroblasts](figures/Breast_fibroblast_roc_by_subtype.png)

`figures/Breast_roc_by_subtype.png` (all cells) and `figures/Breast_fibroblast_roc_by_subtype.png`
(fibroblasts): the scores of one model trained on all subtypes, split by subtype. TNBC tumours expand
more often (8 of 18) than ER+ (3 of 19), so subtype alone gives AUC 0.67; these curves check that
the score works *within* a subtype rather than just recognising it.

| Subtype (expanders / non-expanders) | All cells | Fibroblasts |
|---|---|---|
| All (12 / 28; fibroblasts 12 / 27) | 0.77 (0.59-0.93) | 0.87 (0.69-0.99) |
| TNBC (8 / 10; fibroblasts 8 / 9) | 0.70 (0.41-0.93) | **0.94 (0.82-1.00)** |
| HER2+ (1 / 2) | 1.00 (no CI) | 1.00 (no CI) |
| ER+ (3 / 16) | 0.65 (0.06-1.00) | 0.62 (0.00-1.00) |

The fibroblast result is carried by TNBC: 5 of 8 TNBC expanders score above every TNBC
non-expander. ER+ (3 expanders) and HER2+ (3 samples) are too small to judge (see the confidence
interval section). Per-run subtype counts and AUCs for all breast runs: `results/bassez_auc_by_subtype.csv`.

### Breast fibroblast subclusters

![Fibroblast subclusters](figures/Breast_fibroblast_subclusters_umap.png)

`figures/Breast_fibroblast_subclusters_umap.png` (notebook 02; `results/Bassez_fibroblast_followup/`).
Left: the 11,774 fibroblasts clustered into nine subclusters (matrix CAFs, myofibroblasts,
pericytes, a hypoxic group, two inflammatory CAF groups, a low-quality group and a few probable
doublets). Middle: each cell's held-out probability of "expander" from a repeat of the fibroblast
run that saved per-cell predictions (AUC 0.870 vs 0.872 originally). Right: each cell's patient
outcome.

Each patient is one 10x sample, so batch and patient are the same. Without correction some clusters
were mostly one patient (up to 58%), so the clustering embedding was corrected by patient with
Harmony (afterwards no cluster above 15 cells is more than 31% one patient). The correction affects
only the clustering, not the expression PRECISE used.

No subpopulation drives the result. No subcluster's abundance predicts expansion well (AUC
0.38-0.60), and within *every* subcluster, cells from expanders are called "expander" more often
than cells from non-expanders; scoring samples on any one subcluster gives AUC 0.67-0.82, below the
0.87 from all fibroblasts. Pericytes contribute most (a third of the expander-predicted cells in
expanders, from 17% of all cells). A cell's predicted probability rises with its interferon-response
score, equally within and across subclusters (Spearman 0.24), and with the immune transcripts it
carries (0.23). Earlier in notebook 02, six canonical IFN-gamma/STAT1 target genes alone predicted
expansion (0.87) and the top feature was the antibody gene IGKC, most likely immune RNA picked up by
fibroblasts. So the fibroblast signal looks like an interferon and immune-exposure state shared
across fibroblast types: fibroblasts in tumours that go on to expand already show signs of an
active T-cell response before treatment. Removing genotype genes does not change it (0.87).

**Contamination check.** Because IGKC could reach fibroblasts in doublets, and doublet rates can
differ between samples like a batch effect, the run was repeated after removing both doublets and
immunoglobulin genes (`results/Bassez_pre_fibroblast_nodoublet_noIG_loo/`). Doublets were scored with
Scrublet in each patient's pre-treatment cells (raw counts; all cell types, so fibroblast-immune
pairs can be detected), and the top-scoring cells at the expected 10x doublet rate (0.8% per 1,000
cells, within 1-10%) were removed, plus any Scrublet called: 2.9% of cells, 321 of the fibroblasts
(`results/Bassez_fibroblast_followup/scrublet_pre_cells.csv`). The 17 immunoglobulin genes
(IGH/IGK/IGL constant and variable genes, JCHAIN) were then dropped. Removed fibroblasts carry immune
markers more often than kept ones (25% vs 6%), but immunoglobulin RNA equally often (33% vs 31%), so
the immunoglobulin signal is mainly ambient RNA rather than doublets.

The cleaned run gives AUC 0.72 (0.52-0.90), p = 0.015, down from 0.87; sample scores still correlate
with the original run (Spearman 0.80). Within TNBC it gives 0.76 and within ER+ 0.48. Its top genes
include CXCL9, STAT1, BST2 and CD74, so the interferon signal remains, but part of the original
advantage came from immune RNA. As possible batch markers, cells per sample (AUC 0.71) and mean
doublet score (0.67) are weakly associated with expansion, but a sample's doublet share among
fibroblasts is not (0.41).

### How patient-specific are HLA genes?

![HLA patient variance](figures/hla_patient_variance.png)

`figures/hla_patient_variance.png` (`results/hla_patient_variance.csv`): for each HLA gene, the share
of its expression variance explained by patient within each cell type (scater
`getVarianceExplained`, via rpy2). HLA genes are highly polymorphic, so a gene's measured expression
can reflect the patient's genotype (whether reads map to the reference allele) rather than cell
state, and a model can then recognise the patient. B2M, CD74 and ACTB (below the line) are
controls for how patient-specific an ordinary gene is in each dataset; grey cells are genes absent
from the data (the breast atlas lacks HLA class I and most class II genes).

Genes far above the controls are the risk: HLA-B (0.75) and HLA-C (0.62) in Deng (controls
0.11-0.19), HLA-H (0.45) and HLA-DQA2 (0.34) in Haradhvala products (controls 0.10-0.14). In breast,
HLA-DQA2 (0.26), HLA-DRB5 (0.21) and GSTM1 (0.29, a common whole-gene deletion) are no more
patient-specific than the controls (0.20-0.32). The CAR-T and breast fibroblast runs were repeated
without such genes: the CAR-T AUCs fell, the fibroblast AUC did not, matching this picture. In Zhang
blood, HLA-C (0.35) and HLA-B (0.28) sit above the controls (0.10-0.15), but neither is among that
run's top genes; Zhang tumour is close to its controls. In AML every gene, including the controls, is strongly
patient-specific (ACTB 0.38), pointing to large patient or batch differences. Melanoma (Smart-seq2)
is uniformly low, but its paper-protocol run can still recognise patients across their samples.

### Top genes per run

![Top genes per run](figures/top_genes_by_run.png)

`figures/top_genes_by_run.png` (`results/top_genes_by_run.csv`): the ten most important genes of
15 runs (mean XGBoost importance across leave-one-out folds, each fold scaled to sum to 100%). Blue
genes are in the top 20 of at least two datasets. Overlap is small: only MT2A (a metallothionein;
both CAR-T cohorts and Zhang blood) is in the top 20 of three datasets. The shared genes fall into
a few themes: interferon response (IFI6, STAT1), cytotoxic and lymphocyte genes (PRF1, PTPRCAP),
CXCL13 (breast and Zhang tumour), HLA-DPA1 and housekeeping genes (EEF1G).

The panels show what each model leans on: IFN and T-cell genes in melanoma; immunoglobulin genes
(IGKC, IGKV4-1) in breast, reflecting B and plasma cells; IFN and stromal genes in breast
fibroblasts; GAS5 and HOXA9 in AML (genetic subtype); metabolic and T-cell state genes in the CAR-T
runs once genotype genes are removed; haemoglobin and resting-cell genes in Zhang blood. Importance shows what separated the training patients, which
is not necessarily what predicts response in new patients (e.g. the CAR-T blood run, AUC 0.46,
still has confident top genes).

### Pathways among each run's important genes

![Pathways](figures/top_gene_pathways.png)

`figures/top_gene_pathways.png` (`results/top_gene_pathways.csv`). Different runs can use different
genes from the same biological programme, so genes were grouped into the 50 **MSigDB Hallmark**
gene sets (2020 release; downloaded once with the `gseapy` package and stored in
`data/reference/MSigDB_Hallmark_2020.gmt`). Membership comes from MSigDB, not from this analysis.

For each run and pathway, the test asks whether the pathway's genes rank higher in importance than
random genes with the same average expression and variability (10 × 10 bins, 5,000 random draws).
The matching matters: tree models favour highly expressed, variable genes, and pathway genes tend to
be exactly those, so a standard unmatched test (GSEA prerank) called almost every pathway in every
run. Colour is the z-score (blue: more important than matched random genes; orange: less).

Each run tests about 50 pathways, so a few would pass p < 0.05 by chance. Markers therefore use the
**false discovery rate** (Benjamini-Hochberg, within each run), the standard correction for gene-set
analyses: calling all pathways with FDR < 0.05 significant means at most about 5% of those calls are
expected to be false. ○ marks FDR < 0.05, ● FDR < 0.01; (n) is the number of datasets in which the
pathway reaches FDR < 0.05.

Interferon-gamma response is the most recurrent theme (melanoma, breast fibroblasts, AML, CAR-T
Haradhvala and Zhang blood). IL-2/STAT5, IFN-alpha response and allograft rejection recur in four
datasets; TNF-alpha/NF-kB, inflammatory response (all immune and interferon programmes), estrogen
response and hypoxia in three. The weakest runs (FELINE, breast malignant cells, Zhang tumour) show nothing, but so does breast T cells
(AUC 0.82), so a predictive run need not map onto Hallmark programmes. As with top genes, a pathway can be enriched in a run that does not predict (the CAR-T
blood run), so enrichment shows what the model used, not that the pathway predicts response.

### Single-cell PRECISE vs pseudobulk

| Run | PRECISE | Pseudobulk ridge | Pseudobulk XGBoost | Difference (95% CI) |
|---|---|---|---|---|
| Melanoma, pre-treatment | 0.82 | 0.87 | 0.24 | −0.04 (−0.18 to 0.07) |
| Melanoma, T cells, by patient | 0.77 | 0.85 | 0.58 | −0.08 (−0.16 to −0.01) |
| Breast, all cells | 0.77 | 0.77 | 0.76 | 0.00 |
| Breast, T cells | 0.82 | 0.85 | 0.87 | −0.03 |
| Breast, fibroblasts | 0.87 | 0.77 | 0.48 | +0.10 (−0.01 to 0.24) |
| Breast, fibroblasts (no doublets, no IG) | 0.72 | 0.76 | 0.42 | −0.04 (−0.17 to 0.07) |
| AML, malignant cells | 0.88 | 0.92 | 0.85 | −0.04 |
| AML, normal cells | 0.71 | 0.83 | 0.74 | −0.13 (−0.37 to 0.08) |
| CAR-T products, Deng | 0.67 | 0.48 | 0.55 | +0.20 (−0.07 to 0.48) |
| FELINE, cancer cells | 0.59 | 0.41 | 0.62 | +0.18 (0.01 to 0.37) |
| TNBC Zhang, blood | 0.76 | 0.74 | 0.78 | +0.02 |
| TNBC Zhang, tumour | 0.44 | 0.54 | 0.67 | −0.10 |

AUCs from `notebooks/08_pseudobulk_vs_precise.ipynb`, which covers all 23 runs; the difference is
PRECISE minus pseudobulk ridge. PRECISE scores each
cell and averages the predictions per sample. The question here is whether that single-cell step
finds anything a model of each sample's average profile would miss. Each run is repeated with the
same samples, cells, genes, labels and hold-out scheme (leave one sample out, or one patient out for
the "by patient" runs), but with one expression profile per sample:

- **Pseudobulk** with the `decoupler` package (the scverse tool for this): raw counts summed per
  sample (`dc.pp.pseudobulk`, mode `sum`), samples with under 10 cells or 1,000 counts removed (none
  were). Melanoma (Smart-seq2, TPM) uses the mean TPM per sample instead; AML uses Seurat's SCT counts.
- **Gene filters inside each training fold**: edgeR's `filterByExpr` rule and a minimum proportion of
  samples expressing the gene (`dc.pp.filter_by_expr`, `dc.pp.filter_by_prop`), then log counts per
  million.
- **Two models**: L2-regularised (ridge) logistic regression on the 2,000 most variable genes, scaled,
  and XGBoost with the PRECISE paper's settings.
- **AUCs and the PRECISE minus pseudobulk difference** each get a 95% stratified bootstrap interval
  (2,000 resamples, paired by sample for the difference).

Results:

- **Pseudobulk ridge matches or beats PRECISE in 16 of 23 runs** (within 0.01 or higher). It is
  numerically higher in melanoma (pre-treatment 0.87 vs 0.82), breast T cells (0.85 vs 0.82) and AML
  (malignant 0.92 vs 0.88, normal 0.83 vs 0.71). The only clear difference favours pseudobulk:
  melanoma T cells held out by patient, 0.85 vs 0.77 (difference -0.08, 95% CI -0.16 to -0.01).
- **PRECISE is ahead in three places, all uncertain.** Breast fibroblasts: 0.87 vs 0.77 (difference
  +0.10, CI -0.01 to 0.24); with doublets and immunoglobulin genes removed from the fibroblasts,
  PRECISE drops to 0.72 and pseudobulk is level (0.76). FELINE: 0.59 vs 0.41, both near chance. CAR-T
  Deng: 0.67 vs 0.48, but PRECISE falls to 0.52 there once genotype genes are removed.
- **Pseudobulk XGBoost is erratic** (0.24 in melanoma pre-treatment, 0.42-0.48 in fibroblasts): with
  14-48 samples and thousands of genes, a tree model on one profile per sample overfits. Ridge is the
  fairer baseline.
- With 23 comparisons, about one interval excluding zero is expected by chance, so neither single
  "significant" difference is strong evidence on its own.

In these datasets, where PRECISE predicts response the signal is already present in each sample's
summed expression. Scoring individual cells does not add predictive power, though the per-cell
predictions remain useful for asking which cells carry the signal (as in the fibroblast follow-up).

## Notes and limitations

- **Small cohorts.** 14-48 samples per run; see the confidence interval section. All comparisons
  with dataset properties are descriptive.
- **Not like-for-like.** The datasets differ in cancer type, treatment, platform (Smart-seq2 vs
  10x), cell types profiled and outcome definition. AUCs describe how PRECISE behaves on each
  dataset, not which dataset is "better".
- **Breast outcome is clonal expansion,** a T-cell response measured on treatment, not clinical
  response.
- **AML is outside the paper's scope** (leukaemic bone marrow and chemotherapy, not immune cells and
  checkpoint therapy), and its outcome follows genetic risk group (see the ROC section; within the
  non-favourable group PRECISE gives 0.79, inconclusive with 10 samples). All relapse samples also have
  lower GEO IDs than all remission samples; QC metrics do not separate the groups, but processing
  batch cannot be ruled out.
- **Patient-identifying genes.** Sex-chromosome and polymorphic HLA genes can let the model
  recognise patients; removing them or checking within each sex guards against this.
- **Filtered samples.** Haradhvala Patient11 and FELINE P15, P16, P33 and P46 (too few cells) were
  dropped; seven FELINE samples on the iCell8 platform were not used. In Zhang, P028 (no recorded
  response) was dropped, and only pre-treatment samples were used.
- **Zhang treatment arms.** The Zhang label pools both arms (paclitaxel alone or with
  atezolizumab), so it measures response to treatment in general rather than to immunotherapy.
- **Approximate labels.** CAR-T cell types come from clustering and marker scores; melanoma T-cell
  and AML labels are transferred from annotated references.

## Citations

**Method**

- Pinhasi A, Yizhak K. Uncovering gene and cellular signatures of immune checkpoint response
  via machine learning and single-cell RNA-seq. *npj Precision Oncology* 9, 95 (2025).
  https://doi.org/10.1038/s41698-025-00883-z. Code: https://github.com/yizhak-lab-ccg/PRECISE-


**Gene sets and tools**

- Liberzon A, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection.
  *Cell Systems* 1(6), 417-425 (2015).
- Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with Harmony.
  *Nature Methods* 16, 1289-1296 (2019).
- Wolock SL, Lopez R, Klein AM. Scrublet: computational identification of cell doublets in
  single-cell transcriptomic data. *Cell Systems* 8(4), 281-291 (2019).
- Badia-i-Mompel P, et al. decoupleR: ensemble of computational methods to infer biological
  activities from omics data. *Bioinformatics Advances* 2(1), vbac016 (2022).
- McCarthy DJ, et al. Scater: pre-processing, quality control, normalization and visualization of
  single-cell RNA-seq data in R. *Bioinformatics* 33(8), 1179-1186 (2017).

**Datasets**

- Sade-Feldman M, et al. Defining T cell states associated with response to checkpoint
  immunotherapy in melanoma. *Cell* 175(4), 998-1013 (2018). GEO: GSE120575.
- Bassez A, et al. A single-cell map of intratumoral changes during anti-PD1 treatment of
  patients with breast cancer. *Nature Medicine* 27, 820-832 (2021).
  DOI: 10.1038/s41591-021-01323-8.
- Mumme H, et al. Single-cell analysis reveals altered tumor microenvironments of relapse- and
  remission-associated pediatric acute myeloid leukemia. *Nature Communications* 14, 6209 (2023).
  DOI: 10.1038/s41467-023-41994-0. GEO: GSE235923.
- Deng Q, et al. Characteristics of anti-CD19 CAR T cell infusion products associated with
  efficacy and toxicity in patients with large B cell lymphomas. *Nature Medicine* 26,
  1878-1887 (2020). GEO: GSE151511.
- Haradhvala NJ, et al. Distinct cellular dynamics associated with response to CAR-T therapy
  for refractory B cell lymphoma. *Nature Medicine* 28, 1848-1859 (2022). GEO: GSE197268.
- Griffiths JI, et al. Serial single-cell genomics reveals convergent subclonal evolution of
  resistance as early-stage breast cancer patients progress on endocrine plus CDK4/6 therapy.
  *Nature Cancer* 2, 658-671 (2021). GEO: GSE158724.
- Zhang Y, et al. Single-cell analyses reveal key immune cell subsets associated with response
  to PD-L1 blockade in triple-negative breast cancer. *Cancer Cell* 39(12), 1578-1593 (2021).
  GEO: GSE169246.
