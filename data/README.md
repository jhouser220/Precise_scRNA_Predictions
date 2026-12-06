# Data

**No data is hosted in this repository.** All datasets come from published studies and are
available from the sources below. `data/raw/` and `data/processed/` are listed in `.gitignore`.

Please cite the original studies if you use these datasets, and check each source's terms of use.

## Expected layout

```
data/raw/
├── GSE120575/
│   ├── GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz
│   ├── GSE120575_patient_ID_single_cells.txt.gz
│   └── sample_melanoma_adata.h5ad          # optional, from the PRECISE repo (see below)
├── Bassez/
│   └── <CELLxGENE download>.h5ad
├── GSE235923/
│   ├── GSE235923_RAW/                       # extracted GSE235923_RAW.tar
│   ├── GSE235923_series_matrix.txt.gz       # GEO series matrix (WHO classification)
│   └── AML_int.h5ad                         # made by scripts/preprocess_GSE235923.R
├── GSE235063/
│   ├── GSE235063_RAW/                       # extracted GSE235063_RAW.tar
│   └── AML_int.h5ad                         # made by scripts/preprocess_GSE235063_reference.R
└── GSE169246/
    ├── GSE169246_TNBC_RNA.counts.mtx.gz     # scRNA-seq counts (GEO supplementary files)
    ├── GSE169246_TNBC_RNA.barcode.tsv.gz
    ├── GSE169246_TNBC_RNA.feature.tsv.gz
    ├── GSE169246_series_matrix.txt.gz       # sample tissue, timepoint, treatment (optional)
    ├── Zhang2021_TableS1_clinical.xlsx      # Table S1 (mmc2.xlsx) of Zhang et al. 2021: response
    └── Zhang2021_TableS2_cells.xlsx         # Table S2 (mmc3.xlsx): per-cell sample, tissue, cell type
├── GSE151511/
│   ├── GSE151511_RAW.tar                    # one 10x matrix per CAR-T infusion product
│   └── GSE151511_series_matrix.txt.gz       # histology and 3-month PET/CT response
└── GSE197268/
    ├── GSE197268_RAW.tar                    # one 10x matrix (.mtx.gz) per sample
    ├── GSE197268_series_matrix.txt.gz       # product, timepoint, CAR sorting
    └── Haradhvala2022_Sup_Tab_1-6.xlsx      # paper supplement: per-patient response (download manually)
└── GSE158724/
    ├── GSE158724_10x.counts.txt.gz          # single-nucleus counts, 10x samples
    ├── GSE158724_10x.cell_types.txt.gz      # authors' cell-type labels, 10x samples
    ├── GSE158724_icell8.counts.txt.gz       # same for the iCell8 samples
    ├── GSE158724_icell8.cell_types.txt.gz
    └── GSE158724-GPL*_series_matrix.txt.gz  # patient, arm, timepoint, response (one file per platform)
```

Notebooks 01-03 write processed files to `data/processed/`. To keep the raw data elsewhere, set
the `PRECISE_DATA_DIR` environment variable to a folder with the layout above.

## Summary

| Dataset | Cancer type | Treatment | Label | Source |
|---|---|---|---|---|
| GSE120575 | Melanoma | Anti-PD-1 / anti-CTLA-4 | Responder vs non-responder | GEO |
| Bassez et al. 2021 | Breast cancer | Anti-PD-1, with or without prior chemotherapy | T-cell clonal expansion (E vs NE) | CELLxGENE |
| GSE235923 | Paediatric AML | Chemotherapy | CCR vs relapse | GEO (processed data only) |
| GSE169246 (Zhang et al. 2021) | Metastatic TNBC | Paclitaxel, with or without atezolizumab (anti-PD-L1) | RECIST response (PR vs SD/PD) | GEO + paper Table S1 |
| GSE151511 (Deng et al. 2020) | Large B-cell lymphoma | CD19 CAR-T (axi-cel); infusion products | 3-month PET/CT (CR / PR / PD) | GEO |
| GSE197268 (Haradhvala et al. 2022) | Large B-cell lymphoma | CD19 CAR-T (axi-cel, tisa-cel); products and blood | No relapse by 6 months (R vs NR) | GEO + paper Table S1 |
| GSE158724 (FELINE, Griffiths et al. 2021) | ER+ breast cancer | Letrozole, with or without ribociclib | Responder vs non-responder (tumour shrinkage) | GEO |

---

## 1. GSE120575: melanoma, checkpoint immunotherapy

- **Study:** Sade-Feldman M, et al. "Defining T cell states associated with response to
  checkpoint immunotherapy in melanoma." *Cell* 175(4), 998-1013 (2018).
  DOI: `10.1016/j.cell.2018.10.038`
- **Accession:** GEO [GSE120575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575)
- **Files:** `GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz` (expression, already
  log2(TPM+1)) and `GSE120575_patient_ID_single_cells.txt.gz` (per-cell response and therapy).
  Use the metadata file as downloaded; the notebook finds the table inside GEO's template.
- **Optional:** `sample_melanoma_adata.h5ad` from the `examples/` folder of the PRECISE code
  repository (https://github.com/yizhak-lab-ccg/PRECISE-). Notebook 01 uses its gene list to
  reproduce the paper's 10,082 genes exactly; without it, an approximate filter is used.
- **Description:** 16,291 CD45+ cells from 48 tumour samples of 32 patients, Smart-seq2.
  T-cell- and myeloid-enriched sorts are merged into their parent biopsy.
- **Samples used:** all 48, and the 19 pre-treatment samples separately.

## 2. Bassez et al.: breast cancer, anti-PD-1

- **Study:** Bassez A, et al. "A single-cell map of intratumoral changes during anti-PD1
  treatment of patients with breast cancer." *Nature Medicine* 27, 820-832 (2021).
  DOI: `10.1038/s41591-021-01323-8`
- **Download:** the pan-cancer checkpoint atlas on CELLxGENE,
  https://cellxgene.cziscience.com/collections/61e422dd-c9cd-460e-9b91-72d9517348ef
  (download the `.h5ad`; notebook 02 selects the BIOKEY donors).
- **Description:** early breast cancer (hormone receptor-positive or triple-negative); one dose
  of pembrolizumab (n = 29), or neoadjuvant chemotherapy followed by pembrolizumab (n = 11),
  about 10 days before surgery. 10x Genomics.
- **Label:** T-cell clonal expansion between the pre- and on-treatment biopsies (`outcome`
  E/NE; the atlas `Combined_outcome` Favourable/Unfavourable is the same split). There is no
  clinical response label in this study.
- **Samples used:** pre-treatment, 40 patients (9 + 3 expanders). Two BIOKEY donors without an
  outcome are excluded. One third of cells are sampled at random without replacement.

## 3. GSE235923: paediatric acute myeloid leukaemia

- **Accession:** GEO [GSE235923](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235923)
  (BioProject PRJNA988040). Associated publications: PubMed
  [37798266](https://www.ncbi.nlm.nih.gov/pubmed/37798266),
  [39703843](https://www.ncbi.nlm.nih.gov/pubmed/39703843),
  [40316535](https://www.ncbi.nlm.nih.gov/pubmed/40316535).
- **Access:** public, processed data only (`GSE235923_RAW.tar`, MTX/TSV files); raw reads are
  withheld for patient privacy.
- **Description:** cryopreserved bone marrow from paediatric AML patients at diagnosis (D),
  end of induction (E) and relapse (R); 31 samples from 20 patients; 10x Genomics 3'.
- **Samples used:** the 19 diagnosis samples (patient 15 has none): 6 relapse, 13 CCR.
- **Preprocessing:** `scripts/preprocess_GSE235923.R` (Seurat QC, SCTransform, Harmony) writes
  `AML_int.h5ad`.
- **Series matrix:** `GSE235923_series_matrix.txt.gz` from
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235923/matrix/ gives each sample's WHO
  classification, used as a genetic-risk covariate.

## 4. GSE235063: annotated paediatric AML reference (label transfer only)

- **Study:** Lambo S, et al. "A longitudinal single-cell atlas of treatment response in
  pediatric AML." *Cancer Cell* (2023).
- **Accession:** GEO [GSE235063](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235063)
- **Use:** not analysed with PRECISE. Its per-cell annotations (`Classified_Celltype`,
  `Malignant`) are transferred to GSE235923 in notebook 03. Its diagnosis samples are 23
  relapsed vs 4 censored, too unbalanced to serve as a second test cohort.
- **Preprocessing:** `scripts/preprocess_GSE235063_reference.R` uses the diagnosis samples'
  raw matrices and processed metadata and applies the same Seurat steps as GSE235923.

## 5. GSE169246: metastatic TNBC, paclitaxel with or without anti-PD-L1

- **Study:** Zhang Y, et al. "Single-cell analyses reveal key immune cell subsets associated
  with response to PD-L1 blockade in triple-negative breast cancer." *Cancer Cell* 39(12),
  1578-1593 (2021). DOI: `10.1016/j.ccell.2021.09.010`
- **Accession:** GEO [GSE169246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE169246).
  Only the scRNA-seq files are used (not scATAC).
- **Description:** CD45+ immune cells from tumour biopsies (breast, lymph node, liver, chest
  wall, lung) and blood of 22 patients, before treatment, after treatment and at progression;
  489,490 cells; 10x Genomics 5'. The count matrix (1.9 GB) holds all cells, genes x cells.
- **Response:** not on GEO. `Zhang2021_TableS1_clinical.xlsx` is the paper's Supplementary
  Table 1 (`mmc2.xlsx` on the journal site), with RECIST response (PR/SD/PD) per patient.
- **Cell metadata:** `Zhang2021_TableS2_cells.xlsx` is Supplementary Table 2 (`mmc3.xlsx`); its
  "Single cell clustering" sheet lists every cell's sample, patient, tissue, timepoint, treatment,
  response and the authors' cell type and cluster. Notebook 07 extracts it to
  `Zhang2021_TableS2_cells.csv` on first use. Download both tables from the journal site by hand.
- **Samples used (notebook 07):** pre-treatment blood (20 patients: 9 PR / 11 SD or PD; P028
  has no response) and pre-treatment tumour (14 patients: 6 PR / 8 SD; P010's tumour sample has
  only 8 cells), at most 3,000 random cells per sample.

## 6. GSE151511: CAR-T infusion products, large B-cell lymphoma (axi-cel)

- **Study:** Deng Q, et al. "Characteristics of anti-CD19 CAR T cell infusion products
  associated with efficacy and toxicity in patients with large B cell lymphomas." *Nature
  Medicine* 26, 1878-1887 (2020). PMID 33020644.
- **Accession:** GEO [GSE151511](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151511)
  (raw reads at EGA, controlled access).
- **Samples:** 24 infusion products, one per patient (16 DLBCL, 6 transformed FL, 2 PMBCL),
  profiled before infusion; 10x Genomics.
- **Response (in GEO, `3mo pet/ct`):** 9 CR, 1 PR, 13 PD, 1 not evaluable.

## 7. GSE197268: CAR-T infusion products and blood, large B-cell lymphoma (axi-cel, tisa-cel)

- **Study:** Haradhvala NJ, et al. "Distinct cellular dynamics associated with response to CAR-T
  therapy for refractory B cell lymphoma." *Nature Medicine* 28, 1848-1859 (2022).
  PMID 36097221. Code: https://github.com/getzlab/Haradhvala_et_al_2022
- **Accession:** GEO [GSE197268](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197268)
  (raw reads at dbGaP phs002922, controlled access).
- **Samples:** 32 patients (19 axi-cel, 13 tisa-cel). Infusion products from 31 patients (plus
  one re-treatment product), 20 pre-infusion blood samples (day -30, -5 or 0), and day +7 blood
  sorted into CAR-positive and CAR-negative cells; 10x Genomics 5'.
- **Response:** not in GEO. Per-patient labels are in the paper's Supplementary Table 1
  (`NIHMS1831634-supplement-1831634_Sup_Tab_1-6.xlsx` on PMC, PMC9509487; saved here as
  `Haradhvala2022_Sup_Tab_1-6.xlsx`, downloaded by hand because PMC blocks scripted downloads).
  Column `Response classification`: R = no progression or relapse by 6 months (16), NR (15),
  PR = partial responder (1). The number in `Sample ID` (e.g. `Axi-R-12`) is the GEO patient
  number (`Patient12`); patients 1-19 received axi-cel and 20-32 tisa-cel. Note that several NR
  patients had a complete response on the first scan and relapsed later.

## 8. GSE158724: FELINE trial, ER+ breast cancer, letrozole with or without ribociclib

- **Study:** Griffiths JI, et al. "Serial single-cell genomics reveals convergent subclonal
  evolution of resistance as early-stage breast cancer patients progress on endocrine plus
  CDK4/6 therapy." *Nature Cancer* 2, 658-671 (2021). PMID 34712959.
- **Accession:** GEO [GSE158724](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158724)
  (raw reads withheld for patient privacy; DNA-seq at dbGaP phs002287).
- **Samples:** single-nucleus RNA-seq of tumour biopsies from 41 patients at day 0 (36), day 14
  (35) and day 180 (24); 82 samples on 10x, 13 on iCell8. **The GEO count tables contain cancer
  cells only** (110,568 10x and 804 iCell8 nuclei, all labelled "Cancer cells"), so there is no
  immune or stromal compartment. Cell names start with the sample (`P11_M_...`: patient 11, mid;
  S = day 0, M = day 14, E = day 180).
- **Response (in GEO, per sample):** Responder vs Non-responder by tumour shrinkage on therapy.
  Day 0: 19 R / 17 NR (letrozole alone 6 / 5; letrozole + ribociclib 13 / 12); 10x only:
  16 R / 13 NR.
- **Cells per day-0 sample vary widely:** 18-6,389 on 10x (median about 1,500); 1-220 on iCell8.
  Requiring at least 100 cells leaves 23 10x samples (12 R / 11 NR).

---

## Notes on reuse

Processed per-cell outputs may not be redistributable. Check each source's terms before
committing anything derived from the data to `results/`. Summary statistics, AUCs and figures
are generally fine.
