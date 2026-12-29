# GPR55 pIC50 regression

Exploratory machine-learning project that predicts the potency (pIC50) of small molecules against human GPR55 (GPCR55) from their chemical structures, and critically examines how far the public ChEMBL data support such a model.

The main finding is deliberately modest: a Random Forest on ECFP4 count fingerprints beats a mean baseline only slightly (R² 0.10 vs -0.01), because experimental noise is large relative to the range of potencies. The notebook documents the checks behind this conclusion.

## Contents

| File | Description |
|---|---|
| `GPCR55_ML_english.ipynb` | Full analysis: data curation, assay checks, modelling, validation and a results/discussion section (Google Colab notebook) |
| `README.md` | This file |

The ChEMBL-derived SQLite database is **not included** (see [Data](#data)).

## Workflow

1. **Load** IC50 records (nM) from a SQLite database and export them to CSV.
2. **Curate**: keep exact values (relation "=") from functional assays, standardise SMILES (largest fragment, neutralised), convert IC50 to pIC50 (`9 - log10(IC50 in nM)`), collapse duplicates to the median and drop molecules whose replicates differ by more than 1 log unit.
3. **Check assays**: records per assay and per source document, and agreement between assays for molecules measured more than once (used to estimate the experimental noise floor).
4. **Model**: Ridge, SVR, Random Forest and XGBoost on Morgan count fingerprints (radius 2, 2048 bits) and RDKit 2D descriptors, evaluated with scaffold-grouped 5-fold cross-validation (10 repeats) against a mean baseline.
5. **Validate**: y-randomisation, a min-max kernel SVR, applicability domain (similarity to the training data), an external set from a different assay readout, and subset analyses (HTS-only vs SAR-set molecules).
6. **Interpret**: Random Forest feature importance mapped back to substructures with `DrawMorganBits`.
7. **Summarise** results, limitations and possible next steps.

## Data

- **Source:** human GPR55 IC50 records from [ChEMBL](https://www.ebi.ac.uk/chembl/), stored in a local SQLite database (table `gpcr55_ic50_cleaned_nm`, values in nM). Please cite ChEMBL and check its terms of use when reusing the data.
- **Columns used:** `Smiles`, `Standard Value`, `Standard Relation`, `Assay Type`, `Data Validity Comment`, `Assay ChEMBL ID`, `Assay Description`, `Document ChEMBL ID`.
- **Modelling set:** 333 molecules from five image-based assays (CHEMBL1614165, CHEMBL1738480, CHEMBL1738365, CHEMBL1738638, CHEMBL1738314).
- **External set:** 15 molecules from two β-arrestin assays (CHEMBL4155951, CHEMBL2395561), which use a different readout and are never used for training.

## Requirements

- Python 3 with `pandas`, `numpy`, `scipy`, `scikit-learn`, `xgboost`, `rdkit`, `seaborn`, `matplotlib`
- The notebook installs RDKit with `!pip install rdkit` and is written for Google Colab; the other packages are available there by default.

## How to run

1. Upload the SQLite database to Google Drive.
2. Open `GPCR55_ML_english.ipynb` in Google Colab.
3. In the first code cell, set `db_path` and `output_dir` to your Drive locations (the defaults are `/content/drive/MyDrive/GPCR55_sqlproj/gpcr55.db` and `/content/drive/MyDrive/GPCR55_ML`), and make sure `csv_path` in section 1 points to the exported CSV.
4. Run all cells in order. The model comparison in section 4 is the slowest step (five models, two feature sets, 10 repeats of 5-fold CV).

To run locally, remove the `google.colab` mount and replace the Drive paths with local paths.

Random seeds are fixed (`random_state=0`, scaffold splits seeded by repeat index), so results should be reproducible for the same library versions.

## Key results

Scaffold-grouped 5-fold CV, ECFP4 count fingerprints, mean ± SD over 10 repeats:

| Model | R² | RMSE | MAE | Spearman |
|---|---|---|---|---|
| Mean baseline | -0.01 ± 0.01 | 0.41 | 0.32 | n/a |
| Ridge | -0.17 ± 0.07 | 0.44 | 0.35 | 0.20 |
| SVR (RBF) | 0.08 ± 0.02 | 0.39 | 0.31 | 0.21 |
| XGBoost | 0.05 ± 0.03 | 0.40 | 0.31 | 0.22 |
| **Random Forest** | **0.10 ± 0.02** | **0.39** | **0.30** | **0.25** |

- The improvement over the baseline is real (shuffled labels give R² ≈ -0.10) but small.
- The estimated experimental noise (SD ≈ 0.24, from 35 molecules measured in two assays) is large relative to the SD of the labels (0.41).
- The signal is concentrated in the SAR-set molecules (R² 0.17 within that subset) and absent in the HTS-only molecules (R² ≈ 0).
- The model did not transfer to the external β-arrestin set (n = 15), which differs in readout and chemistry.

See section 7 of the notebook for the full discussion and limitations.

## Limitations

- A single HTS campaign dominates the data (96% of records come from one source document), so chemical diversity is limited.
- The noise floor is estimated from only 35 paired molecules.
- Scaffold splitting does not fully remove close analogues from the test folds.
- Hyperparameters were not tuned (the kernel SVR constant C was scanned on the same cross-validation).
- The external set is small and uses a different assay readout.

## Possible next steps

- Classify active vs inactive molecules, using the censored ">" records excluded here.
- Add assays with a wider potency range and more diverse scaffolds.
- Tune hyperparameters with nested cross-validation.
