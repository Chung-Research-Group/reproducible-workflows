## Files for GBR model training

These files give the GBR results of the published paper:
H. Kim, T. Lee, S. Hong, K.-H. Kim, and Y. G. Chung, J. Chem. Phys. 164, 114502 (2026), https://doi.org/10.1063/5.0307954

The dataset has 499 structures. The training set has 396 structures and the test set has 103 structures.

| Folder | Contents |
| --- | --- |
| `get-features/` | Scripts that calculate the stoichiometric and geometric features |
| `data_split/` | Dataset and train/test split |
| `stoi/` | GBR model with the 55 stoichiometric features |
| `geo/` | GBR model with the 6 geometric features |
| `all/` | GBR model with all 61 features |

`requirements.txt` lists the Python packages.

### 1. Dataset and split (`data_split/`)

| File | Contents |
| --- | --- |
| `all_data.csv` | The 499 structures with their features and the target `log_Conductivity(log(S/cm))` |
| `split.ipynb` | Adds `Symmetry_encoding` and the sorted lattice parameters (`l_max`, `l_mid`, `l_min`), then makes the split |
| `all_data_with_encoding.csv`, `train.csv`, `test.csv` | Output of `split.ipynb` |

The split keeps all rows that have the same text in the `Composition` column in one set. `split.ipynb` makes 200 group splits (`GroupShuffleSplit`, `random_state=42`) and keeps the split with the smallest Kolmogorov-Smirnov statistic between the training targets and the test targets (0.0510).

### 2. Models (`stoi/`, `geo/`, `all/`)

Each folder contains these files:
1. The notebook. It does the hyperparameter search (scikit-optimize, 6-fold cross-validation on the training set), the final fit, the SHAP analysis, and the parity plot.
2. The fitted XGBoost model (`.pkl`).
3. The prediction workbook (`.xlsx`) with the sheets `data_train`, `data_test`, `importance`, and `score`.
4. A copy of `train.csv` and `test.csv`.

| Folder | Notebook | Model | Prediction workbook | Test MAE | Test SRCC |
| --- | --- | --- | --- | --- | --- |
| `stoi/` | `gbr_stoi.ipynb` | `gbr_elemental_target.pkl` | `gbr_elemental_target.xlsx` | 1.108 | 0.875 |
| `geo/` | `gbr_geo.ipynb` | `gbr_log_target.pkl` | `gbr_log_target.xlsx` | 1.525 | 0.702 |
| `all/` | `gbr_all.ipynb` | `gbr_integrated_combined.pkl` | `gbr_log_target.xlsx` | 1.172 | 0.814 |

The MAE is in log10(S/cm). When you load a model file and apply it to `train.csv` and `test.csv`, you get the predictions in its workbook.

`stoi/` and `all/` also contain the SHAP results for the test set: `all_samples_shap_values.csv`, `shap_importance_table.xlsx`, and `official_shap_plot.png`. In the `geo/` folders, run the notebook to make these files.

The folders `geo/abc` to `geo/cba` contain the geometric model with the lattice parameters `a`, `b`, and `c` from the CIF instead of the sorted parameters. Each folder uses one of the six column orders.

### 3. Notes

1. In `all/`, the notebook writes the prediction workbook with the name `gbr_integrated_combined.xlsx`. The workbook in this folder has the name `gbr_log_target.xlsx`. The plot cell reads this name.
2. The split uses the text of the formula. Six test rows have the same stoichiometry as a training row, but the formula has a different text (see the table below). Without these six rows (n = 97), the test MAE is 1.145 (`stoi/`), 1.579 (`geo/`), and 1.215 (`all/`).

   | Test row | Formula in `test.csv` | Training row | Formula in `train.csv` |
   | --- | --- | --- | --- |
   | `MP_13` | Li3OCl | `OBELiX_232` | Li3ClO |
   | `OBELiX_202` | Li6.2P0.8Si0.2S5Br | `USPEX_131` | Li6.20P0.80Si0.20S5Br |
   | `OBELiX_207` | Li6.5P0.5Si0.5S5Br | `USPEX_138` | Li6.50P0.50Si0.50S5Br |
   | `OBELiX_256` | Li6CaLa2Nb2O12 | `OBELiX_273` | Li6(La2Ca)(NbO6)2 |
   | `USPEX_141` | Li6La2Ca(Nb)2O12 | `OBELiX_273` | Li6(La2Ca)(NbO6)2 |
   | `USPEX_95` | Li2OHBr | `OBELiX_234` | Li2(OH)Br |

3. The CSV tables in `get-features/` are from the earlier version of the dataset (503 structures). The final dataset does not contain `USPEX_4`, `USPEX_72`, `USPEX_81`, and `USPEX_147`. The final feature values are in `data_split/all_data.csv`.
4. The files of the earlier version (503 structures) are in the history of this repository: folder `2025-SSE/GBR/train` at commit `7034ea4`.
