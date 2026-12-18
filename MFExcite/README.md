## [中文版本](https://www.misaraty.com/2026-12-18_mfexcite/)

## MFExcite

MFExcite predicts molecular oscillator strengths and absorption spectra at the def2-TZVP level from molecular geometries and 6-31G calculations. It uses XGBoost for excitation energies and **Intensity-Dependent Blending** to combine 6-31G oscillator strengths with predictions from two graph neural networks.

## Data

Download all nine molecular `.npz` files from [QeMFi v1.1.0](https://zenodo.org/records/13925688) and place them directly in `./data/` beside `MFExcite_v1.py`.

## Usage

In a Python environment with PyTorch installed, run

```bash
python -m pip install numpy pandas scipy matplotlib cycler xgboost scikit-learn threadpoolctl xlsxwriter
python MFExcite_v1.py
```

The script runs leave-one-molecule-out validation across nine molecules for seeds 42, 43, and 44 in sequence. It uses CUDA for the graph networks when available.

The script saves results under `./results_MFExcite_v1/`. See `Results/Summary.csv` for the main metrics and `MFExcite_Review.xlsx` for the full workbook. The `Main/` and `SI/` folders contain figures and tables.

| Parameter | Default |
| --- | --- |
| `SEEDS` | `(42, 43, 44)` |
| `SPLIT_SEED` | `42` |
| `RESUME` | `True` |
| `SAVE_WEIGHTS` | `True` |
| `PLOT_ONLY` | `False` |
| `OUTPUT` | `./results_MFExcite_v1/` |

Set `PLOT_ONLY = True` to regenerate figures and tables from saved results without retraining.

## Citation

QeMFi reference

* [QeMFi: A Multifidelity Dataset of Quantum Chemical Properties of Diverse Molecules](https://doi.org/10.1038/s41597-024-04247-3)

This work

To be added after publication.
