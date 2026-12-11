## [中文版本](https://www.misaraty.com/2026-12-11_fashell/)

## FaShell

FaShell (**Fa**ctor-specific radial **Shell** weighting) is a MACE implementation that lets each factor in a many-body product learn how much each radial shell contributes to molecular energy and force predictions. It includes MACE, the channel-mixing control MACE-CM, the partitioned-shell model MACE-PS, and the Gaussian-shell model with center derivatives MACE-GSD.

## Data

Place the [revised MD17 archive](https://figshare.com/articles/dataset/12672038) at `./data/rmd17.tar.bz2` beside `FaShell.py`. The script extracts it automatically. An extracted dataset under `./data/rmd17/` also works. Keep the molecular NPZ files and the official train and test split files together in the extracted directory tree.

## Usage

In a Python environment with PyTorch installed, run

```bash
python -m pip install e3nn opt_einsum_fx ase numpy pandas matplotlib
python FaShell.py
```

The default configuration runs six aspirin ablation controls with seed 42. To compare the four main models, enable their four entries at the top of `CONFIG["methods"]` and comment out the six ablations. For the ten-molecule benchmark, also enable all ten entries in `molecules`. Use a fresh `output_dir` when changing experiments. Results are collected in `<output_dir>/table/all_metrics.csv`.

| Parameter in `CONFIG` | Default |
| --- | --- |
| `molecules` | `["aspirin"]` |
| `repeats` | Official split 1, seed 42 |
| `cutoff`, `channels`, `correlation` | 5 Å, 128 channels, order 3 |
| `epochs`, `batch_size`, `lr` | 2000, 10, 0.01 |
| `energy_weight`, `force_weight` | 1, 1000 |
| `output_dir` | `./MACE_v1` |

## Citation

MACE reference:

* [MACE: Higher Order Equivariant Message Passing Neural Networks for Fast and Accurate Force Fields](https://proceedings.neurips.cc/paper_files/paper/2022/hash/4a36c3c51af11ed9f34615b81edb5bbc-Abstract-Conference.html)

This work:

To be added after the paper is officially published.
