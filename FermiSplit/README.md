## [中文版本](https://www.misaraty.com/2026-12-23_fermisplit/)

## FermiSplit

`FermiSplit` accelerates plane-wave self-consistent field (SCF) calculations in the Density-Functional Toolkit (`DFTK`). It uses **density matrix response screening** to select orbital corrections and **band cluster refinement** to refine nearly degenerate bands together.

## Data

The script defines `15` crystal structures and their computational parameters. It retrieves pseudopotentials through `PseudoPotentialData.jl`. No manual data download is needed.

## Usage

On `Linux` with `Julia` and `taskset` installed, run

```bash
julia FermiSplit_v1.jl
```

The script creates a `Julia` environment, installs `DFTK 0.8.2` and `PseudoPotentialData 0.3.2`, and compares `FermiSplit` with native `DFTK` on a single CPU core. The benchmark covers `120` cases and includes ablation tests for the `15` primary cases.

Each run creates a timestamped folder under `./result_v1/`. See `Performance.dat` for timings and speedups, `VerificationSummary.dat` for accuracy checks, and `Status.dat` for the final verdict.

| Parameter | Default |
| --- | --- |
| `TEMP` | `0.01 Ha` |
| `MAXITER` | `60` |
| `TOL` | `1e-6` |
| `REFERENCE_TOL` | `1e-8` |
| `SEED` | `42` |
| `RESULTS` | `./result_v1/` |

## Citation

This work

To be added after publication.
