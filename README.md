# P41 matched-inclusion sampling

[![Repository checks](https://github.com/vxxqv/p41-matched-inclusion-sampling/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/vxxqv/p41-matched-inclusion-sampling/actions/workflows/ci.yml)

[Verification and examples](docs/verification.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md)

[Versioned analysis and reproduction files](https://github.com/vxxqv/p41-matched-inclusion-sampling/releases/tag/v1.0.0)

Analysis code and numerical data for comparing detection probabilities under finite-population sampling designs. The inputs are anonymous genotype counts nested within protein groups. The computations compare pooled sampling, size-weighted sampling from one center, and sampling split between two days. The code also evaluates identification bounds, paired coverage, center omissions and small exact examples.

## Run the analysis

From the repository root, with Python 3.11 or later, choose a new output directory and run

```text
cd analysis
python -I -B reviewer_run.py --output ../p41-replay
python -I -B numerical_results.py --analysis . --out ../p41-tables
```

The core replay checks the inputs and compares its results with the stored numerical benchmarks. The additional count and probability tables are in [derived](analysis/derived/). The accession manifest and source reconstruction scripts support reproducing the independent-study inputs from the original deposit.

## Data sources and reuse

The original P41 code and original P41 contributions to the numerical analysis are available under the [MIT License](LICENSE). Source data remain subject to their respective terms.

Development counts were derived from the germinal-center archive accompanying DeWitt and colleagues. [Study](https://doi.org/10.1016/j.cell.2026.05.013) · [Pinned source repository](https://github.com/matsengrp/gcreplay/tree/5ff0d7639d555a970ecf336e6948df608c97fd09)

The independent-study data come from Ken Hu, Kevin Chen and Jason Cyster, *Spatial confinement promotes germinal center diversity and tempers immunodominance*. P41 transformed the deposited cell records into anonymous nested counts and sampling probabilities. The deposited source data retain their CC BY 4.0 terms. [Source deposit](https://doi.org/10.5281/zenodo.22179887) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
