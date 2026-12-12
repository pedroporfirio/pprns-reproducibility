# PPRNS — Reproducibility materials

Companion research code and computational verification data for:

**Pedro Porfirio Muniz Farias**, *Progressive Prime Residue Number System: Mathematical Properties and Algorithms*, manuscript v6.56 (12 December 2026), intended for submission to *Theory of Computing Systems*.

## Purpose

This is a standalone, reviewer-facing repository. It contains mathematical regression checks and selected experimental records for the **canonical PPRNS**, not the exploratory BAMM, PPRNS-Hybrid, PPRNS-Compact or RH/GRH projects.

Theorems and algorithms are described in the manuscript and in **Online Resource 1** (submitted separately). The computer programs perform finite exact-integer and rational-arithmetic checks; **they are not formal proofs**.

## Source code

- `src/pprns_core.py` — reference implementation (canonical blocks, signed operations, residue queries, CRT/MRS, halving).
- `audits/` — correctness tests for level changes, output bounds, mixed-radix/CRT identities and exact scale decisions.
- `benchmarks/` — scripts and C++17 code for comparative computational measurements.
- `historical_results/` — recorded result files from earlier manuscript revisions.

Where a program generates output files, run it in a writable local copy. Example:

```bash
python3 audits/prior_independent_audit.py
python3 audits/audit_adaptive_cert.py
python3 benchmarks/benchmark_scale_cost_v632.py --n 60 --repeats 2
python3 benchmarks/benchmark_full_add_sub_v633.py --quick
```

Python 3.10+ with its standard library is sufficient for the Python scripts. For the optional C++17 benchmark, use a GNU-compatible C++ compiler. Timing values vary across hardware and Python/C++ implementations.


### One-command verification

From the repository root, run:

```bash
python3 run_checks.py
```

For the full original-sized benchmark campaigns, use `python3 run_checks.py --full`; for the optional C++17 top-digit benchmark, use `python3 run_checks.py --run-cpp`. The runner creates new logs and generated JSON/CSV in `run_results/` and keeps the recovered historical files unchanged. A successful test run validates the finite test cases only.

## Reproducibility boundaries

The code and data are a curated snapshot, not a complete record of every development run. Some supplementary illustrative percentages were checked with independent resampling but the original raw draws for those rows were not all recovered. See the companion archive's documentation before interpreting them as exact historical replications.

**License:** Original source code and associated software documentation are available under the [MIT License](LICENSE), Copyright (c) 2026 Pedro Porfirio Muniz Farias. The historical result files and the manuscript have separate rights considerations; see [LICENSING_NOTE.md](LICENSING_NOTE.md).

## Citation and permanence

The release `tocs-v6.56-repro-1` (12 December 2026) has been archived in Zenodo:

- **Version-specific DOI (cite for exact reproducibility):** https://doi.org/10.5281/zenodo.25122155
- **Concept DOI (all versions):** https://doi.org/10.5281/zenodo.25122154
- **Corresponding GitHub release:** https://github.com/pedroporfirio/pprns-reproducibility/releases/tag/tocs-v6.56-repro-1

For reproducibility, cite the **version-specific DOI** and, once the manuscript is published, also cite the research article. Changes to the GitHub default branch after the release do not alter the version already deposited in Zenodo.

Contact: Pedro Porfirio Muniz Farias (ORCID: 0000-0002-6344-4448).
