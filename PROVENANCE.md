# Provenance and scope of this GitHub snapshot

**Manuscript:** PPRNS v6.56, 12 December 2026.

- `src/pprns_core.py` and the main historical `audits/` and `benchmarks/` were recovered from the research project's versioned Google Drive records (manuscript revisions v6.28–v6.34 and benchmark v6.30–v6.33).
- `audits/verify_prns_v628_independent.py` has a **portability-only edit**: it writes its JSON result next to the source instead of to a fixed `/mnt/data/` path.
- `audits/test_reference_core.py`, `audits/verify_mul_channel_counts.py`, `audits/replicate_selected_averages.py`, and `run_checks.py` were assembled for the December 2026 reproducibility review. They do not supersede proofs in the paper.
- `historical_results/` contains source result tables and logs from the earlier numerical campaigns. Some experiments from exploratory work were deliberately left out; other results are reproduced from regenerated outputs rather than original unrecovered raw draws.
- `PAPER_VERSION.json` stores SHA-256 hashes of the associated main and supplementary LaTeX manuscript sources. Those TeX/PDF manuscripts are intentionally **not** duplicated in this code repository.
- New `run_results/` are generated locally by `run_checks.py`; they should not be mistaken for the archived historical measurements.

**Limits:** Finite checks do not formally establish universal theorems. CPython and C++ benchmark timings depend on platform, compiler, interpreter, caches, inputs and what setup costs are counted. The baseline comparisons in the paper should be interpreted with their documented scopes. Research on BAMM, Hybrid, Compact and RH/GRH is not included.

The larger, session-assembled reviewer archive contains some additional logs and provenance hashes. This public GitHub tree is a curated, rerunnable code snapshot.
