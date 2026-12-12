# PPRNS v6.56 — re-execution summary (12 December 2026)

The original mathematical audit programs were recovered from the project's versioned records. They were checked in Python 3 using exact arithmetic. C++17 top-digit benchmark source passed a GNU C++ syntax check.

- **PASS:** canonical PPRNS blocks, residue encoding/decoding, signed arithmetic, successor/predecessor, binary halving, CRT queries, and compatible non-coprime prefixes.
- **PASS:** arithmetic level bounds, mixed-radix/CRT rank and shadow identities, and rational-lattice certified scale predicates (including constructed exact boundaries).
- **PASS:** specific multiplication missing-channel accounting.
- **PASS:** independent resampling as a regression check; it is not an identical rerun of the original statistical sample.
- **PASS:** Python comparison runs for ADD promotion and full signed ADD/SUB; measured execution times are environment-dependent.
- **PASS:** C++17 source syntax check; the complete 300,000-query timing campaign was not rerun during package assembly.

The locally assembled *full* reviewer ZIP contains more generated logs and a one-command runner. This repository contains the curated source code and selected recovered historical results. Absence of errors in finite tests is not a proof of every theorem, a validation of expected-time asymptotics, or evidence of a universal time advantage over binary arithmetic.

In particular, original raw samples for some supplementary average-case percentages were not fully recovered. Historical archived CSV data and new replications must not be conflated. The separate PPRNS-Hybrid, BAMM, PPRNS-Compact and RH/GRH research lines are outside this repository.
