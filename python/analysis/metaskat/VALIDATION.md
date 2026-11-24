# Minimal implementation validation — 2026-11-24

Executed: `python3 python/analysis/run_metaskat.py smoke --out .local/metaskat/minimal-final-20261124`.
SKAT 2.2.5 / MetaSKAT 0.90, R 4.5.3, Python 3.13.13, NumPy 2.5.0; fixed split seed 20261124.
Synthetic 600+600 and actual 1KG prepared 626+626 splits: **96 official individual/summary comparisons passed**.
Maximum absolute p error **1.18973536578082e-8**; official score/covariance intermediates also passed tolerances.
Passed: long raw indel ID, major-allele reversal with the same key, site-only variant, duplicate BIM avoidance,
empty gene/unit, monomorphic and exactly-15%/retained missing, deficient covariates, resume/options rejection,
abandoned staging recovery, summary-only combine with individual folders hidden, metadata-only dry-run.
Source pilot (`config/1kg-A`, ALL/chr21, 3 genes, 1,252 samples, 2 traits/2 cutoffs): **1.961 s**, child peak **224.58 MiB**, MSSD **34,284 bytes**.
Evidence: `.local/metaskat/minimal-final-20261124/report.json` and `.local/metaskat/minimal-pilot-final-20261124/pilot-metrics.json`.
Trusted prepared inputs: no source audit, same-size permutation/corruption detection, or per-resume checksum; no MVP/AoU or full server run.
