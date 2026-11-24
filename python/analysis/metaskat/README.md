# MetaSKAT: prepared local → official summaries → local combine

Requires Python 3.11+, NumPy, R and source-build compilers; run from the repo root.
Reads trusted `prepared/local`; no source PGEN/pgenlib or post-install network needed.

```bash
python3 python/analysis/run_metaskat.py install
python3 python/analysis/run_metaskat.py check
python3 python/analysis/run_metaskat.py smoke --out .local/metaskat-smoke
```

SKAT **2.2.5** and MetaSKAT **0.90** are pinned; dependencies use installed/CRAN versions.
Library: `.local/metaskat/R-library` (`METASKAT_R_LIB` override); logs record `sessionInfo()`.
Offline: supply the two tarballs in sibling `downloads/`, plus installed dependencies.
Smoke seed 20261124 uses synthetic blocks and a local 1KG fixture (`--prepared PATH` override).

**Server commands are unexecuted handoffs.** Confirm production paths; checked-in AoU
config names `output/aou-test-1111` and `covariate/smoke16/`.

```bash
# Metadata-only MSSD upper bounds
python3 python/analysis/run_metaskat.py export --config config/mvp --site MVP --out output/meta-mvp --dry-run
# Pilot: separate output, first 20 genes, both cutoffs, one phenotype.
python3 python/analysis/run_metaskat.py export --config config/mvp --site MVP --out output/meta-mvp-pilot --ancestries EUR --chromosomes 22 --max-genes 20 --phenotypes LDLC_final_mgdl_6sd_masked
# Full exports: run deliberately after the pilot; never started by smoke/pilot.
python3 python/analysis/run_metaskat.py export --config config/mvp --site MVP --out output/meta-mvp
python3 python/analysis/run_metaskat.py export --config config/aou --site AoU --out output/meta-aou
```

Restrict work with `--ancestries/--chromosomes/--phenotypes/--cutoffs`. One BED per
ancestry/chromosome stays in `private/`. After successful export, share only `units/`:

```bash
COPYFILE_DISABLE=1 tar -C output/meta-mvp -czf output/MVP.metaskat.tar.gz units
(cd output && sha256sum MVP.metaskat.tar.gz > MVP.metaskat.tar.gz.sha256)
# AoU analog: meta-aou, AoU.metaskat.tar.gz and its .sha256 file.
```

Check the received checksums, unpack into separate MVP/AoU directories, then combine:

```bash
mkdir -p incoming/MVP incoming/AoU
tar -xzf incoming/MVP.metaskat.tar.gz -C incoming/MVP
tar -xzf incoming/AoU.metaskat.tar.gz -C incoming/AoU
python3 python/analysis/run_metaskat.py combine --inputs incoming/MVP/units incoming/AoU/units --out output/meta-hom --model Hom
python3 python/analysis/run_metaskat.py combine --inputs incoming/MVP/units incoming/AoU/units --out output/meta-het --model Het
```

`meta_results.csv` uses local-style Burden/SKAT columns plus model/status; Liu is NA.
Plot source integration is separate.
Hom uses combined-MAF Beta(1,25); Het uses study-MAF Beta(1,25). Both use official APIs.
Selection uses the existing **site ALL-cohort count** filter, with `MAF.cutoff=1` at combine.
This is not the joint pooled-count variant set. Missing<15% and variance>0 are baseline QC
policies, not assertions of equivalence to unfiltered MetaSKAT. Stored 9 is mean-imputed;
legacy missing calls already stored as zero remain zero. No phenotype transformation is added.
`design()` preserves the covariate span while removing rank deficiency. REF/ALT-specific keys
are used directly; reversed REF/ALT identities, strand harmonization and liftover are unsupported.

Resume the identical export command with **unchanged prepared contents**. Completed manifests
check paths, named columns, options and package versions; no input fingerprint or repeat checksum.
A partial staging directory is ignored; failures leave logs in `private/`. Do not concurrently
write to one output directory. Changed settings need a new output; combine output must be empty.
An entirely empty study/unit gives explicit `not_computed_empty_site`, p=NA and nonzero exit;
it is never silently reduced to one study. Empty genes within nonempty units remain supported.

Dry-run uses MAF-filtered metadata counts before ancestry QC: it bounds MSSD size, not RAM/runtime.
**MSSD/MInfo disclose variant scores, alleles, MAF and covariance; they are sensitive summaries.**
Confirm matching build/normalization and disjoint samples. See `VALIDATION.md` for local evidence.
