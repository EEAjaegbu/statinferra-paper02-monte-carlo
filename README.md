# StatInferra Research Programme — Paper 02

**An Empirical Assessment of Distributional Properties Using Monte Carlo Simulation: A Comparative Investigation of Estimator Accuracy, Convergence and Stability**

Author: Ebuka Emmanuel Ajaegbu · Independent Researcher, Lagos, Nigeria  
ORCID: https://orcid.org/0009-0000-8244-5633  
Package version: 0.2 (author-reviewed manuscript, archival preparation; December 2026)

## Research overview

The comparative study investigates six population-property estimators across ten probability models using five sample sizes and 1,000 experiment repetitions per configuration. It retains 50,000 experiment-level records and 300,000 sample statistics from a design requiring 166 million pseudorandom observations. The raw individual observations were not stored. The original R archive includes the source and random-number states needed to attempt regeneration.

The research distinguishes finite, infinite and undefined performance measures, exact versus numerical/asymptotic benchmarks, and sampling uncertainty versus Monte Carlo uncertainty. It is a computational investigation of established statistical theory, not a proof of new theorems.

## Repository map

| Folder | Contents |
|---|---|
| `manuscript/` | Revised v0.2 DOCX and PDF, Markdown content with relative figure paths |
| `protocol/` | Original proposed full-study protocol (not a preregistration) |
| `data/` | Original R output ZIP, preserved byte-for-byte; extracted copy for browsing, including experiment-level data, theoretical references, RDS objects and original figures |
| `scripts/` | Original R simulation; original Python post-processing; newly packaged empirical/convergence and theoretical verification scripts |
| `analysis/` | Original final analysis package, including 8 figures in PNG/PDF, figure atlas, 9 CSV tables and earlier results narrative |
| `validation/` | Historical check tables, fresh verification outputs, post-processing rerun log and block-level bias diagnostics |
| `environment/` | Original R and Python environment records and package-build recheck environment |
| `pilot/` | Original Normal pilot evidence and updated pilot v2 script/archive |

The revised manuscript supersedes the earlier editorial narrative in `analysis/`. For interpretation of cross-model scales and the t3 SD slope, use manuscript v0.2 and `DATA_DICTIONARY.md`. The original data and analysis packages were not edited. The Markdown manuscript content is provided for convenience, not as an exact automated reconstruction of the styled DOCX/PDF.

## Reproduce and verify the published numerical analysis

From the extracted repository root, use Python 3.13 or a compatible version. The tested dependencies are in `requirements.txt`. Create an isolated virtual environment if desired. On Windows, use `py -m pip` or `python -m pip` according to your installation.

```sh
python -m pip install -r requirements.txt
python scripts/verify_archive.py
python scripts/verify_theory.py
python scripts/build_final_analysis.py data/Full_Study_20261202_105543.zip reproduced/analysis
```

The first command after installation recomputes 37 empirical performance fields for each of 300 records, tests 180 convergence entries, verifies 46 original checksums and reports the 10 bias discrepancies in seven blocks. The theoretical script uses SciPy distribution functions, order-statistic integration and finite-support or long-truncated discrete sums; its 2,208 comparisons use absolute/relative tolerance 2e-7. Both scripts write new evidence in `reproduced/verification/`. The post-processing script produces eight figures and nine numerical tables and performs 2,625 overlapping core checks. Use fresh output directories; historical results remain unchanged. Graphics may differ across environments in rendering metadata, fonts or floating-point rounding.

## Regenerate the original Monte Carlo simulation (optional)

The study originally ran under R 4.5.2 on Windows 11. It needs only base R. Run in RStudio with the working directory set to the repository root:

```r
Sys.setenv(PAPER02_OUTPUT_DIR = file.path(getwd(), "reproduced", "R"))
Sys.setenv(PAPER02_SMOKE = "1")
source("scripts/Paper_02_Comparative_Monte_Carlo_v1.R")
Sys.unsetenv("PAPER02_SMOKE")
source("scripts/Paper_02_Comparative_Monte_Carlo_v1.R")
```

The first run is a 12-repetition smoke test, not research evidence. The second run generates the full 1,000 repetitions per configuration. Alternatively, run `Rscript scripts/Paper_02_Comparative_Monte_Carlo_v1.R` with `PAPER02_SMOKE` unset. The script uses fresh timestamped output folders; check `paper02_output_dir` in RStudio. Matching R version, RNG settings and seed (123) are needed for comparable random streams. Compare newly generated CSV tables to the archived CSVs with appropriate numerical tolerances; do not expect all PDF/PNG files or metadata to be byte-identical. Independent full R execution and RDS deserialisation were not performed during this package build.

## Integrity checks

`FILE_INVENTORY.csv` lists every packaged payload file with its byte count and SHA-256 digest; it excludes itself. Run `python scripts/check_package_integrity.py` before changing anything to verify the packaged files. The original R-generated MD5 manifest is preserved inside `data/` and separately verified by the empirical checker. Check counts overlap and must not be summed as unique independent validations.

## Citation and publication status

Use `CITATION.cff` for the manuscript citation. Paper 02 has no assigned DOI in this package. Earlier work (Paper 01): https://doi.org/10.5281/zenodo.24732738. Earlier StatInferra software: https://doi.org/10.5281/zenodo.24732680. Live laboratory: https://statinferra.vercel.app/. These are not Paper 02 identifiers.

This is an archival preparation package, not a journal-accepted manuscript or a public deposit. Funding and competing-interest declarations, licensing and Paper 02 DOI metadata must be confirmed before the public release. No new license is assigned without the author's approval. See `PUBLICATION_CHECKLIST.md`.
