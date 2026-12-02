# StatInferra — Paper 02 final analysis package

- `Results_and_Figure_Captions.md`: manuscript-ready results working draft, figure captions and limitations.
- `Paper02_Figure_Atlas.pdf`: eight figures (seven main and one supplementary), combined for review.
- `figures/`: individual vector PDFs and 300-DPI PNGs.
- `tables/`: seven analytical tables, full 300-row performance table and 2,625 numerical rechecks.
- `build_final_analysis.py`: source for this post-processing; does not simulate new random observations.
- `analysis_environment.txt`: input archive SHA-256 and computational environment.

Run with Python and installed numpy, pandas, matplotlib and pypdf:

```
python build_final_analysis.py Full_Study_20261202_105543.zip output_directory
```

Keep the original R output archive separate and unchanged. The Python script verifies the archive's recorded MD5 checksums, rechecks core numerical statistics against the original experiment-level CSV, and regenerates tables and figures. The results narrative and captions are editorial text; they are not generated automatically by the script. The new package is a post-processing supplement, not a replacement for the original full-study reproducibility archive.
