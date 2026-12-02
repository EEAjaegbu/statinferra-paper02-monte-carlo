# Publication checklist — Paper 02

## Completed locally
- [x] Preserve original R archive and source without modification.
- [x] Include revised manuscript v0.2, protocol, primary results, original and final figures, pilot evidence and environment records.
- [x] Include original independent check tables and runnable new Python verifiers.
- [x] Recompute 11,100 empirical fields, 2,208 theory fields, 180 convergence entries and 2,625 overlapping post-processing checks.
- [x] Add block-level bias diagnostic, data dictionary, citation metadata and SHA-256 inventory.

## Before any public release
- [ ] Confirm Paper 02 funding and competing interests (Paper 01 declarations do not automatically apply).
- [ ] Approve reuse licenses for code and manuscript/data; suggested options are MIT for original code and CC BY 4.0 for original manuscript and data, subject to ownership and approval. No license file has been assigned in this draft.
- [ ] Confirm manuscript formatting in Word and check reference details against publisher records. The package build does not constitute a new bibliographic audit.
- [ ] Create a dedicated public GitHub repository (suggested name: `statinferra-paper02-monte-carlo`) or another author-selected repository. Do not overwrite Paper 01's archived release.
- [ ] Upload the extracted repository root contents, not just this delivery ZIP. Remove local generated `reproduced/` if present.
- [ ] Link the repository to Zenodo and create a release when metadata and licensing are final. Suggested research-package release tag: `v1.0.0` (distinct from manuscript v0.2).
- [ ] Verify the Zenodo archive and its version-specific DOI. Update the manuscript's data/code availability and repository citation metadata with the actual archive DOI. If using a separate manuscript deposit, reserve its DOI before finalising the PDF. Link the preprint to the archive as related work.
- [ ] Deposit the final manuscript as a preprint, with its own DOI if using a separate deposit. Verify both records, and add to ORCID and academic CV.

Do not invent a DOI or imply peer review. The independent full R execution and optional sensitivity study remain unperformed. Keep the original R archive immutable. If repository files change after package preparation, regenerate the SHA-256 inventory rather than expecting the original delivery checksum to match.
