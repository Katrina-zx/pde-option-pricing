# Heston pricing and local calibration research

Research snapshot covering Heston pricing, numerical PDE candidates and interval-based certification of local calibration. The delivered numerical study fixes nuisance parameters and calibrates two variance parameters. Five-dimensional global optimality is not established by this snapshot.

## Start here

- [Paper](FYP_Paper1_Final/documents/Paper1.pdf)
- [Expanded thesis](FYP_Paper1_Final/documents/Thesis.pdf)
- [Original release instructions](FYP_Paper1_Final/README.md)
- [Code map and reproduction instructions](FYP_Paper1_Final/fyp_clean/README.md)
- [Learning notebook](FYP_Paper1_Final/fyp_clean/FYP_Clean_Learning.ipynb)

## Run the existing checks

Use a separate Python environment for this project. The original package specifies its environment and dependencies; dependency installation and full numerical reproduction were not rerun during this packaging pass.

```bash
cd FYP_Paper1_Final
python -m pip install -r fyp_clean/requirements.txt
python reproduce_checks.py
```

For full experiments, follow the linked original instructions. Some scripts overwrite existing result files, so run them in a working copy.

## Repository layout

The original project is kept intact under `FYP_Paper1_Final/` to preserve relative paths, historical evidence and recorded checksums. Its folder names and original report wording are historical labels, not a new certification of completion.

## Packaging checks — 2026-12-01

Original archive: `FYP_Paper1_Code_Results_Thesis.zip`. All original files are preserved byte-for-byte. Python source files were parsed for syntax without executing the experiments. See `PACKAGING_CHECKS.json` for counts and `PACKAGE_SHA256.json` for the new file inventory.

The archived manifest includes its own filename with a stale digest. The other 311 listed files match their recorded digests. The original manifest is preserved unchanged; PACKAGE_SHA256.json separately records the packaged files and excludes itself.

These are file-integrity and syntax checks, not an independent validation of mathematical proofs, numerical accuracy or all reported findings.

## Contribution and provenance

This is an AI-assisted research working snapshot. AI assistance was used in developing code and written materials. Individual mathematical, implementation and verification contributions have not been independently audited for this repository; no claim of sole personal implementation or proof verification is made here. Original method and data attributions remain in the project documents.

## Third-party material

Bundled source data and reference archives retain their existing attributions. This packaging step grants no new license to third-party material. The complete bundle is prepared for private archival upload first; check redistribution terms before publishing bundled third-party files publicly.
