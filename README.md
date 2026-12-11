# Mucosal transcriptomic signatures in ulcerative colitis

This repository accompanies Meiying Yan’s analysis of published mucosal transcriptomic signatures and induction treatment outcomes in ulcerative colitis. It contains the R scripts, public input manifest and aggregate reference results used in the analysis.

## Version 1.0.1

The single-cell workflow now counts each sample-by-fine-subtype pseudobulk once
when calculating patient-level signature medians and cell counts. In GSE250487,
642 annotation records mapped to 568 distinct eligible pseudobulks. These yielded
378 patient-by-fine-subtype units from 12 patients. Across four signatures and 50
coarse/fine annotation strata, 136 of 200 combinations were testable, and 24 met
the Benjamini–Hochberg threshold. The archive includes corrected localization and
leave-one-patient-out summaries, the resource counts and exploratory severity
summaries. Figure 4f uses the updated patient-level results.

## Reproduce the analysis

See [README.txt](README.txt) for software requirements, public data sources, memory requirements and step-by-step instructions. After installing the dependencies listed there, run these commands from the project directory:

```sh
Rscript --vanilla run_validation_review.R
Rscript --vanilla scripts/check_review_tables.R
```

## Files

- [scripts/](scripts/) contains the R analysis and verification scripts.
- [data/](data/) contains the download manifest and expected checksums for the public input files.
- [signatures/](signatures/) contains the signature definitions and study registry files.
- [reference/](reference/) contains the aggregate reference tables and software inventory.

The [v1.0.1 release](https://github.com/ymy6221/uc-mucosal-healing-signatures/releases/tag/v1.0.1)
provides the downloadable archive `Supporting_Code_S1_v1.0.1.zip`.
The [v1.0.0 release](https://github.com/ymy6221/uc-mucosal-healing-signatures/releases/tag/v1.0.0)
preserves the earlier workflow.
