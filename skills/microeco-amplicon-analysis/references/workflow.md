# Microeco amplicon workflow reference

## Provenance

- Method: Liu et al., *A workflow for statistical analysis and visualization
  of microbiome omics data using the R microeco package*, Nature Protocols 21,
  1300–1324 (2026), DOI `10.1038/s41596-025-01239-4`.
- Protocol code: `ChiLiubio/microeco_protocol_v1`, commit
  `a24f82eec6e4812fdfe86281f32da4b506621008`.
- Tutorial: `ChiLiubio/microeco_tutorial`, commit
  `2df9bbccb70694230d83fbfbb9447a466beee13d`.
- Runtime used: R 4.6.2, microeco 2.5.0, file2meco 0.9.1.
- Example: 90 samples; three compartments, two cropping levels, and three
  fertilization levels. These biological conclusions belong only to the
  example data.

## Phase map

| Phase | Official steps | Project implementation/output |
|---|---|---|
| Import QIIME2-QZA, taxonomy, tree, sequences and metadata | 2 | `run_official_step.R`; Stage2 raw microtable |
| Kingdom/pollution filtering, taxonomy cleanup, factor ordering | 3 | Stage2 cleaned microtable |
| Rarefaction plus CLR, rCLR, GMPR, CSS, TMM, RLE, TSS, DESeq2 and Wrench | 4 | Stage2 normalized RData objects |
| Core taxa and shared/unique intersection | 5–6 | Stage3 CSV, RData and figures |
| Rarefaction curve and alpha metrics | 7 | Stage4 alpha metrics and figure |
| Alpha diversity contrasts, ANOVA, Kruskal–Dunn, linear, mixed models | 8 | Stage4 test tables and figures |
| Alpha–environment association | 9 | Stage4 bulk-soil correlation |
| Distances, PCoA, NMDS, PCA, DCA, PERMANOVA, ANOSIM, PERMDISP | 10 | Stage5 matrices, scores and figures |
| dbRDA, RDA, CCA, Mantel, partial Mantel and scatter fit | 11 | Stage5 ordination and association results |
| ASV differential abundance across multiple methods | 12 | Stage6 method-specific tables/RData |
| Cross-method ASV agreement | 13 | Stage6 Venn/bar outputs and summary membership tables |
| Genus/multi-taxon LEfSe, ANOVA, Kruskal–Dunn and Beta models | 14 | Stage6 high-level differential outputs |
| Differential genus–environment correlation | 15 | Stage6 Beta-regression association outputs |
| RF classification at ASV/genus level, Boruta, ROC/PR, importance | 19–20 | Stage7 classification outputs |
| RF versus SVM resampling comparison | 21 | Stage7 multi-model metrics |
| RF pH regression and RF/LM resampling comparison | 22 | Stage7 regression outputs |

Steps 16–18 are a community-simulation benchmark, and Steps 23–31 concern
metagenome/metabolome data; neither is needed for empirical amplicon results.

## Known limitations that must travel with the results

1. Official Step 12 encountered a Windows PNG-device path error during
   MaAsLin3 Fertilization plotting. `scripts/12b_recover_diff_remaining.R`
   disabled only the optional per-feature plots and completed the same
   statistical tables and later methods.
2. The official Step 10 script writes `t1` scores to the Aitchison NMDS score
   CSV although the figure uses `t2`. Do not use that CSV as Aitchison scores.
3. GMPR is a pure-R compatibility rebuild because R 4.6 had no current Windows
   binary. Its numerical equivalence to a compiled reference has not been
   independently established; this affects GMPR–Wilcoxon and consensus counts.
4. Mixed Beta models, some SVM resamples, LM resampling, and sparse DESeq2
   normalization emitted warnings. Keep them visible and avoid overreliance
   on a single affected method.
5. Bray–Curtis PCoA, PERMANOVA and ANOSIM in the official example use the 30
   rhizosphere samples only; they do not directly test all three compartments.
6. The protocol repository does not include a numeric golden-results package.
   The project verifies inputs, versions, formulas, file inventory, dimensions,
   logs and statistically coherent outputs, not bitwise identity with the
   publication figures.

## Core project evidence

- Preprocessing: 90 samples; 33,079 non-zero imported ASVs; 33,018 after
  filtering; 246 archaeal and 32,772 bacterial ASVs; rarefaction to 20,000
  reads leaves 22,777 ASVs and all 90 samples.
- Core taxa: 437 bulk, 386 rhizosphere, 126 endophyte; 393 shared by all three.
- Alpha Shannon means: bulk 7.048, rhizosphere 6.292, endophyte 2.977.
- Two-way rhizosphere PERMANOVA: fertilization R2 30.97%, cropping R2 4.54%,
  interaction R2 7.68%; PERMDISP P = 0.738.
- Ten differential-abundance methods: 78–408 significant ASVs; 51 significant
  in all ten, among 482 detected by at least one.
- Machine learning: fertilization genus RF test accuracy 91.67%; cropping genus
  RF 58.33% with no significant evidence above the 50% null; RF pH test RMSE
  0.1512 and R2 0.5052.
- Deliverables: 236 output files and 137/137 static expected filenames present.

## Project entry points

- Read first: `README.md`, `reports/microeco_amplicon_report.md`.
- Offline/printable: `reports/microeco_amplicon_report.html`.
- Machine-readable check: `reports/reproduction_check.json`.
- Curated numerical summaries: `results/summary/`.
- Full reproduced output: `results/official_run/Output/1.Amplicon/`.
- Run evidence: `reports/official_run/`.
- Environment and raw input integrity: `results/summary/environment_manifest.txt`
  and `input_md5.csv`.
