# Liver-Enriched Secreted Proteins and Heart Failure

**Comparing Observational Associations With Mendelian Randomization Estimates**  
Reproducibility release v1.0.0, aligned to the 2026-12-07 submission draft and its final supplemental files.

This study used frozen cis-pQTL instruments to examine left ventricular (LV) mass and heart failure (HF) for 117 liver-enriched circulating proteins. The analysis combines lead-instrument screening, regional follow-up, colocalization, detectability assessment, an observational comparison with a post hoc external cohort check, and tissue-expression or eQTL interpretation. The main analysis was frozen on **2026-12-03 (Asia/Shanghai)**. The exploratory additions include extended assay and proxy coverage, precision and prior checks, the Shah observational comparison, calibration against published signals, tissue-expression descriptions and the Broadaway liver eQTL analyses. The [deviation log](protocol/deviation_log.md) separates prespecified, pre-freeze exploratory, post-freeze, and display-only work.

## Reproduce presentation outputs from frozen data

From the repository root, install the tested Python dependencies and run `npm install --ignore-scripts` for pptxgenjs 4.0.1, then run:

```sh
sh figures/main_v10/build.sh
sh figures/supp_v1/build.sh
python3 code/09_supplement/render_table_s7.py results/recheck/Table_S07.csv
python3 code/verify_presentation.py figures/main_v10/out/Fig2.pptx results/recheck/Table_S07.csv
```

The figure scripts produce editable PPTX. They use author-generated frozen data under [results/figure_source](results/figure_source/) and the published display geometry for Figure 5A. Set `LIVER_MR_MAIN_FIGURE_DATA` to an equivalent licensed data directory to use the original Figure 5A input tables. The submission vector PDFs for Figures S1–S3 are in [figures/supp_v1/published](figures/supp_v1/published/). To reassemble the supplement, set `LIVER_MR_FONT_DIR` to the licensed Times New Roman TTF directory, then run `python3 code/09_supplement/build_supplement_pdf.py Supplemental_Materials.pdf`. To use your own single-page exports from the editable figures, set `LIVER_MR_SUPP_ART` to the directory containing `FigS1.pdf` through `FigS4.pdf`. The default public PDF uses a local-reproduction notice in the Figure S4 slot. The assembler uses the Methods, figure legends, and Tables S1–S9 from [results/supplemental](results/supplemental/).

`build_submission_workbook.py` formats the author-side workbook. Run `python3 code/09_supplement/prepare_s19_release.py FORMATTED.xlsx SUBMISSION.xlsx` to apply the summary-only S19 scope. The public workbook keeps the submission table structure and source locators. Provider-level GWAS input measurements are omitted from the public workbook and CSV views. S27 holds the Njoroge source rows and descriptive classifications, with the external effect values left for local extraction. Relative source hyperlinks point to the corresponding release file or the source access register. To regenerate the public panel CSVs, run `python3 code/09_supplement/export_public_panels.py "results/supplemental/Supplemental Data.xlsx" <output-directory>`. [Supplemental Data.xlsx](results/supplemental/Supplemental%20Data.xlsx) · [Supplemental Materials.pdf](results/supplemental/Supplemental%20Materials.pdf)

## Reproduce the post hoc external observational check

The check compares the 25 fixed Figure 3B proteins against the CHS and AGES-RS incident all-cause HF results in Njoroge et al. S9 (pooled) and S8 (cohort-specific). It uses the established Shah probes and existing Stage 1 HERMES2 estimates. The [rules](protocol/external_cohort_rules.md) and [SHA-256 receipt](protocol/external_cohort_rules.sha256) are the original versions recorded before access to the external estimates. Strict A requires the pooled external 95% CI to exclude 1 on the observational side and the genetic and external CIs to be disjoint.

Download the original Supplemental Tables XLSX from the [PMC article's supplemental material](https://pmc.ncbi.nlm.nih.gov/articles/PMC12912791/). Save [the workbook](https://pmc.ncbi.nlm.nih.gov/articles/instance/12912791/bin/NIHMS2137982-supplement-005031_-_Supplemental_Tables.xlsx) as `../private-data/njoroge/NIHMS2137982-supplement-005031_-_Supplemental_Tables.xlsx` relative to the repository root, or pass its local path using `--workbook`. The script verifies the provider-file SHA-256 and uses the 25-row [Figure 3B input](results/figure_source/supp/FigS4_fixed_figure3b.csv).

```sh
(cd protocol && shasum -a 256 -c external_cohort_rules.sha256)
python3 code/06_observational/external_check/analyze_external.py
Rscript --vanilla code/06_observational/external_check/verify_export.R results/recheck/external_check/Fig_S4_source_data.csv
sh figures/supp_v1/build.sh 4
```

The [public S27 locator table](results/Table_S27.csv) records the worksheet and original Excel row for each of the 25 fixed proteins, including blank row locators for the four unmatched probes. The script verifies the SeqId and retrieves the matched cells from the reader’s local workbook. It writes the numeric Table S27 and Figure S4 data to the ignored `results/recheck/external_check/` directory. Of the 25 proteins, 21 match; 18 of 21 are class A (including A′), 8 meet strict A, and 20 have an external HR closer to 1. The [external report](results/external_cohort_report.md) documents cohort overlap and assay mapping. The [archived prechecks](archive/external_observational_prechecks/) record renal-effect coverage and orthogonal assay availability.

## Language of historical records

The original protocol, logs, and some historical report-generation scripts are written in Chinese. The dated source records are authoritative. The English translations preserve the historical decisions and terminology for reader convenience. Supplemental Data.xlsx presents the journal's supplemental tables in English. [Locked protocol translation](protocol/locked_protocol_text_EN.txt), [deviation log translation](protocol/deviation_log_EN.md), [observational comparison rules translation](protocol/observational_comparison_rules_EN.md), [English workbook](results/supplemental/Supplemental%20Data.xlsx).

**Historical reproduction check (2026-12-06).** On the author Mac, the packaged display scripts reproduced the slide-1 DrawingML bytes of all six v10 main figures and all three v1 supplemental figures. For the designated check, Figure 2 also matched archived presentation and theme XML. Its package-level Office timestamps may differ. The regenerated 10-row Table S7 CSV matched the approved table byte-for-byte. No regression, MR, harmonization, reclassification or genetic-data retrieval was run for these checks. See [verification details and hashed comparisons](results/reproduction/verification.json).

The [verification receipt](results/reproduction/verification.json) records both the historical submission checks and validation of the public package.

## Historical analysis order

The full run has access-dependent steps. See [external data and checksums](data_sources/README.md), the [frozen protocol](protocol/), and [runtime script locations](code/stage_index.csv). The portable staging helper recreates historical `work/` paths outside this repository. Each numbered directory holds the historical code for that step, with data-access helpers in `data_sources/extractors/`. Use a fresh writable workspace for the original run and retain a separate copy of the freeze outputs for comparisons.

```sh
python3 code/stage_workspace.py --config config.example.toml
cd ../liver-secretome-mr-work
```

| Order | Entry points and required inputs | Estimated elapsed time |
|---|---|---|
| 01 Candidates | Place HPA v26.0 proteinatlas.tsv.zip at `work/hpa26.tsv.zip`; run `python3 work/lock_list.py`. Verify the resulting candidate hash against protocol/digest/locked_candidate_list.sha256. | Under 2 min after download |
| 02 Instruments | Stage the named Ferkingstad ST01/ST02, UKB-PPP ST3/ST9, GTEx and EUR LD inputs. Run `work/collect.py`, `work/analyze_ld.py`, VEP annotation, then the `work/p3` intake, extraction, recompute and lead-freeze scripts. Keep release/assay metadata and checksum receipts beside the local input archives. | 1–4 h active work after inputs; multi-GB acquisitions and controlled access may add days |
| 03 Gate and lead instrument MR | Stage the Haas VCF and FinnGen NAFLD and LV mass lookups using `work/b1`. Clump, harmonize and run `Rscript work/b1/run_mr.R`, then `work/b1/report_b2.py`. Fetch the indexed LV mass, EUR HERMES2 and FinnGen HF sites with `work/c1/get_remote_outcome.py` and `Rscript work/c1/get_hermes.R`. Run `work/c1/harmonize.py`, `Rscript work/c1/run_stage1.R`, and `work/c1/check_report.py`. | 10–60 min on cached slices; hours with transfer |
| 04 Stage 2 and colocalization | Populate regional assays, stage-2 intake CSV files and local indexes. Run the archived batches through `work/c2/run_stage2_batch.py` with the recorded batch name and gene list, then `work/c2/final_tables.py`, `evidence_status.py`, and follow-ups in the same directory. Preserve archived lead ordering, windows and prior arrays. Separate post-freeze calibration/reference scripts are also in 04. | 1–6 h compute and disk access; author/provider data access may take longer |
| 05 Detectability and coverage | Follow `work/freeze_supplement/mde.py`, `work/freeze_supplement_v2/mde_units.py`, coverage helpers, and `work/final_postfreeze/frozen_analysis.py` on the archived analysis outputs. | Under 15 min for report-only work; proxy queries depend on source access |
| 06 Observational comparison | Obtain the exact Shah Source Data file and rule SHA-256. Use the mapping receipt and run `work/observational_comparison/compare.py` on the five declared models. Reproduce the post hoc CHS and AGES-RS check with `code/06_observational/external_check/analyze_external.py` and the separately downloaded Njoroge workbook. | About 1–15 min after source retrieval |
| 07 Expression and eQTL | Retrieve the HPA and GTEx aggregate expression files and liver eQTL inputs, then run the T1 and liver colocalization scripts. Run Broadaway marginal/isolated analyses in the recorded post-freeze order if rebuilding those results. | 15–120 min depending on regional transfer |
| 08 Figures | Use the figure commands above. The public path assembles v10 and v1 using the frozen data. Source-regeneration helpers are archived by original runtime name. | About 10–60 sec for the ten editable figures on a recent desktop; PDF export is application-dependent |
| 09 Supplement | Use the approved S1–S9 text/table snapshots and S10–S27 workbook sources. The older assembly scripts document the construction of the internal full workbook. Render S7 or PDF and export the public panel views as described above. | Seconds for S7; typically under a few minutes for figure export and PDF assembly |

These estimates are planning ranges, not measured full-pipeline performance. Full historical recomputation has not been executed for this release. It depends on provider data and historical staging files, including protected regional inputs and the archived raw extraction schemas; the reduced public CSVs are for result inspection and redraw. [Archive notes](archive/README.md) identify superseded attempts and feasibility scripts.

## Figure and table crosswalk

Figure labels and table numbers match the manuscript. Listed analysis scripts use their original basenames and are indexed with their release paths and runtime locations. S1–S9 display tables are supplied as CSVs. The public S10–S27 workbook retains the S11 and S15 instrument identifiers and derived results. S19 contains 15 summary rows. Complete regional summary statistics are available from the original data providers. CSV views for the other tables may contain a subset of workbook columns. [Script index](code/stage_index.csv), [display tables](results/supplemental/), [workbook panel index](results/supplemental/workbook_panels/panel_index.csv), [external data sources](data_sources/README.md).

| Item | Presentation/assembly script | Frozen content or underlying script |
|---|---|---|
| Figure 1 | `figures/main_v10/fig1.py` | `lock_list.py`, `frozen_analysis.py`, coverage CSVs |
| Figure 2 | `figures/main_v10/fig2.py` | `mde.py`, `mde_units.py`, `frozen_analysis.py`; CI counts and MDE CDF |
| Figure 3 | `figures/main_v10/fig3.py` | `compare.py`; matched observational and genetic estimates |
| Figure 4 | `figures/main_v10/fig4.py` | `run_stage1.R`, `stage2_mr.R`, `coverage_summarize.py`; FDR, posteriors and reference effect rows |
| Figure 5 | `figures/main_v10/fig5.py` | `export_inputs.py` and `export_ld.py` for regional input assembly; `coloc.R`, `frozen_analysis.py` for APOH posteriors |
| Figure 6 | `figures/main_v10/fig6.py` | `t1_expression.py`, `t1_ratios.py`, `mst1_t2_sensitivity.R`, `conditional_coloc.R` |
| Figure S1 | `figures/supp_v1/figS1.py` | `run_mr.R` liver-fat gate |
| Figure S2 | `figures/supp_v1/figS2.py` | `run_stage1.R`, `anchors.py`, HP lead-exclusion analysis |
| Figure S3 | `figures/supp_v1/figS3.py` | `compare.py`; sensitivity counts |
| Figure S4 | `figures/supp_v1/figS4.py` | `analyze_external.py`; [25-protein source locators](results/Table_S27.csv) |
| Table S1 | `build_supplement_pdf.py` | Source/releases inventory and outcome audit |
| Table S2 | `build_supplement_pdf.py` | Locked protocol, run and deviation logs |
| Table S3 | `build_supplement_pdf.py` | Editorial STROBE-MR checklist from approved supplement source |
| Table S4 | `build_supplement_pdf.py` | `sources_and_references.py` and sample overlap audit |
| Table S5 | `build_supplement_pdf.py` | `lock_list.py`, `recompute.py` |
| Table S6 | `build_supplement_pdf.py` | `work/b1/run_mr.R` and gate reporting |
| Table S7 | `build_supplement_pdf.py`, `render_table_s7.py` | `compare.py` and frozen category counts |
| Table S8 | `build_supplement_pdf.py` | `evidence_status.py` and anchor list |
| Table S9 | `build_supplement_pdf.py` | `stage2_mr.R` APOH multi-SNP and strict results |
| Table S10 | `export_public_panels.py` | Candidate funnel, fallback and pool assignment from `lock_list.py`, `recompute.py` |
| Table S11 | `export_public_panels.py` | `freeze_c1_stage1.py`, `harmonize.py`, `recompute.py`, `annotate_vep.py` |
| Table S12 | `export_public_panels.py` | `run_stage1.R`, `check_report.py`, Stage 2 entry file |
| Table S13 | `export_public_panels.py` | `mde.py`, `mde_units.py`, `frozen_analysis.py`, `anchors.py` |
| Table S14 | `export_public_panels.py` | `proxy_reference.py`, `proxy_report.py`, `proxy_estimates.py` |
| Table S15 | `export_public_panels.py` | `stage2_mr.R`, `prepare_cis_mr.py`, `final_tables.py`; includes the 5,226-row instrument ledger |
| Table S16 | `export_public_panels.py` | `stage2_mr.R`, `frozen_analysis.py`; cardiac posteriors |
| Table S17 | `export_public_panels.py` | `frozen_analysis.py`; cardiac prior sensitivity |
| Table S18 | `export_public_panels.py` | `work/c2/final_lipid/coloc.R` |
| Table S19 | `prepare_s19_release.py`, `export_public_panels.py` | `coverage_summarize.py`, `published_fenland.py`; 6 reference summary rows and 9 published Fenland colocalization model rows |
| Table S20 | `export_public_panels.py` | `qualify_calibration.py`, `calibration_stage2.py` |
| Table S21 | `export_public_panels.py` | `sources_and_references.py`, `lipid_references.py` |
| Table S22 | `export_public_panels.py` | `t1_expression.py`, `t1_ratios.py` |
| Table S23 | `export_public_panels.py` | `liver_coloc.R` and tissue direction audit |
| Table S24 | `export_public_panels.py` | `broadaway_coloc.R`, `mst1_t2_sensitivity.R`, `conditional_coloc.R` |
| Table S25 | `export_public_panels.py` | `map_proteins.py`, `compare.py` |
| Table S26 | `export_public_panels.py` | `compare.py`; class and sensitivity counts |
| Table S27 | `analyze_external.py`, `export_public_panels.py` | [Matched external estimates and source rows](results/Table_S27.csv) |

All supplemental workbook panels were initially assembled with `code/09_supplement/original_assembly/prepare_tables.py` and `build_workbook.mjs`, then formatted by `code/09_supplement/build_submission_workbook.py`.

## Environment, availability and licensing

R 4.5.3, Python 3.14.3, TwoSampleMR 0.7.4, coloc 5.2.3, and VEP 116 were recorded for the submission environment. PPTX generation uses pptxgenjs 4.0.1. See [environment details and captured versions](environment/README.md). An exact historical package lock is unavailable. [Data access](data_sources/README.md) links to provider releases, usage conditions and file-level checksums, and explains the third-party files excluded from this repository. [Release provenance](results/provenance.csv), the [historical checksums](protocol/digest/), and the [release checksum manifest](RELEASE_MANIFEST.sha256) have different scopes.

Project code is offered under [MIT](LICENSE). Author-owned documentation and permissible derived outputs are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), subject to author confirmation before publication. Third-party materials retain their source terms and attribution. The observational figures use selected Shah statistics with provider attribution. Reproduce the Njoroge figure locally from the provider workbook using Table S27 source locators. See [the external data register](data_sources/README.md) for the licensing basis. Figure 6 uses selected GTEx summary expression and third-party result citations. Suggested citation metadata is in [CITATION.cff](CITATION.cff). This is a local draft awaiting [author confirmation](AUTHOR_CONFIRMATION.md). The [.zenodo.json metadata](.zenodo.json) lists the manuscript title and four creators for a future software archive.

Run `shasum -a 256 -c RELEASE_MANIFEST.sha256` from the repository root to verify the release files. The manifest excludes itself and local Git metadata.
