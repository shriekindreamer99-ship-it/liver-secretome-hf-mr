## Table S1. Data Sources, Versions, Sample Sizes, and Access Conditions

| Dataset | Release | Use | Study or analysis population | Coordinates | Access or citation |
| --- | --- | --- | --- | --- | --- |
| HPA | v26.0 | Candidate and expression annotations | Human tissue and cell atlas | Release gene boundaries | HPA release files and source study [3] |
| deCODE | SomaScan v4 ST01/ST02 and relevant regional releases | Circulating pQTL | Icelandic discovery study, 35,559 overall | GRCh38 | Published tables and release-specific archive request [10] |
| UKB-PPP | Olink Explore 3072 EUR ST3/ST9 plus selected full cis assays | Circulating pQTL | 34,557 European participants in discovery | GRCh38 | Published tables and controlled archive routes where applicable [11] |
| GTEx | v8 Liver and Heart Left Ventricle | Liver eQTL, liver–left ventricle direction comparison, and bulk RNA expression | Liver eQTL n=208, use tissue-specific sample sizes | GRCh38 | GTEx and EMBL-EBI eQTL releases [21] |
| 1000 Genomes | NYGC 30×, 20220422_3202 | LD, frequencies and display LD | 503 EUR | GRCh38 | IGSR 30× release [12] |
| MRI liver fat | Haas GCST90029073 | Liver-fat criterion exposure, exploratory given overlap | UK Biobank imaging, 32,974 | GRCh37 source | GWAS Catalog / study release [13] |
| NAFLD | FinnGen R13 NAFLD | Backup liver-fat criterion exposure | 3,943 cases, 496,243 controls | GRCh38 | FinnGen R13 release manifest [14] (cohort paper) |
| LV mass (non-indexed) | GCST90797578 | Primary outcome and liver-fat criterion outcome | EUR UKB CMR, 56,204 registered, 56,210 in queried harmonized rows | GRCh38 harmonized | GWAS Catalog [15] |
| Overall HF | HERMES2 Pheno1 EUR FORMAT-METAL | Primary HF outcome | 139,533 cases, 1,568,809 controls | GRCh37 | Cardiovascular Disease Knowledge Portal [16] |
| Strict HF | FinnGen R12 I9_HEARTFAIL | Concordance and alternate coverage | 37,653 cases, 462,695 controls | GRCh38 | FinnGen R12 manifest [14] (cohort paper) |
| Incident HF protein associations | Shah Source Data, Supplemental Figure 4 and Figure 2a and 2b sheets | Observational comparison | ARIC visit 3, ARIC visit 5, HUNT 3 | Not applicable | Publication Source Data [4] |
| Incident HF protein associations | Njoroge et al., supplemental S8 (cohort-specific) and S9 (pooled) | External check. HR per SD of log₂-transformed, standardized aptamer abundance | CHS: 3,368 participants, 1,150 incident HF events. AGES-RS: 5,231 participants, 440 incident HF events | Not applicable | Publication supplemental tables [5] |
| Pan-UKB biomarkers | EUR both sexes IRNT, 30640/30780/30870 | APOH lipid colocalization and biological comparators | ApoB n=399,003, LDL-C n=400,223, triglycerides n=400,639 | GRCh37 source, harmonized regions in GRCh38 where used | Pan-UKB [25] |
| Broadaway liver eQTL | Zenodo v2 marginal and isolated conditional archives | Exploratory liver colocalization | Four EUR cohorts, up to 1,183 | GRCh37 source | Zenodo 20433104 [22] |
| Published HF references | Rasooly et al., Table 2 and Supplemental Data 6, 9 and 10 | Direction and calibration comparators | Fenland proteomics and HERMES/MVP sources | As reported | Study supplement [7] |
| Serum iron | Bell et al. published EUR GWAS | Availability check for HAMP | 163,511, no usable local exact outcome result | GRCh38 | Study release [33] |

Sample sizes refer to the source study unless a variant-specific count is given. Coordinates distinguish source and harmonized genome builds. AGES-RS indicates Age, Gene/Environment Susceptibility–Reykjavik Study, CHS, Cardiovascular Health Study, CMR, cardiac magnetic resonance, eQTL, expression quantitative trait locus, EUR, European ancestry, GWAS, genome-wide association study, HF, heart failure, HPA, Human Protein Atlas, IRNT, inverse rank-normal transformation, LV, left ventricular, NAFLD, nonalcoholic fatty liver disease, pQTL, protein quantitative trait locus, and UKB-PPP, UK Biobank Pharma Proteomics Project.

## Table S2. Analysis Timeline, Prespecification, and Deviations

| Date | Decision or analysis | Timing relative to results | Analysis status | Scope |
| --- | --- | --- | --- | --- |
| Dec 2 | Candidate list and GTEx fallback eligibility | Before Stage 1 estimates | Prespecified | 141 candidates. The original protocol called for separate outcome MR for the five eQTL-only genes. |
| Dec 2 | Prespecified secondary outcome of LVEF (GCST90435261) | Listed before Stage 1 | Not performed; no contemporaneous reason recorded | GWAS Catalog, GRCh37, n = 36,083. Official input verified by MD5. |
| Dec 2 | Prespecified secondary outcome of GLS (GCST90435266) | Listed before Stage 1 | Not performed; no contemporaneous reason recorded | GWAS Catalog, GRCh37, n = 35,052. Official input verified by MD5. |
| Dec 2 | Prespecified secondary outcome of hypertensive heart disease (FinnGen R12 I9_HYPTENSHD) | Listed before Stage 1 | Not performed; no contemporaneous reason recorded | FinnGen R12, GRCh38, 11,728 cases and 345,634 controls. Metadata audited. |
| Dec 2 | Liver-fat criterion and backup instrument-strength rule | Before results for the criterion | Pre-analysis amendment | Overlap and tool-strength rules recorded before application of the liver-fat criterion. |
| Dec 2 | Liver-fat criterion results and mediation decision | After results for the criterion, before Stage 1 | Prespecified decision applied | Neither IVW estimate met the criterion. The liver-fat mediation layer was dropped. The liver–left ventricle direction comparison was retained. |
| Dec 2 | Final candidate-pool assignments and fixed screening families | Before Stage 1 estimates | Pre-analysis amendment | 117 primary, five eQTL-only, 117 BH hypotheses per primary outcome. |
| Dec 2–3 | Single-lead screen, FinnGen concordance and Stage 2 entry | Rules before Stage 1 estimates | Prespecified with documented amendments | Stage 2 entry included FDR hits and eligible anchors. Final complete-cis follow-up was scoped to eligible assays and HP. |
| Dec 3 | Saturated deCODE P tie order in Stage 2 | After initial regional calculations, before final Stage 2 outputs | Within-analysis deviation | Wald F ranks saturated ties. Stage 1 input stayed fixed. |
| Dec 3 | APOH lipid colocalization | After Stage 2 APOH signal, protocol before added lipid results | Exploratory (before primary results were finalized) | Pairwise Pan-UKB analysis was added. |
| Dec 3 | Complete H0–H4 and four-way reporting | Base shared threshold before Stage 2. Additional labels after results | Exploratory presentation (before primary results were finalized) | Retained all posteriors and added the weak-regional group for interpretation. |
| Dec 3 | Primary results and evidence tiers | Tier combination after Stage 2 results | Primary results; tier rules defined after Stage 2 results | Components were defined earlier. Combination into tiers followed the Stage 2 results. |
| Dec 3 | Whole-pool MDE and tissue RNA expression grading | After primary results. Rules before each supplement's results | Exploratory (after primary results) | Initial 117-protein detectability and 16-gene descriptive expression. |
| Dec 3 | Proxy coverage and estimates, HAMP/CP alternate outcome | After primary results. Rules before corresponding results | Exploratory (after primary results) | No replacement of original untestable rows. |
| Dec 3 | Broadaway availability and marginal comparison | After primary results. Rules before marginal results | Exploratory (after primary results) | APOH untestable. MST1 marginal prepared separately from conditional follow-up. |
| Dec 4 | CI scenarios, cardiac prior sensitivities and coverage ledger | After primary results. Rules before this round | Exploratory (after primary results) | Full fixed-denominator precision, 54 stored posteriors, five shared-prior levels and funnel audit. |
| Dec 4 | HF calibration and biological comparators | After primary results. Lists and rules before calibration or reference estimates | Exploratory (after primary results) | Five out-of-pool proteins. Two full follow-ups. Four lipid pairs and an unavailable HAMP–iron pair. |
| Dec 4 | MST1 marginal prior sensitivity and isolated eQTL signals | After marginal findings. Rules before sensitivity or conditional results | Exploratory (after primary results) | Five priors on marginal data and three isolated signals per assay at the baseline prior. |
| Dec 4 | Coverage of three previously strong HF references | After primary results. Rules before reference estimates | Exploratory (after primary results) | Stage 1 leads, alternatives, Fenland variants and proxies preserved as separate records. |
| Dec 5 | APOH display exports and posterior display labels | After estimates | Display only | LD display, six deCODE underflow display values, and weak regional evidence display label. |
| Dec 5 | Observational feasibility and classification rules | Feasibility without reference to genetic estimates. Classification rules before pairs | Exploratory (after primary results) | Shah data selected with a threshold of 59/98. Comparison rule checksum recorded before pairing. |
| Dec 6 | Reporting deviation for the five eQTL-only genes | Retrospective archive audit | Reporting amendment | The five instruments were archived and their outcome MR was not pursued. No traceable output is available. |
| Dec 6 | External observational cohort check | After primary results. Rules specified before external data access. | Post hoc | Fixed set of 25 Figure 3B proteins. Exact SeqId matching in CHS and AGES-RS. Supplemental Methods S8 and Table S27. |

Dates are in 2026 (Asia/Shanghai). Timing refers to the relevant results. For unperformed secondary outcomes, the date indicates prespecification. BH indicates Benjamini–Hochberg, eQTL, expression quantitative trait locus, GLS, global longitudinal strain, IVW, inverse-variance weighted, LV, left ventricular, LVEF, left ventricular ejection fraction, MDE, minimum detectable effect, and MR, Mendelian randomization.

## Table S3. STROBE-MR Reporting Checklist

| Item | Reporting element | Manuscript or supplemental location | Page |
| --- | --- | --- | --- |
| 1 | MR design in the title or abstract | Main title and Abstract, Methods. Both identify Mendelian randomization. | 1–2 |
| 2 | Background and rationale for MR | Main Introduction, paragraphs 1–2. Biological background and rationale for MR. | 3 |
| 3 | Objectives, prespecified hypotheses and scope of causal inference | Main Introduction, final paragraph, and Main Methods, Study Design. Supplemental Methods S1 and Table S2 distinguish prespecified and exploratory analyses. | 3–4 |
| 4a | Study design, populations, setting and dates | Main Methods, Study Design, Candidate Proteins and Genetic Instruments, and Outcomes. Table S1 gives the study populations and releases. Supplemental Methods S1 and Table S2 give analysis dates. Source publications in Table S1 provide cohort settings and recruitment dates. | 4–5 |
| 4b | Participant selection, sample sizes and timing of power calculations | Main Methods, Candidate Proteins and Genetic Instruments, Outcomes, and Stage 1 Screening and Detectability. Table S1 gives available study sizes. Supplemental Methods S3 gives power assumptions. Table S2 dates the exploratory detectability analysis. | 4–5 |
| 4c | Genotyping, QC and instrument selection | Main Methods, Candidate Proteins and Genetic Instruments. Supplemental Methods S2–S4 and Tables S10, S11 and S15 give instrument eligibility, genome builds, allele harmonization and LD rules. Table S1 cites source-cohort genotyping and imputation methods. | 4 |
| 4d | Exposure assays and outcome definitions | Main Methods, Candidate Proteins and Genetic Instruments, and Outcomes. Table S1 identifies protein assays and definitions for CMR-derived LV mass, HERMES2 overall HF and FinnGen strict HF. | 4–5 |
| 4e | Ethics and participant consent | Main Methods, Ethics | 7 |
| 5 | Instrumental-variable assumptions | Main Methods, Study Design states the three instrumental-variable assumptions. Supplemental Methods S3–S4 give harmonization and sensitivity-method assumptions. | 4 |
| 6a | Scale, units and handling of quantitative variables | Main Methods, Outcomes and Statistical Analysis. Supplemental Methods S3 and Tables S6 and S9 give effect units and distinguish the HERMES2 RR scale from the release label. | 5, 7 |
| 6b | Variant handling and weights | Main Methods, Candidate Proteins and Genetic Instruments, and Stage 2, Colocalization and Evidence Tiers. Supplemental Methods S2–S4 give the fixed lead, allele alignment, variant weights and LD cutoffs. | 4, 6–7 |
| 6c | MR estimators, uncertainty and covariates | Main Methods, Stage 1 Screening and Detectability, Stage 2, Colocalization and Evidence Tiers, and Statistical Analysis. Supplemental Methods S2–S4 give estimators and uncertainty rules. Table S1 cites the source-cohort models and covariates. | 5–7 |
| 6d | Missing data | Main Results, Candidate Proteins, Instrument Coverage and Liver Fat, and Figure 1B. Supplemental Methods S3 and Tables S11 and S12 document absent outcome sites and unresolved alleles. | 8, 19 |
| 6e | Multiple testing | Main Methods, Stage 1 Screening and Detectability, and Supplemental Methods S3. Benjamini–Hochberg correction uses 117 hypotheses for each primary outcome. | 5 |
| 7 | Assessment of assumptions | Main Methods, Study Design, and Main Discussion. Supplemental Methods S2–S4 and Tables S4, S11 and S16 document strength, harmonization, participant overlap and regional evidence. The Discussion addresses residual violations. | 4, 11–13 |
| 8 | Sensitivity and additional analyses | Main Methods, Stage 2, Colocalization and Evidence Tiers. Supplemental Methods S4 and S6–S8 and Tables S7 and S14–S26 give sensitivity and additional analyses. Supplemental Methods S8 and Table S27 document the external observational cohort check. | 6–7 |
| 9a | Software, versions and settings | Main Methods, Statistical Analysis gives R 4.5.3, Python 3.14.3 and package versions. Supplemental Methods S2–S4 give analysis settings. | 7 |
| 9b | Preregistration and protocol history | Main Methods, Study Design (protocol not registered), Supplemental Methods S1 and Table S2. The study used a dated local protocol and deviation log. | 4 |
| 10a | Sample counts, analytical flow and exclusions | Main Results, Candidate Proteins, Instrument Coverage and Liver Fat, and Figure 1. Table S1 lists source-study sizes. Tables S5 and S10–S12 give the candidate flow, exclusions and outcome coverage. | 8, 19 |
| 10b | Descriptive statistics | Main Methods, Candidate Proteins and Genetic Instruments, and Outcomes, and Table S1 give study sizes and case/control counts. Supplemental Methods S4 gives case fractions. Individual-level descriptive statistics are unavailable to this summary-data study. | 4–5 |
| 10c | Heterogeneity in contributing meta-analyses | Table S1 cites the HERMES2 meta-analysis. Supplemental Methods S4 and Table S15 report Q across MR instruments. A separate contributing-cohort heterogeneity analysis was outside the scope of this study. | Supplement |
| 10d.i | Transportability of variant–exposure associations | Main Methods, Candidate Proteins and Genetic Instruments, and Main Discussion, limitations. Tables S1 and S4 describe ancestry and cohorts. Supplemental Methods S6 and S8 describe comparability across assay sources and scales. | 4, 13 |
| 10d.ii | Exposure–outcome participant overlap | Main Methods, Outcomes and Comparison With Observational Associations, Main Discussion, and Table S4. The table distinguishes known cohort overlap from unknown participant-level intersections. Supplemental Methods S8 and Table S27 describe the external comparison, including cohort overlap in S8. | 5–6, 13 |
| 11a | Variant–exposure and variant–outcome associations | Supplemental Methods S3 and Tables S11, S12 and S15 give the exposure coefficients and allele-harmonized outcome associations. | Supplement |
| 11b | MR estimates, intervals and units | Main Results, Stage 1 Associations, Colocalization and Evidence Tiers, and The APOH–HF Locus. Figure 4A and Tables S9, S12 and S15 give effects and uncertainty. Supplemental Methods S3 documents outcome scales. | 9–10, 19 |
| 11c | Absolute risk over a defined period, where applicable | Main Methods, Outcomes and Statistical Analysis. The HF analysis reports relative effects, without a common baseline risk or time horizon for calculating absolute risks. | 5, 7 |
| 11d | Presentation of the main effects | Main Figures 1B and 2 show coverage, detectability and precision. Main Figure 4A shows the Stage 1 effects. | 19 |
| 12a | Findings from assessment of assumptions | Main Results, Stage 1 Associations, Colocalization and Evidence Tiers, and The APOH–HF Locus. Tables S11, S15 and S16 report instrument diagnostics and regional results. | 9–10 |
| 12b | Additional diagnostic statistics | Supplemental Methods S4 and Table S15 give multi-SNP Q, robust estimates and intercepts where estimable. | Supplement |
| 13a | Sensitivity to assumption violations | Supplemental Methods S4, Tables S15–S17, and Figure S2. These cover stricter LD thresholds, regional colocalization and HP lead exclusion. | Supplement |
| 13b | Other sensitivity and additional results | Main Results, Stage 1 Associations, Colocalization and Evidence Tiers. Supplemental Methods S6–S8 and Tables S12 and S14–S26 give additional and exploratory results, including indeterminate and untestable results. Supplemental Methods S8 and Table S27 report the external observational cohort check. | 9–10 |
| 13c | Direction-of-effect assessments | Main Methods, Stage 1 Screening and Detectability, and Supplemental Methods S3–S4 describe the forward MR analyses. The primary screen reports no directional or bidirectional MR assessment. | 5 |
| 13d | Comparison with non-MR evidence | Main Methods and Results, Comparison With Observational Associations, and Figure 3. Supplemental Methods S8 and Tables S7, S25 and S26 describe the shared set, different estimands and prespecified comparison rules. Supplemental Methods S8 and Table S27 give the methods and protein-level results of the external observational cohort check. | 6, 8–9, 19 |
| 13e | Plots for additional analyses | Main Figures 3–6 and Figures S1–S4 display additional results, including regional, prior-sensitivity and observational-comparison analyses. Supplemental Methods S8 and Table S27 describe and tabulate Figure S4. | 19–20 |
| 14 | Key findings tied to the objectives | Main Abstract, Results and Conclusions, and Main Discussion, opening paragraph. Key findings address coverage, precision, colocalization and tissue attribution. | 2, 11 |
| 15 | Limitations, bias direction or magnitude and imprecision | Main Discussion, paragraphs on precision and null results, the APOH locus, and strengths and limitations. These cover imprecision, coverage, pleiotropy, assay effects, overlap and remaining uncertainty about bias. | 12–13 |
| 16a | Interpretation in context | Main Discussion, paragraphs on previous proteomic MR, null results and tissue attribution. Main Figure 4C and Supplemental Methods S6 compare results with published HF signals. | 11–13 |
| 16b | Mechanism and gene–environment equivalence | Main Discussion, paragraphs on the APOH locus and on MST1 and tissue attribution. Supplemental Methods S7 and Figure 6 distinguish shared genetic signals and tissue expression. Genetically proxied exposure is interpreted within the limits of the study design. | 12–13 |
| 16c | Clinical relevance and intervention effect sizes | Main Discussion, paragraphs on magnitude benchmarks and null results. These explain the precision bounds and distinguish genetically proxied contrasts from a defined clinical intervention. | 11–12 |
| 17 | Generalizability by population, exposure timing and exposure level | Main Methods, Outcomes, and Main Discussion, limitations, give the ancestry and exposure context. Table S1 gives source populations. Main Methods, Statistical Analysis specifies per-SD contrasts. Transport to other ancestries, exposure durations or concentrations was not evaluated. | 5, 13 |
| 18 | Funding and funder roles | Main manuscript, Article Information | 14 |
| 19 | Data and code access | Main Methods, Data Availability, and Table S1 describe source access. The manuscript identifies GitHub and Zenodo as the code and archive destinations. | 4 |
| 20 | Conflicts of interest | Main manuscript, Article Information | 14 |

Checklist adapted from Skrivankova et al. [9]. STROBE-MR indicates Strengthening the Reporting of Observational Studies in Epidemiology Using Mendelian Randomization. The page column is reserved for final main-manuscript pagination.

## Table S4. Cohort Participation and Sample Overlap

| Source A | Source B | Overlap status | Basis |
| --- | --- | --- | --- |
| UKB-PPP | LV mass, HERMES2 HF, Haas MRI liver fat and Pan-UKB lipids | Possible partial | UK Biobank is a shared source. Exact participant intersections are unavailable. |
| deCODE | HERMES2 HF and Bell serum iron | Possible partial | Both include Icelandic data. Exact participant intersections are unavailable. |
| deCODE | UKB LV mass, FinnGen R12 HF and Pan-UKB lipids | No common documented source cohort | Icelandic, UK and Finnish source studies as applicable. |
| UKB-PPP | FinnGen R12 HF | No common documented source cohort | UK Biobank and Finnish source studies. |
| Haas MRI liver fat | LV mass | Possible partial | Both include UK Biobank imaging. |
| FinnGen R13 NAFLD | LV mass | No common documented source cohort | FinnGen and UK Biobank. |
| HERMES2 HF | FinnGen R12 HF | Possible partial | HERMES2 includes FinnGen R3. The R3/R12 intersection is unavailable. |
| HERMES2 HF | Shah ARIC visit 3 and visit 5 | Possible partial | ARIC contributed to HERMES2. CHS is also an HERMES2 cohort, but is not a Shah source in this comparison. |
| HERMES2 HF | Shah HUNT 3 | No common documented source cohort | HUNT 3 was not found in the HERMES2 EUR HF cohort list. |
| HERMES2 HF | Njoroge CHS | Shared cohort, intersection unknown | CHS contributed to the HERMES2 European all-cause HF analysis [16]. The participant intersection is unavailable. |
| HERMES2 HF | Njoroge AGES-RS | Possible indirect overlap | AGES-RS was not listed separately. HERMES2 includes Icelandic deCODE data, which may overlap with AGES-RS [5,16]. The participant intersection is unknown. |
| GTEx tissue releases | GTEx liver and left ventricle | Possible partial | Shared donors are possible across tissues. |
| Published HF references | Current HERMES2 HF or FinnGen comparison | Possible partial | Older HERMES data and contemporary HF releases can share participant sources. |

Overlap is classified at the cohort level. An unavailable participant intersection is unknown. AGES-RS indicates Age, Gene/Environment Susceptibility–Reykjavik Study, ARIC, Atherosclerosis Risk in Communities, CHS, Cardiovascular Health Study, EUR, European ancestry, HF, heart failure, HUNT, Trøndelag Health Study, LV, left ventricular, MRI, magnetic resonance imaging, and UKB-PPP, UK Biobank Pharma Proteomics Project.

## Table S5. Candidate List and Instrument Pool Assignments

| Record | Count | Pool or sentinel |
| --- | --- | --- |
| Starting list | 141 | All candidates, including 7 prespecified anchors |
| Main cis-pQTL pool | 117 | 112 confirmed initially plus five candidates resolved during instrument review |
| Liver-eQTL-only pool | 5 | Separate tool records |
| Excluded | 19 | No qualifying instrument under the prespecified rules |
| APOC4 | 1 | rs73045691 |
| LIPC | 1 | rs1077835 |
| MASP2 | 1 | rs9430347 |
| ORM2 | 1 | rs550478926 |
| PROZ | 1 | rs559054 |

Counts are genes. Table S10 lists all candidates and instrument fields. The five genes with an eQTL instrument only were not tested for outcomes and do not count as negative results. eQTL indicates expression quantitative trait locus, MR, Mendelian randomization, and pQTL, protein quantitative trait locus.

## Table S6. Genetically Predicted Liver Fat and Left Ventricular Mass

| Exposure | Estimator | k | β | 95% CI | P | Joint F |
| --- | --- | --- | --- | --- | --- | --- |
| MRI liver fat | IVW | 7 | −0.046 | −0.120 to 0.028 | 0.22 | 156.5 |
| MRI liver fat | Weighted median | 7 | −0.100 | −0.167 to −0.033 | 0.0036 | 156.5 |
| MRI liver fat | MR-Egger | 7 | −0.083 | −0.257 to 0.091 | 0.28 | 156.5 |
| FinnGen R13 NAFLD | IVW | 9 | −0.010 | −0.046 to 0.026 | 0.60 | 83.3 |
| FinnGen R13 NAFLD | Weighted median | 9 | −0.040 | −0.070 to −0.010 | 0.0094 | 83.3 |
| FinnGen R13 NAFLD | MR-Egger | 9 | −0.071 | −0.163 to 0.021 | 0.11 | 83.3 |

Effects and CIs are in inverse-normal LV mass SD per SD of inverse-normal MRI liver fat or per unit increase in log odds of NAFLD. The MRI estimate was exploratory because imaging sample overlap could not be excluded. k is the instrument count, P is nominal, and joint F is the first-stage statistic using the European LD reference. CI indicates confidence interval, IVW, inverse-variance weighted, LD, linkage disequilibrium, LV, left ventricular, MR, Mendelian randomization, MRI, magnetic resonance imaging, NAFLD, nonalcoholic fatty liver disease, and SD, standard deviation.

## Table S7. Observational–Genetic Compatibility and Sensitivity Analyses

| Observational model | Rule | Paired n | Associated n | A (A′) | B | C (C+) | Strict unresolved | Below threshold | D |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Fixed-effect meta-analysis | Primary | 89 | 25 | 23 (1) | 2 | 0 (0) | 0 | 64 | 28 |
| Fixed-effect meta-analysis | Strict | 89 | 25 | 21 (1) | 2 | 0 (0) | 2 | 64 | 28 |
| HUNT 3 | Primary | 89 | 2 | 2 (0) | 0 | 0 (0) | 0 | 87 | 28 |
| HUNT 3 | Strict | 89 | 2 | 2 (0) | 0 | 0 (0) | 0 | 87 | 28 |
| ARIC visit 3 | Primary | 89 | 12 | 12 (1) | 0 | 0 (0) | 0 | 77 | 28 |
| ARIC visit 3 | Strict | 89 | 12 | 10 (1) | 0 | 0 (0) | 2 | 77 | 28 |
| ARIC visit 5 | Primary | 89 | 4 | 4 (0) | 0 | 0 (0) | 0 | 85 | 28 |
| ARIC visit 5 | Strict | 89 | 4 | 4 (0) | 0 | 0 (0) | 0 | 85 | 28 |
| Random-effects meta-analysis | Primary | 89 | 17 | 17 (1) | 0 | 0 (0) | 0 | 72 | 28 |
| Random-effects meta-analysis | Strict | 89 | 17 | 14 (1) | 0 | 0 (0) | 3 | 72 | 28 |

All models use the same 89 paired proteins from the 117-protein pool. Counts use each model’s Bonferroni-adjusted P < 0.05. A′ is a subset of A, and C+ is a subset of C. Strict unresolved indicates primary A assignments that did not meet the strict criterion. Below threshold denotes a paired protein without an association under the published criterion. D denotes an unpairable protein. ARIC indicates Atherosclerosis Risk in Communities, and HUNT, Trøndelag Health Study.

## Table S8. Evidence Tiers and Prespecified Anchors

| Tier | Evidence | Count | Genes |
| --- | --- | --- | --- |
| 1 | Stage 1 HF hit, shared locus and same-assay concordance | 1 | APOH |
| 2 | Stage 1 hit and shared locus, without tier 1 criteria | 1 | MST1 |
| 3 | Stage 1 hit without qualifying colocalization | 9 | SELENOP, ITIH3, ITIH1, AGT, LEAP2, NPW, LPA, C2, APOA2 |
| 4 | Anchors with MDE reporting | 5 | HAMP, TF, CP, HP, FGF21 |

Counts are genes. Tier assignments followed Stage 2. Anchor selection was prespecified. Concordance used the same assay and r² < 0.1 instrument set. An anchor can have a planning MDE when the outcome estimate is unavailable. HF indicates heart failure, and MDE, minimum detectable effect.

## Table S9. APOH Estimates Across Assays, Outcomes, Instrument Sets, and Estimators

| Platform | LD set | Estimator | k | Outcome and scale | Effect (95% CI) | P | FinnGen concordance |
| --- | --- | --- | --- | --- | --- | --- | --- |
| deCODE | r² < 0.1 | generalized IVW | 39 | LV mass β (SD) | −0.004 (−0.021 to 0.012) | 0.62 | — |
| deCODE | r² < 0.1 | generalized IVW | 22 | HERMES2 RR | 0.962 (0.944 to 0.979) | 2.3 × 10⁻⁵ | — |
| deCODE | r² < 0.1 | generalized IVW | 33 | FinnGen OR | 0.940 (0.908 to 0.972) | 3.6 × 10⁻⁴ | discordant |
| deCODE | r² < 0.001 | IVW | 15 | LV mass β (SD) | −0.008 (−0.026 to 0.010) | 0.40 | — |
| deCODE | r² < 0.001 | IVW | 4 | HERMES2 RR | 0.959 (0.944 to 0.974) | 1.2 × 10⁻⁷ | — |
| deCODE | r² < 0.001 | IVW | 10 | FinnGen OR | 0.930 (0.894 to 0.968) | 3.8 × 10⁻⁴ | discordant |
| UKB-PPP | r² < 0.1 | generalized IVW | 54 | LV mass β (SD) | −0.003 (−0.020 to 0.014) | 0.74 | — |
| UKB-PPP | r² < 0.1 | generalized IVW | 47 | HERMES2 RR | 0.958 (0.942 to 0.973) | 8.9 × 10⁻⁸ | — |
| UKB-PPP | r² < 0.1 | generalized IVW | 55 | FinnGen OR | 0.953 (0.923 to 0.985) | 0.0038 | consistent |
| UKB-PPP | r² < 0.001 | IVW | 8 | LV mass β (SD) | −0.003 (−0.022 to 0.016) | 0.77 | — |
| UKB-PPP | r² < 0.001 | IVW | 5 | HERMES2 RR | 0.963 (0.937 to 0.989) | 0.0057 | — |
| UKB-PPP | r² < 0.001 | IVW | 7 | FinnGen OR | 0.943 (0.902 to 0.987) | 0.012 | consistent |
| deCODE | r² < 0.001 | weighted median | 10 | FinnGen OR | 0.921 (0.886 to 0.958) | 4.2 × 10⁻⁵ | — |
| deCODE | r² < 0.001 | MR-Egger | 10 | FinnGen OR | 0.913 (0.851 to 0.980) | 0.018 | — |
| UKB-PPP | r² < 0.001 | weighted median | 7 | FinnGen OR | 0.899 (0.853 to 0.948) | 7.3 × 10⁻⁵ | — |
| UKB-PPP | r² < 0.001 | MR-Egger | 7 | FinnGen OR | 0.888 (0.809 to 0.976) | 0.023 | — |
| deCODE | r² < 0.001 | weighted median | 4 | HERMES2 RR | 0.960 (0.945 to 0.975) | 1.8 × 10⁻⁷ | — |
| deCODE | r² < 0.001 | MR-Egger | 4 | HERMES2 RR | 0.956 (0.902 to 1.013) | 0.080 | — |
| UKB-PPP | r² < 0.001 | weighted median | 5 | HERMES2 RR | 0.962 (0.944 to 0.980) | 5.3 × 10⁻⁵ | — |
| UKB-PPP | r² < 0.001 | MR-Egger | 5 | HERMES2 RR | 0.928 (0.885 to 0.974) | 0.016 | — |
| deCODE | r² < 0.001 | weighted median | 15 | LV mass β (SD) | −0.005 (−0.022 to 0.013) | 0.58 | — |
| deCODE | r² < 0.001 | MR-Egger | 15 | LV mass β (SD) | −0.004 (−0.036 to 0.027) | 0.76 | — |
| UKB-PPP | r² < 0.001 | weighted median | 8 | LV mass β (SD) | −0.007 (−0.028 to 0.014) | 0.53 | — |
| UKB-PPP | r² < 0.001 | MR-Egger | 8 | LV mass β (SD) | −0.014 (−0.057 to 0.030) | 0.47 | — |

Effects and 95% CIs are per 1 SD of genetically predicted protein. HF coefficients and CI endpoints are exponentiated. k is the retained instrument count and P is nominal. A dash indicates that concordance was not assigned to that individual estimator row. CI indicates confidence interval, HF, heart failure, IVW, inverse-variance weighted, LD, linkage disequilibrium, LV, left ventricular, MR, Mendelian randomization, OR, odds ratio, RR, relative risk, SD, standard deviation, and UKB-PPP, UK Biobank Pharma Proteomics Project.
