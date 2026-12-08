English translation for reader convenience; the original dated record is authoritative

# Deviation log

| Date | Stage | Deviation | Reason | Potential effect on results |
|---|---|---|---|---|
| 2026-12-02 | 0 / A | Completed the outcome table during the stage A metadata review. Public accessions were used for LVEF and GLS. The correspondence with existing local files remained unverified. | Dataset identifiers were missing from the checklist. The local GLS filename lacked an accession, and no local LVEF filename established its version. | The stage A list, instruments, and decision were independent of outcome registration. No outcome GWAS data were opened. |
| 2026-12-02 | A4 | Used ST02 for most deCODE assays and ST9 for UKB-PPP. | deCODE required an institutional affiliation and email to request assay download links. The UKB-PPP public registration page listed full data as controlled access. Two full deCODE assay files were already local. | Public tables covered reported signals only. SNP counts and the strongest SNP per assay could change. Eligible pQTLs could not yet be ruled out for 12 genes. The confirmed positives sufficed for a Go decision. |
| 2026-12-02 | A4 | Used a normal-equivalent F approximation when deCODE ST02 supplied marginal beta and P but no marginal SE. | The official supplement did not provide row-level marginal SEs. | The approximation served for screening and verified the P threshold. Exact F required matching beta and SE in the assay files. |
| 2026-12-02 | A4 | Some reported SNPs were absent from the reference, could not be allele-matched, or were invariant in EUR. | Variant coverage, samples, and allele representations differed between the original studies and NYGC. | The locked LD check could not be performed for these SNPs. See the variant-level audit. |
| 2026-12-02 | A5 | Used GTEx eGenes and significant variant–gene pairs. | The official GTEx v8 Liver full-association entry used requester-pays access. The public archive provided the best tissue-specific nominal P and significant pairs exported at each gene's threshold. | Reported verifiable coverage. Genes with unresolved pQTL status remained unassigned even when they had an eQTL. |

## Pre-run amendments (Patch P, before B1 results)

| Date | Item | Entry |
|---|---|---|
| 2026-12-02 | P1 | Added the continuation of section 0 and `outcome_audit.md`. Public accessions were checked. The provenance of the existing local LVEF and GLS files remained to be verified. |
| 2026-12-02 | P2 | Locked the branch for overlap that could not be excluded. Haas B1 was exploratory, and FinnGen R13 `NAFLD` was the backup. Both gates had to pass to retain the liver-fat axis. |
| 2026-12-02 | P3 | Obtain full cis statistics for both platforms before C, check beta, SE, MAF, and N, and separately save recalculated results to `iv_availability_v2.csv`. |
| 2026-12-02 | P4 | Use Nicholls' European LV mass GWAS `GCST90797578` for the formal analysis. Record the multi-ancestry status of `GCST90244711` and the LD sensitivity plan if that dataset is used. |
| 2026-12-02 | P5 | Record sample overlap for each pair. HERMES2 included deCODE. Replaced the general statement of no deCODE overlap with any outcome with pairwise cohort checks. |
| 2026-12-02 | P6 | Use Wald only for HAMP, emphasizing MDE and effects that could be excluded. Mark the estimate unavailable if the outcome lacked the instrument. Attempt colocalization only if a signal emerged. GTEx liver minimum nominal P was 0.00142, so HAMP did not enter the supplemental set. |
| 2026-12-02 | P7 | Check missense annotations for six anchor proteins before C. Flag HP as single-platform and test sensitivity to removal of its strongest SNP. Flag missense lead SNPs for possible epitope effects. |
| 2026-12-02 | P8 | Assign the 12 unresolved genes uniformly using full statistics and record the final sets and FDR family before C. P9 allowed assignment after completing the B gate. |
| 2026-12-02 | P9 | Paused at P1 to check local file provenance. P2 was archived. B1, B2, and B3 had not begun. |
| 2026-12-02 | P1 file verification | Use official GWAS Catalog files for GCST90435261 and GCST90435266. Exclude the untraced historical GLS.tsv and GLS.tsv.zip from analysis inputs and preserve the originals. Archive download sources and dates. Download in parallel with B1. |
| 2026-12-02 | P2b | Locked backup power criteria before B1 results. Fewer than 3 harmonized independent FinnGen R13 NAFLD instruments, or a joint single-exposure first-stage summary F < 10, made the gate indeterminate. If Haas passed and the backup was indeterminate, retain the exploratory result and pause for the user's decision. Report both instrument counts and F statistics under the locked B2 branches. Run B3 only if both passed. |

## B1 data checks

| Date | Stage | Entry | Effect |
|---|---|---|---|
| 2026-12-02 | B1 | Public YAML for GCST90797578 listed N=56,204. Each of the 16 included SNP rows listed N=56,210. Retained both original values with their provenance and discrepancy. | The MR models used beta and SE. N did not enter estimation. |
| 2026-12-02 | B1 | Haas variants rs35629458 and rs200149999 were missing at their corresponding GRCh38 positions in the formal outcome. Rechecked that indexed slices covered adjacent positions on both sides. Harmonization removed two SNPs. | Excluded under locked rules, without proxies. |

## Stage B closeout and pre-C1 amendments

| Date | Stage | Entry |
|---|---|---|
| 2026-12-02 | B2 / B3 / F | B2 officially yielded no signal. B3, the liver-fat mediation layer, and F2 were removed. Stage F retained only the GTEx liver–left ventricle eQTL direction comparison. Report the lack of a significant association, the Haas CI, and the definitions and scales of both exposures. |
| 2026-12-02 | P3 / P8 | Assign the 12 unresolved genes before any protein-to-outcome MR and recount using full cis statistics. Pause and report if fewer than 10 proteins enter the primary set. Report both final counts and the FDR family size after archiving, then await explicit C1 approval. |
| 2026-12-02 | C1 / C2 | Apply BH separately to LV mass and HERMES2 HF using the final primary set size. Retain missing entries and the frozen denominator, and show both corrected results together. Include LVEF and GLS after official MD5 verification. Designate hypertensive heart disease as secondary. |
| 2026-12-02 | C4 | The primary HF sensitivity analysis uses FinnGen R12 I9_HEARTFAIL. For HERMES2 FDR hits, FinnGen point estimates must have the same sign and fall inside the HERMES2 95% CI, with the same exposure orientation and effect scale. Report FinnGen significance separately. |
| 2026-12-02 | P3 access and recalculation | Full original deCODE and UKB-PPP archives were local for APOH and PON1, and cis regions were extracted. Both UKB-PPP archives matched Synapse MD5 values. Further deCODE access needed a form and emailed links. Further UKB-PPP access required Synapse permissions. Leave unavailable formal instrument counts blank. |
| 2026-12-02 | P7 audit | Checked platform leads for same-target missense status and marked them †. Recorded original deCODE same-target PAV flags for CP and HAMP separately. Flagged HP as single-platform with caution, noting HP1/HP2 structural variation and binding risk. The strongest-SNP sensitivity analysis removes that SNP from the locked same-assay instrument set, without a proxy. Formal leads and instrument sets were to be rechecked after P3/P8 were archived. |
| 2026-12-02 | P8 assignment status | Assign the 12 genes after review of full pQTL statistics. IL27's eligible liver eQTL was verified, but its UKB-PPP pQTL remained to be checked. FDR family awaited final recount. |

## C1 two-stage design (pre-run amendments before any protein-to-outcome results)

| Date | Item | Entry |
|---|---|---|
| 2026-12-02 | P3 paused | Paused bulk full-statistic downloads for the remaining 119 deCODE and 85 UKB-PPP assays. Retained full archives and available segments. Obtain full cis statistics for stage 2 selections. |
| 2026-12-02 | Primary and FDR sets frozen | Fixed the primary set at 117, comprising 112 confirmed at stage A plus 5 from P8. Fixed the supplemental set at 5. Separate BH correction for LV mass and HERMES2 HF with a family of 117 each. Stage 1 uses one confirmed lead cis-pQTL per protein. |
| 2026-12-02 | C1 stage 1 and C4 | Run Wald ratios with first-order SE for GCST90797578 and HERMES2 HF. Analyze FinnGen R12 HF in parallel. Directional agreement requires the same sign and a point estimate within the HERMES2 95% CI. Begin after user approval of set and family sizes. |
| 2026-12-02 | Stage 2 eligibility | FDR < 0.05 for either primary outcome or an anchor gene retained in the primary set. Obtain full cis statistics for these selections. Conduct generalized multi-SNP IVW as available, colocalization, liver eQTL source review, HP sensitivity excluding the strongest SNP, and MDE. |
| 2026-12-03 | Stage 2 batching and anchor scope | The user fixed three batches. For HAMP, TF, CP, HP, and FGF21 use stage 1 leads for MDE. Of these five, obtain full cis files only for the HP exclusion sensitivity. Supplement SELENOP reporting with the lead SNP, direction, platform, and sample overlap. |
| 2026-12-03 | AGT regional completeness | The official deCODE download passed the end of the full AGT cis region. Archive flanking variant coordinates, interval row count, and data fingerprint, and verify the frozen lead. The full-genome archive was incomplete and its MD5 unverified. Regional results carry their verification status. |
| 2026-12-03 | D2 / F1 | Used original GTEx v8 Liver statistics imported by EMBL-EBI for regional colocalization. Cross-checked official GTEx eGenes and dynamic API. F1 compared the batch 1 liver–left ventricle estimates for the same variant and effect allele. ITIH1 had insufficient left ventricle expression and stayed missing. |
| 2026-12-03 | Stage 2 exposure P adjustment | Initial batch 1 results showed published deCODE −log10(P) of Inf at multiple variants. Breaking ties by coordinate could move the true strongest variant away from the colocalization center. For all full stage 2 results, order tied Inf values by exposure Wald F and retain existing rules for finite P. Stage 1 instruments and FDR inputs remained frozen. |
| 2026-12-03 | C2 colocalization audit | For C2 UKB-PPP versus HERMES2, 10,307 matched variants triggered the automatic coloc.abf cap, with p1 and p2 both set to 1/10,308. The full-statistic lead window center was about 582 kb from the locked stage 1 variant. Archived the actual window and effective priors. |

## Final supplements and freeze

| Date | Item | Entry |
|---|---|---|
| 2026-12-03 | Final supplements 1 and 2 | Release all 54 existing PP.H0–H4 rows and add a display flag for weak signal when PP.H0–H2 sum to > 0.8. Report APOH and MST1 strict-LD estimates and same-target missense checks for frozen and full cis leads. Keep original thresholds. |
| 2026-12-03 | Final supplement 3 | Add three blood lipid pairings at the APOH–HF locus as instructed, using the same source for indexed full-region Pan-UKB EUR statistics. Record provenance and matching rules first. Archive nine pairwise colocalizations separately using original methods and thresholds. Record overlaps for each pair. |
| 2026-12-03 | Evidence tiers and freeze | Use `evidence_ladder.csv` for four tiers. Freeze stage 1/2, original thresholds, and final supplements. Primary set 117, supplemental set 5, separate BH families of 117 for LV mass and HERMES2 HF. No further proteins, outcomes, or relaxed criteria after freeze. |

## Post-freeze supplements

2026-12-03. The purpose was to clarify potentially confusing aspects of detectability and tissue expression interpretation and was unrelated to dissatisfaction with the main results. Each interpretation rule was archived before inspecting supplemental results. At most two supplemental analyses were permitted. This round performed two analyses in the sequence below. T2 only checked public metadata and the APOH review only inventoried existing results, without new analyses.

1. **Detectability.** Use the same frozen lead for each of the 117 proteins against GCST90797578 and HERMES2 HF. Retain two-sided α=0.05, 80% power, and first-order Wald SE from the anchor analysis. MDE=c×SE(outcome)/|β(exposure)|, with c solved numerically from Φ(c−z₀․₉₇₅)+Φ(−c−z₀․₉₇₅)=0.80. Checked against `work/c2/anchors.py` before calculation and used its exact two-tailed power solution. Original units were the LV mass GWAS effect scale and HF log odds, each using the exposure unit from the pQTL release. Assign “testable” with MDE only when an eligible instrument harmonizes successfully. Missing outcome variants, unorientable palindromes, other allele issues, or unusable statistics with an existing instrument are grouped as “outcome variant unavailable,” with source reasons retained by row. Mark “no eligible instrument” only when a qualified frozen instrument is absent. Untestable pairs have no estimated MDE, are shown separately, and are excluded from testable counts. No sample-size imputation or new downloads.
2. **T1 tissue expression.** Fix the 16 stage 2 genes. Consult HPA liver and heart muscle bulk and within-tissue cell types in the same HPA atlas, and GTEx v8 median bulk TPM in liver, left ventricle, and atrial appendage. Use released HPA bulk nTPM and single-cell units, interpreting each platform on its own scale. Hepatocyte predominance requires hepatocyte expression ≥1, highest among liver cell groups, and at least twice that of the next group. Near-absence in heart requires GTEx left ventricle and atrial appendage <1 TPM, HPA heart muscle bulk <1 nTPM, and all measured heart cell groups <1, with coverage at all four levels. Label “supports a circulating route” when both conditions hold. Label “cannot exclude local production” when any GTEx heart median is ≥2 TPM, HPA heart bulk is ≥2 nTPM, or any cardiac cell group is ≥2. Otherwise use “insufficient descriptive evidence,” keeping missing data separate. Expression is descriptive and causal conclusions follow the frozen main analysis.
3. **T2 availability check.** Use GTEx v8 liver full-association eQTL N=208 as reference and define “substantially larger” as N≥312 (at least 1.5-fold). Distinguish direct downloads, visualization/API only, and application required or no download found. Require verifiable full cis windows or catalog confirmation for APOH and MST1. Note coverage limitations if only significant eQTL/eGene reports exist. No eQTL summary statistics or colocalization.
4. **APOH inventory.** Read only existing records, results, and dates in the original project. Preserve original significance criteria and flag missing results or unverified data versions.

### Post-freeze T2 rules (archived before results, 2026-12-03)

The user authorized advancing the availability review to colocalization for two prespecified regions. Use full **marginal** statistics from the Broadaway et al. 2024 liver eQTL meta-analysis, Zenodo v2. Server requests were limited to gene- or coordinate-based slices for APOH (chr17) and MST1 (chr3). File and index metadata were permitted. No whole archive, whole chromosome, other regions, or full-archive byte streams for extracting slices. Prioritize the release's significant eGene and signal metadata. If no significant eQTL under the study's conditional independent signal P≤1×10⁻⁵ definition, use “not testable in this dataset.” Unverified coverage, significance, or slices remain indeterminate with reasons.

If slices and provider-confirmed significant eQTL were available, harmonize GRCh37/38, SNV alleles, beta, and SE against the corresponding stage 2 deCODE and UKB-PPP pQTL window ±500 kb from each assay's lead. Retain coloc.abf, p1=p2=1e−4, p12=1e−5, and ≥100 matched SNPs. PP.H4 > 0.8 indicates “shared with liver eQTL,” PP.H3 > 0.8 “distinct variants,” otherwise “indeterminate.” Lack of significant eQTL, inaccessible data, and harmonization failures are recorded separately from negative results. Outcomes, primary BH families, and frozen evidence tiers retain their original records.

Execution, 2026-12-03. The Zenodo v2 listing and authors' release offered only a full archive for marginal statistics. No regional index from the same release was found. Slices and significance were unverified for both genes, and colocalization was not run. See [T2 regional download status](t2_apoh_mst1_region_status.md) for required GRCh37 windows and reasons.

Presentation update. Original LV mass GWAS methods established inverse-normal phenotype SD for MDE. HF added exp(±MDE) and a legend explaining that untestable results do not imply negative results. T1 showed TPM for all three tissues, liver-to-heart ratios with blanks for zero denominators, and original expression tiers with rules archived verbatim. The writing inventory retained only traceable APOH findings. FinnGen R5 and the unlocated FinnGen DCM result were marked untraceable.

### Post-freeze coverage supplement (proxy SNP rules archived before results, 2026-12-03)

Include all untestable frozen MDE protein–outcome pairs for the two primary outcomes. Preserve the original exposure assay and frozen lead. Without an eligible frozen lead, there is no anchor. Use existing 1000 Genomes NYGC 30× GRCh38 EUR (503 people), with Pearson r² from biallelic SNV genotype dosage and the anchor checked by GRCh38 position and REF/ALT. A candidate must lie within the gene boundaries extended by 1 Mb on each side, have r² ≥ 0.8, and be a harmonizable biallelic SNV other than an A/T or C/G palindrome. Sort by descending r², ascending distance, then coordinate and allele. Check positions in the original outcome release, unique allele matches, finite beta, and positive SE. Archive LD, lookup trail, final status, and unrepaired reasons separately. Absence of the lead from the EUR reference or lack of usable variation makes the reference assessment unavailable. Report outcome coverage and allele verification only. Do not treat the proxy as the original pQTL direct effect. Label the table “post-freeze coverage supplement” and exclude it from original BH, MDE, and tiering.

Completed 2026-12-03. Validation found gaps between indexed byte ranges. Filled 56 segments and verified uninterrupted BGZF coverage of 21 cis windows. Reidentified the SERPINA7 frozen lead from the complete window. Reapplication of the original proxy rules found harmonizable proxies for 4/8 LV mass pairs and 3/19 HERMES2 HF pairs, 27 total. Both outcome files lacked chromosome X. Archived proxy coverage separately and retained the original BH, MDE, and tiers. [Post-freeze coverage supplement](proxy_coverage_postfreeze.md)

### Post-freeze supplemental estimates and T2 marginal archive (2026-12-03)

The user authorized reading frozen HAMP and CP estimates and observed MDE for FinnGen R12 I9_HEARTFAIL, labeled “alternative outcome coverage, outside the original analysis.” Estimate effects separately only for the seven previously matched proxy pairs. Prefer a previously archived marginal proxy beta from the same frozen assay, verified against GRCh38 alleles. If unavailable, use the frozen lead beta and archived EUR dosages for 503 people to approximate βX,proxy≈βX,lead×cov(Glead EA,Gproxy ALT)/var(Gproxy ALT). This is an LD approximation using the signed LD direction and assuming the original lead represents the relevant exposure signal. Distinguish direct estimates and approximations. Harmonize outcome beta to proxy ALT. Retain first-order Wald SE, two-sided α=0.05, 80% power, and the original exact-normal power solution for MDE. Report effect, 95% CI, and MDE. The approximate first-order SE does not propagate uncertainty in LD or exposure beta. Exclude these results from original BH, MDE figure, and tiers.

T2 relaxed the regional-download restriction to permit only the Broadaway 2024 Zenodo v2 marginal archive. Check the official size and MD5, then extract only APOH and MST1. Prefer the authors' independent signals for significance. With only the marginal archive, use the original paper's initial nominal cis-eQTL P≤1×10⁻⁵ as a gate, checking each gene across all available cis records. Mark absent data or lack of a significant eQTL “not testable in this dataset” with the actual reason. For significant genes, retain the locked per-assay windows, harmonization, single-signal coloc, and priors. PP.H4 > 0.8 means “shared with liver eQTL,” PP.H3 > 0.8 “distinct variants,” otherwise “indeterminate.”

Execution, 2026-12-03. HAMP and CP were both estimable in FinnGen R12 HF and marked “alternative outcome coverage, outside the original analysis.” None of the seven harmonized proxy pairs had a marginal proxy beta in the available archive, so used the dosage LD approximation and tabulated first-order Wald estimates, intervals, and MDE separately. Used original BH and tiers. APOH niHF and DCM colocalization findings came from the existing results matrix. [FinnGen supplement](hamp_cp_finngen_r12_alternative_coverage.md) · [Seven proxy pairs](postfreeze_proxy_wald_mde.md) · [APOH file and version provenance](apoh_nihf_dcm_coloc_provenance.md)

T2 completed 2026-12-03. The Zenodo v2 marginal archive was 1,965,696,758 bytes and matched official MD5 `f1fb76a91fe351fa965fd6859c2d291f`. APOH did not meet the original significance gate and was “not testable in this dataset.” MST1 marginal single-signal PP.H4 was 0.90163 for deCODE and 0.86652 for UKB-PPP, both “shared with liver eQTL” under the original thresholds. The authors reported three independent MST1 signals. These marginal analyses did not isolate secondary signals. [T2 regions and interpretation](t2_broadaway_apoh_mst1_coloc.md)

## Post-freeze supplements, final round (2026-12-04, Asia/Shanghai)

Scope was fixed to the user-specified A1–A3 and B4–B6. Use existing summary statistics and archives. Papers and public registries were used only to check provenance, expected directions, and cohorts. The original 117 proteins, primary outcomes, BH, tiers, and original result files remained frozen. Out-of-set calibration (B4) and existing phenotype pairs (B5) were registered and reported separately from the primary analysis. Keep all pre-specified failures and data gaps. Stop adding analyses after this round.

### Part A rules before computation (2026-12-04)

- **A1 effect bounds.** Use frozen stage 1 Wald β, SE, 95% CI, and original BH for each protein, retaining 117 rows per outcome. Frozen harmonization determines untestability. Proxies and FinnGen alternative outcomes do not fill gaps. The 5%, 10%, and 20% scenarios are ±0.05, ±0.10, and ±0.20 inverse-normal phenotype SD for LV mass and ±log(1+d) for HF log odds, i.e. OR in [1/(1+d), 1+d]. Use mutually exclusive categories in order: (1) untestable, (2) 95% CI excludes zero (nominal P<0.05), (3) CI includes zero and both endpoints are within bounds inclusive, and (4) CI includes zero and either endpoint exceeds the bounds. Also report separate counts of all CIs fully within bounds, any endpoint beyond, CIs fully outside on one side, and original BH<0.05. These scenarios are comparisons without equivalence tests. Use the original MDE algorithm with two-sided α=0.05, 80% power, and exposure per 1 inverse-normal protein abundance SD. Plot the empirical cumulative proportion over 117, with any plateau below 100% representing untestable proteins. Also report quantiles among testable proteins. HF horizontal axis uses the OR increase exp(MDE)−1. Retain log odds and the reciprocal in the decreasing direction.
- **A2 colocalization categories.** Use the original 54 frozen PP.H0–H4 entries. Assign shared at H4>0.8, distinct variants at H3>0.8, weak signal at H0+H1+H2>0.8, and indeterminate otherwise. Keep the five probabilities and the single highest hypothesis. Plot all 54 with gene, platform, and pair. Vary p12 only for all APOH and MST1 pairs among these 54 (1e−6, 3e−6, 1e−5, 3e−5, 1e−4). Fix variants, Bayes factors, p1, p2, windows, other inputs, and the effective coloc prior cap. Reweight and normalize the baseline posterior, reproducing the frozen values at baseline. Sensitivity does not change original interpretation.
- **A3 funnel and overlap.** Use `list_locked.csv` as the universe. Classify each gene exclusively against the frozen stage 1 list and final supplemental set. Distinguish exclusion reasons using full P8 checks and stage A measurement, cis-pQTL, and GTEx liver eQTL records. Verify the seven original anchors and six primary-set anchors separately. Build a pairwise overlap and version matrix from archived cohort lists. Distinguish possible partial overlap through known shared cohorts, no cohort in common or no known overlap, and unknown overlap. Record intersection sizes only when known. The verified HERMES2 cohort table supersedes early statements of no overlap between deCODE and HF.

### Part B eligibility rules (2026-12-04)

- **B4 pipeline calibration.** Select 3–5 out-of-set proteins using previously published all-cause HF MR direction, published or traceable same-pair colocalization, and eligible local deCODE or UKB-PPP cis-pQTLs. Do not use this round's HERMES2 estimates in selection. Use each published study's explicit support threshold and distinguish conditional posterior from this pipeline's H4. Prioritize explicit published PP.H4 ≥0.5 or existing results for the same pair. Record full regional availability separately. Use original cis, P<5×10⁻⁸, F>10, and allele rules. The subsequent lock records the final list, lead, source, anticipated direction, and interpretation of failure.
- **B5 longitudinal biological references.** Check the proposed lipid and iron pairs for primary-set membership, frozen lead, and data availability. Use the same frozen assay and SNP, without proxies. For Pan-UKB use existing matched-release EUR both-sex IRNT results, and for iron use local traceable exact serum iron results. Prespecify direction from published genetic or intervention evidence, per 1 SD standardized protein abundance. Same direction and nominal P<0.05 meets the expectation. Distinguish discordant direction, imprecision, and missing data. No new BH, outcomes, or downloads of unarchived statistics.
- **B6 cross-organ coverage.** Use a published UKB-PPP cross-organ study explicitly including heart and liver imaging. Check whether the 117 frozen genes map to its declared Explore 3072 measurement panel, using local primary-set gene–assay mappings, UniProt, and Olink ID. Distinguish single-target and compound-target assays. Report panel coverage only, without inferring phenotype-specific QC, availability of MR, or direction. No study data or supplements downloaded and no re-estimation.

### B4–B6 formal lock (before this round's reference results, 2026-12-04)

**B4 pipeline calibration.** Take all five proteins from Pereira et al. 2023 all-cause HF MR Table 2 with published PP.H4 >0.5, outside the 117, and eligible local ST9 cis instruments. Fix the UKB-PPP European discovery assay, lead, and direction below. Published tables on the two platforms did not confirm eligible cis instruments for NAE1 or MAPK3. APOC3, APOH, and ITIH4 were already in the 117. Use the frozen HERMES2 EUR Pheno1 definition and first-order Wald with two-sided nominal P for all five, without proxies. Recalculate colocalization only when full same-assay regional data are available, using the original ±500 kb, ≥100 matched SNPs, coloc.abf, and priors (p1=p2=1e−4, p12=1e−5). Recovery requires all three: the published direction, nominal P<0.05, and PP.H4>0.8. Record missing or unharmonizable stage 1 variants, discordant direction, nominal nonsignificance, insufficient colocalization, and missing colocalization data separately. Missing data prevent complete assessment. A lack of support means no recovery with these inputs and methods. UKB-PPP and HERMES2 both include UKB. Pereira's HERMES/MVP HF may overlap HERMES2 cohorts. Archive as “pipeline calibration.” [Pereira et al., Table 2](https://doi.org/10.1038/s41467-023-39253-3)

| B4 protein | UKB-PPP assay/OID | Frozen lead SNP | Expected HF direction | Published OR / PP.H4 |
|---|---|---|---|---:|
| TNFSF12 | OID20624 | rs80067372 | Lower | 0.96 / 0.79 |
| DLL1 | OID21525 | rs9356631 | Lower | 0.87 / 0.75 |
| ENPEP | OID30135 | rs33966350 | Lower | 0.96 / 0.74 |
| TNXB | OID21107 | rs9267797 | Higher | 1.03 / 0.61 |
| SIRPA | OID20304 | rs6136377 | Lower | 0.98 / 0.56 |

**B5 longitudinal biological references.** Fix five pairs: APOC3–TG (+), PCSK9–LDL-C (+), ANGPTL3–TG (+), ANGPTL3–LDL-C (+), and HAMP–serum iron (−). All four genes were in the 117 with eligible original deCODE lead instruments. Fix Pan-UKB EUR IRNT TG 30870 and LDL-C 30780, using the exact SNP from the same local release when available. deCODE and UKB share no study cohort. For iron review Bell 2021 EUR serum iron (N=163,511, Iceland, UK INTERVAL, and Danish blood donors). Partial overlap with Icelandic deCODE HAMP pQTL is possible, and the intersection is unknown. No downloads or estimates for unarchived exact SNPs. List all five pairs. [APOC3 direction](https://doi.org/10.1056/NEJMoa1307095) · [PCSK9 direction](https://doi.org/10.1056/NEJMoa054013) · [ANGPTL3 direction](https://pmc.ncbi.nlm.nih.gov/articles/PMC11182694/) · [Iron GWAS](https://doi.org/10.1038/s42003-020-01575-z) · [Hepcidin and iron regulation](https://pmc.ncbi.nlm.nih.gov/articles/PMC11624196/)

**B6 cross-organ measurement panel coverage.** Fix the 2,923-protein UKB-PPP Olink Explore 3072 panel of the 2026 published version of *The landscape of plasma proteomic links to human organ imaging*. Use only existing Sun 2023 ST3 and gene–assay mapping records to check and report coverage per protein. [Published paper](https://doi.org/10.1038/s41467-026-74715-4)

### Final-round execution archive (2026-12-04)

A1 produced 234 protein–outcome CI rows, with 109/117 LV mass and 98/117 HERMES2 HF estimable. The 54 A2 colocalizations included 4 shared, 9 distinct, 16 weak signal, and 25 indeterminate. Five p12 values were applied to 12 frozen APOH/MST1 pairs. A3 archived 117 primary, 5 supplemental, and 19 excluded genes. Six of seven anchors entered the primary set. HPX lacked a qualifying protein or liver expression instrument. All five B4 Wald estimates were estimable. DLL1 and ENPEP met stage 1, and none of the five had local same-assay full regions. B5 lacked exact local outcome variants for five pairs and retained the gaps. B6 mapped 89 single targets and one compound target, leaving 27 unmapped. Original BH and tiers remained frozen. Stop adding analyses when the round is closed. [A results](final_postfreeze/a_zero_new_data.md) · [B results](final_postfreeze/b_reference_audit.md)

### Post-freeze supplement, final work requested by the user (2026-12-04, locked before results)

Authorized only redrawing the original 54 colocalizations, five-p12 sensitivity for MST1 T2, HERMES2 stage 2 for DLL1 and ENPEP, and the four designated lipid references. The primary set, original BH, tiers, and existing archive remain frozen. Stop adding analyses after this batch.

1. Keep the original posterior probabilities and thresholds for the 54 tests. Display the original “weak signal” group as “protein-side signal only” and define it explicitly by H0+H1+H2>0.8. Preserve the row-level dominant hypothesis and mark H0/H2 exceptions. Do not interpret H0/H2 rows as protein-only signals. For MST1 T2, use five p12 values (1e−6, 3e−6, 1e−5, 3e−5, 1e−4) only for Broadaway 2024 Zenodo v2 marginal liver eQTL paired with both archived pQTL platforms. Keep all other inputs as frozen T2. Report H0–H4 and apply original interpretation thresholds at each value. The single-signal model does not separate secondary signals.
2. B4 covers only DLL1 (UKB-PPP OID21525) and ENPEP (UKB-PPP OID30135), which met stage 1. Use full official same-assay European discovery marginal statistics. Use gene ±1 Mb, P<5e−8, F>10, EUR reference n=503, r²<0.1 for generalized IVW, and r²<0.001 as sensitivity. For a single usable SNP, use Wald and flag the multi-instrument estimate unavailable. Colocalization uses same-assay lead ±500 kb, harmonizable biallelic SNPs against HERMES2 Pheno1 EUR, ≥100 SNPs, p1=p2=1e−4, p12=1e−5, and original coloc.abf. Recovery requires the original stage 1 direction and nominal P<0.05 plus PP.H4>0.8 in this round. Report stage 2 direction and significance separately, without changing the gate. UK overlap confines interpretation to pipeline calibration. Mark indeterminate if full data are unavailable.
3. B5 fixes APOC3→TG (+), PCSK9→LDL-C (+), ANGPTL3→TG (+), and ANGPTL3→LDL-C (+). Download only relevant indexed chr1/chr11 windows from matched Pan-UKB EUR both-sex IRNT 30870/30780. Use bidirectional liftover of each frozen GRCh38 lead and verify the same alleles in GRCh37. Use no proxies. Retain ±500 kb for coverage verification only. Compute first-order single-SNP Wald β, 95% CI, and nominal P. Expected direction and two-sided P<0.05 meets the expectation. Record failure or missingness per pair. Mark HAMP→serum iron “data unavailable, not performed.”

The DLL1 cis window reaches the chr6 terminus and stops at GRCh38 position 170,805,979. Use completion of the chromosome member to establish the boundary. If the official TAR transfer completes that member first, copy and verify its gzip CRC, same-assay ST9 frozen SNP, and coverage without waiting for the other chromosomes. Keep the original download, and record the full-archive hash if complete.

### Final archive (2026-12-04)

The four requested steps were completed. The redrawn 54-test chart uses the display label “protein-side signal only” with the original H0+H1+H2 group. Thirteen had H1>0.8. Three APOA2/deCODE rows were H0-dominant and marked †. MST1 T2 five-prior calculations matched baseline and posterior reweighting. Both lowest prior settings were indeterminate. Official discovery TARs for DLL1 and ENPEP arrived. Hashes for the chr6 and chr4 gzip members used in analysis matched the completed TARs byte for byte. DLL1 had 26/4 instruments under loose/strict LD, H1=0.92471 and H4=0.02226, and was not recovered. ENPEP had two loose-LD instruments and one strict-LD instrument (Wald), H3 about 1 and H4=2.36514×10⁻¹⁶, and was not recovered. The four frozen Pan-UKB lipid variants harmonized directly with expected direction and nominal significance. HAMP–serum iron was “data unavailable, not performed.” The original freeze inventory passed and new analyses stopped. [Closeout report](final_addendum/addendum_report.md) · [Final freeze](final_addendum/analysis_freeze.md)

### Post-freeze supplement, three strong-reference instruments and MST1 conditional colocalization (2026-12-04, locked before results)

Limited to two items. The primary 117, primary outcomes, frozen BH, and tiers stay unchanged. Report posterior evidence against the hypothesis and missing data as observed. Freeze after both items.

1. Check APOC3, ITIH4, and APOH, the three strong colocalization references from Pereira et al. 2023 Table 2. Establish each frozen lead, other same-assay instruments meeting original cis/P/F criteria, and same-gene instruments on the other platform from frozen lists, exposure releases, and archived full regions. Record original Fenland SNPs individually when verifiable in public supplements. Verify rsID, bidirectional GRCh37/38 conversion, position, and unique allele match against HERMES2 EUR Pheno1 and FinnGen R12 I9_HEARTFAIL. Distinguish missing frozen lead, alternative instruments, absent source coverage, and harmonization failure. Do not recompute BH for the two original analyses. Report extra single-instrument estimates separately as coverage checks. For proxies retain 1000 Genomes GRCh38 EUR n=503, r²≥0.8, same cis region, nonpalindromic harmonizable alleles, and the original sorting by r², distance, and coordinate. Prefer same-assay proxy marginal beta/SE. If unavailable, report labeled LD projection only where signed dosage covariance is estimable. Seek proxies only for missing frozen leads and prioritize available direct instruments. Present assays, scales, and populations beside published data. Compare directions and shared evidence across studies, and compare effect size only if scales are confirmed equivalent. Retain the original concern about horizontal pleiotropy for APOH and possible HF cohort overlap.
2. Use the original Broadaway 2024 Zenodo v2 isolated conditional release for MST1, taking all three ST3 independent signals. Verify release size and MD5. Extract all available MST1 cis records per signal, checking SignalLead, beta, SE, EAF, and N. Use bidirectional GRCh37/38 conversion to harmonize with the two archived MST1 marginal pQTL sets. Retain fixed ±500 kb per assay, ≥100 unique matched SNVs, quant sdY=1, and coloc.abf p1=p2=1e−4, p12=1e−5. Report three lines for each platform with PP.H0–H4, candidate shared variants, available SNP count, and missingness reasons. Classify PP.H4>0.8 as shared, PP.H3>0.8 as distinct, and others as indeterminate. No new prior scan, changes to HF results, or tissue or causal attribution. Conditioning applies to the liver eQTL only. pQTL statistics remain frozen marginal data.

### Post-freeze supplement, execution of the two items and final freeze (2026-12-04)

Standardized the 2023 citation to the published first author Rasooly et al. (Pereira was a coauthor). HERMES2 EUR lacked the frozen APOC3 and ITIH4 leads, but each had at least one same-assay instrument and a match to one original study instrument. FinnGen R12 retained the ITIH4 lead and lacked the APOC3 lead. Two prespecified APOC3 proxies harmonized. The primary displayed proxy used signed LD projection for rs530885291. Direct APOH HF estimates agreed in direction, with FinnGen failing the frozen consistency criterion. Checked all five original Fenland variants. HERMES2 rs377621139 was recorded by rsID and coordinate, with the original allele pairing unverified. The original BH and tiers were retained.

Broadaway v2 isolated archive matched its byte count and MD5. Ran six pairings for three ST3 signals and two pQTL platforms. Signal 1 had PP.H3>0.8 on both. Signal 2 was H1-dominant on both. Signal 3 PP.H4 was 0.799594343 (deCODE) and 0.754104450 (UKB-PPP). None of the six had PP.H4>0.8. Kept full posteriors, dominant hypotheses, available SNP counts, and conditional candidate shared variants. Rechecked posterior probabilities independently. Both items were frozen and new analyses ended. [Results report](final_two/final_two_report.md) · [Final freeze](final_two/analysis_freeze.md)

### Figure 4a display data (2026-12-05)

Figure 4a display-only export, outside analysis. Prepared LD coloring, gene annotations, and display −log₁₀(P) for variants already plotted.

### Exploratory post-freeze precheck, observational liver-enriched proteins and HF (2026-12-05)

Review only availability, fields, models, units, protein matching coverage, and cohort overlap for public prospective proteomics. Audit Shah 2024 Source Data and all supplements, then Njoroge 2026 Tables S8/S9 and ARIC validation tables. If neither qualifies, review Emilsson 2023. Use the 117 frozen proteins, selected assay identifiers, and the HERMES2 HF status file for 98 testable proteins. Do not open frozen genetic estimates, select by observational size, direction, or P, rerun associations or MR, make formal figures, or change frozen results.

Match in order by exact SomaScan SeqId checked across versions, explicit single-target UniProt, and unambiguous cross-platform gene name. Document multi-targets, complexes, isoform mismatches, and one-to-many matches. For multiple probes prioritize the original selected assay SeqId, then the smaller numeric SeqId, retaining all candidates. Flag uninterpretable target matches separately.

For each source, cohort, and model, report overall and interpretable coverage, match levels, missing units/CIs, and pairable coverage among the 98 testable proteins. The main gate is ≥59/98 with a reliable interpretable observational estimate. Also report actual coverage out of 117 and original 71/117 target for comparison. Sources reporting only significant results, unclear units, many ambiguous matches, or falling short of the main gate cannot enter the comparison. Record potential observational overlap with HERMES2, FinnGen, and deCODE. GO indicates data suitability. Formal numerical compatibility rules require a separate lock.

### Post-freeze exploratory analysis, observational–genetic compatibility (2026-12-05 19:55:30 CST, locked before results)

Locked rule SHA-256: `64d07d54e505559d66fcf6066a57287204a473abe459975d0098eb34c7d9953d`.

Translation of the embedded frozen record follows.

````markdown
# Observational–genetic effect compatibility: rules locked before results

This is a post-freeze exploratory analysis. Enter this file in the deviation log and record its SHA-256 before calculating any observational–genetic pair. The file remains locked thereafter. If a change is necessary, create a separate deviation entry with the reason and retain the original version.

## 1. Research question

For proteins testable against HERMES2 HF that also have an interpretable observational estimate in Shah 2024 (89 identified in the precheck), are the direction and magnitude of the frozen genetic effect compatible with the observed association between protein abundance and incident HF?

This is a descriptive comparison. None of the categories identifies a causal protein or establishes that a protein is a noncausal biomarker.

## 2. Fixed data

- Primary observational estimate. Use the fixed-effect meta-analysis in Shah 2024 Source Data, `Supplemental Figure 4`. ARIC V3 and V5 are combined and then meta-analyzed with HUNT 3. Use the HR and 95% CI per 1 SD higher protein abundance.
- Observational sensitivity analyses. Use HUNT 3 separately (the only cohort not contributing to HERMES2), ARIC V3, ARIC V5, and the random-effects meta-analysis.
- Genetic estimate. Use the frozen stage 1 Wald ratio with the lead cis-pQTL for HERMES2 HF. The historical rule describes this as the OR and 95% CI per 1 SD higher genetically predicted protein abundance. Do not use stage 2 multi-SNP estimates or FinnGen.
- Protein mapping. Use the preselected mapping in `protein_mapping.csv`. Do not reselect aptamers. Exclude C8B, FGA, and IL27.

## 3. Scale, for the Methods and limitations

Both estimates are per 1 SD. The observational SD comes from cohort-specific z scores of log2 RFU using a single measurement, which includes measurement error and within-person variation and may attenuate the estimate through regression dilution. The genetic SD follows inverse-normal rank transformation and represents lifelong exposure. The observational outcome is incident HF with an HR, whereas the genetic outcome is case–control HF with an OR, as described in the historical lock. HF was uncommon in these cohorts. Comparison on the log scale is approximate. Use the comparison to describe compatibility without formal difference testing or additional P values.

## 4. Observational association status

Use the adjusted P value supplied with the Shah primary estimate. Retain the authors' correction and name it in the Methods. An observational association is present at adjusted P < 0.05. Describe the remaining proteins without applying the classification below.

## 5. Compatibility categories

Apply the criteria only to proteins with an observational association, using the log scale. HR_obs is the observational point estimate. OR_gen is the genetic point estimate with 95% CI [L, U]. The observational direction is toward higher risk if HR_obs > 1 and protective if HR_obs < 1.

| Category | Criterion | Interpretation |
|---|---|---|
| A, magnitude incompatible | The genetic 95% CI excludes HR_obs, and OR_gen does not exceed HR_obs in the observed direction. U < HR_obs for higher risk, or L > HR_obs for protection. | The genetic estimate does not support an effect as large as the observed association. |
| A′, opposite direction | Meets A, and the genetic 95% CI excludes 1 in the direction opposite to the observational association. | Flag separately. |
| B, uncertain | The genetic 95% CI includes both HR_obs and 1. | The current genetic data cannot distinguish between them. |
| C, direction and magnitude compatible | The genetic 95% CI includes HR_obs and excludes 1, with the same direction as the observed association. | The genetic evidence is compatible with the observed association. |
| C+, exceeds the observed association | The genetic CI excludes 1 in the same direction. OR_gen exceeds HR_obs in the observed direction, and the CI excludes HR_obs. | Include in C and flag separately. |
| D, untestable | Any of the 117 proteins outside the 89 testable pairs. | Count by reason. |

Strict sensitivity rule. Change A to require the genetic 95% CI to exclude the endpoint of the observational 95% CI closest to 1. This excludes even the smallest effect supported by the observational interval. Report the primary and strict results side by side.

## 6. Required reporting

- Category counts with denominators of 89 pairable proteins, the proteins with an observational association, and all 117 proteins.
- A transition table for the four observational sensitivity analyses.
- The HR_obs, OR_gen, their CIs, and the category for each protein in a supplemental table.
- For proteins with existing stage 2 colocalization results, show the frozen category alongside the comparison. Do not use it in classification.
- Note in the limitations that ARIC and CHS contributed to HERMES2. The HUNT 3 sensitivity analysis addresses this overlap issue.

## 7. Prespecified figure

Add a main figure with log HR_obs on the horizontal axis and log OR_gen on the vertical axis. Draw both 95% CIs, the y = x line, and the null reference lines for OR = 1 and HR = 1. Use separate colors for A, B, and C. Count D only in the legend/caption. Label only APOH, MST1, and A′ proteins. Do not select labels based on which results look favorable.

## 8. Restrictions

- Do not change the HR_obs source, P-value threshold, or category criteria after seeing results.
- Do not add HFpEF, HFrEF, LV mass, or other outcomes.
- Do not rerun MR or replace the genetic instruments.
- If a protein's observational data have a problem, such as an error in the source table, exclude it only under the fixed rule in Section 2 and record each exclusion.
````

#### Implementation before results

The Shah meta-analysis used Bonferroni to define association discoveries (see its Methods). Group on source column fe.pval.bfAdj with P<0.05. Use the same rule with adjPValueBonf for each of the three single cohorts and me.pval.bfAdj for random effects. Retain “observational threshold not met” as a transition state. Use the same 89 proteins and preselected SeqIds in all four comparisons. Keep frozen genetic 95% CIs, compare on the log scale, and include endpoints.

The strict version changes the A magnitude gate only. The observational CI endpoint closest to 1 must still be on the observational HR side. Original A pairs failing the stricter criterion are labeled “strict A not met” and retained as separately indeterminate. Count A′ with A and C+ with C, preserving flags. Count strict A′ only when the pair still meets strict A. Do not classify proteins failing the observational gate. Plot those as gray background points and retain the prespecified APOH, MST1, and primary A′ labels.

Record the 28 D rows in mutually exclusive order. First record frozen HERMES2 harmonization failures. Then record testable HERMES2 results lacking a matched observational probe or resolved target, among other reasons. Show stage 2 frozen HERMES2 assay-level colocalization category alongside these results, retaining frozen BH and tiers.

### C3 archival deviation for the supplemental tissue-expression instrument set (2026-12-06, Asia/Shanghai)

Locked checklist C3 originally called for separate outcome MR for the supplemental set with GTEx liver eQTL instruments only and output `mr_eqtl_supplement.csv`. Assignment and instruments for APOC4, LIPC, MASP2, ORM2, and PROZ were archived. C1 implementation covered only the 117 primary proteins, and no traceable outcome MR outputs for the five genes were found in the frozen archive. As confirmed by the user, report pool assignment and instruments only. The genes were not analyzed further and do not count as negatives. This retrospective entry was added during supplement preparation and preserves the original protocol, primary testing family, and frozen values. [Locked checklist C3](../work/locked.txt) · [eQTL instrument record](iv_eqtl_fallback.csv) · [C1 run log](run_log.md)

### External observational prechecks (2026-12-06, Asia/Shanghai)

- **Renal-adjustment coverage, NO-GO.** Njoroge S18 and S21 provide the same 128 S9 Bonferroni-significant probes, each with exact SeqId coverage of 7/25 in the fixed set. The review covered availability, probe identity and units. No change in effects after adjustment was evaluated. [Precheck and source rows](../archive/external_observational_prechecks/precheck_A_renal_adjustment.md)
- **Orthogonal assays.** Shah Supplementary Figure 6 reports a SomaScan–Olink Pearson r of 0.26 for APOF and 0.62 for ITIH3. The manuscript Results uses ITIH3 as the example. The reported correlations and classification were carried forward. [Precheck and probe crosswalk](../archive/external_observational_prechecks/precheck_B_orthogonal_assays.md)

The [external comparison rules](external_cohort_rules.md) were locked on 2026-12-06 at 23:36:37 Asia/Shanghai. See the [external cohort report](../results/external_cohort_report.md) and [Table S27](../results/Table_S27.csv) for the results and matched source rows.
