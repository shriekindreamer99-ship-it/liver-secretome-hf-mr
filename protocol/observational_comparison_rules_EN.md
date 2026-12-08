English translation for reader convenience; the original dated record is authoritative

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
