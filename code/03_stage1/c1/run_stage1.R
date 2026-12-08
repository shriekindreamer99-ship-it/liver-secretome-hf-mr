root <- "outputs"
stopifnot(as.character(packageVersion("TwoSampleMR")) == "0.7.4")
leads <- read.csv(file.path(root, "c1_stage1_leads.csv"), check.names = FALSE)
harm <- read.csv(file.path(root, "c1_stage1_harmonization.csv"), check.names = FALSE,
                 na.strings = c("", "NA"))
stopifnot(nrow(leads) == 117L, !anyDuplicated(leads$gene), nrow(harm) == 351L)

fit <- function(endpoint, correct_bh) {
  x <- harm[harm$outcome == endpoint, ]
  x <- x[match(leads$gene, x$gene), ]
  stopifnot(identical(x$gene, leads$gene), identical(x$lead_snp, leads$lead_snp))
  keep <- which(x$harmonization == "retained")
  beta <- se <- p <- rep(NA_real_, nrow(x))
  for (i in keep) {
    result <- TwoSampleMR::mr_wald_ratio(x$exposure_beta[i], x$beta_outcome_aligned[i],
                                        x$exposure_se_reported[i], x$se_outcome[i], list())
    beta[i] <- result$b
    se[i] <- result$se
    p[i] <- result$pval
  }
  adjust <- rep(NA_real_, nrow(x))
  if (correct_bh) {
    adjust[keep] <- p.adjust(p[keep], method = "BH", n = 117L)
  }
  data.frame(gene = x$gene, harmonization = x$harmonization, beta = beta, se = se,
             ci_low = beta - qnorm(0.975)*se, ci_high = beta + qnorm(0.975)*se,
             p = p, fdr = adjust, stringsAsFactors = FALSE)
}

lv <- fit("lv_mass", TRUE)
hf <- fit("hermes", TRUE)
fg <- fit("finngen", FALSE)
lv_hit <- !is.na(lv$fdr) & lv$fdr < 0.05
hf_hit <- !is.na(hf$fdr) & hf$fdr < 0.05
both_hf <- !is.na(hf$beta) & !is.na(fg$beta)
same_sign <- inside <- rep(NA, nrow(leads))
same_sign[both_hf] <- (hf$beta[both_hf] * fg$beta[both_hf]) > 0
inside[both_hf] <- fg$beta[both_hf] >= hf$ci_low[both_hf] & fg$beta[both_hf] <= hf$ci_high[both_hf]
consistent <- rep("not_evaluable", nrow(leads))
consistent[both_hf] <- ifelse(same_sign[both_hf] & inside[both_hf], "consistent", "discordant")

prefix <- function(fit, label) {
  y <- fit[setdiff(names(fit), "gene")]
  setNames(y, paste0(label, "_", names(y)))
}

main <- cbind(leads, prefix(lv, "lv_mass"), prefix(hf, "hermes"),
              lv_mass_fdr_lt_0_05 = lv_hit, hermes_fdr_lt_0_05 = hf_hit,
              lv_mass_bonferroni_lt_0_05 = ifelse(is.na(lv$p), NA, lv$p < 0.05/117),
              hermes_bonferroni_lt_0_05 = ifelse(is.na(hf$p), NA, hf$p < 0.05/117),
              hf_finngen_consistency = consistent)
hf_sens <- data.frame(leads[c("gene", "ensembl_id", "platform", "assay", "lead_snp")],
                      prefix(hf, "hermes"), prefix(fg[setdiff(names(fg), "fdr")], "finngen"),
                      hermes_fdr_lt_0_05 = hf_hit, same_sign = same_sign,
                      finngen_in_hermes_95_ci = inside, consistency = consistent)
anchor <- leads$stage2_anchor == "yes"
admitted <- lv_hit | hf_hit | anchor
stage2 <- data.frame(leads[c("gene", "ensembl_id", "platform", "assay", "lead_snp")],
                     lv_mass_fdr = lv$fdr, hermes_fdr = hf$fdr, lv_mass_fdr_lt_0_05 = lv_hit,
                     hermes_fdr_lt_0_05 = hf_hit, anchor = anchor,
                     hf_finngen_consistency = consistent)
stage2 <- stage2[admitted, ]
write.csv(main, file.path(root, "mr_main_results.csv"), row.names = FALSE, na = "")
write.csv(hf_sens, file.path(root, "mr_hf_nonUKB.csv"), row.names = FALSE, na = "")
write.csv(stage2, file.path(root, "c1_stage2_entry.csv"), row.names = FALSE, na = "")
cat("Estimates", sum(!is.na(lv$p)), sum(!is.na(hf$p)), sum(!is.na(fg$p)),
    "FDR hits", sum(lv_hit), sum(hf_hit), "entered stage 2", nrow(stage2), "\n")
