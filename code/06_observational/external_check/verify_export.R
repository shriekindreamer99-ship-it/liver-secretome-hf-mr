args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
tab <- read.csv(args[1], check.names = FALSE, na.strings = "")
bool <- function(x) x %in% c("True", "TRUE")
matched <- bool(tab$njoroge_s9_matched)
stopifnot(nrow(tab) == 25L, sum(matched) == 21L, !anyDuplicated(tab$shah_seqid))
for (model in c("njoroge_s9","chs_s8","ages_rs_s8")) {
  cols <- function(x) tab[[paste0(model, "_", x)]]
  have <- bool(cols("matched"))
  stopifnot(sum(have) == 21L, all(is.na(cols("hr")[!have])))
  beta <- cols("beta")[have]
  se <- cols("se")[have]
  x <- exp(cbind(beta, beta - qnorm(0.975)*se, beta + qnorm(0.975)*se))
  y <- cbind(cols("hr")[have], cols("ci_low")[have], cols("ci_high")[have])
  stopifnot(max(abs(x - y)) < 1e-14)
  ci_excludes <- x[,2] > 1 | x[,3] < 1
  stopifnot(all(ci_excludes == !bool(cols("ci_includes_1")[have])))
  direction <- sign(x[,1]-1) == sign(tab$shah_hr[have]-1)
  stopifnot(all(direction))
  cat(model, sum(direction), "direction consistent;", sum(direction & ci_excludes), "with CI excluding 1\n")
}
t <- tab[matched,]
positive <- t$njoroge_s9_hr > 1
a <- ifelse(positive, t$hermes2_ci_high < t$njoroge_s9_hr, t$hermes2_ci_low > t$njoroge_s9_hr)
strict <- ifelse(positive, t$njoroge_s9_ci_low > 1 & t$hermes2_ci_high < t$njoroge_s9_ci_low,
                t$njoroge_s9_ci_high < 1 & t$hermes2_ci_low > t$njoroge_s9_ci_high)
inside <- t$hermes2_ci_low <= t$njoroge_s9_hr & t$njoroge_s9_hr <= t$hermes2_ci_high
stopifnot(identical(a, t$external_class %in% c("A","A′")),
          identical(strict, bool(t$strict_a)),
          all(inside == (t$external_class == "B")),
          sum(a) == 18L, sum(strict) == 8L)
cat("Independent R check of all exported HRs, CIs and category boundaries passed.\n")
attenuated <- abs(t$njoroge_s9_hr - 1) < abs(t$shah_hr - 1)
stopifnot(sum(attenuated) == 20L)
cat(sprintf("Key counts: %d/%d matched, %d/%d A, %d/%d strict A, %d/%d closer to 1.\n",
            nrow(t), nrow(tab), sum(a), nrow(t), sum(strict), nrow(t), sum(attenuated), nrow(t)))
