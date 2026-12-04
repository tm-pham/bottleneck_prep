# ------------------------------------------------------------------------------
# test_calibrate_floor.R
#
# Checks for calibrate_floor.R on simulated minor-allele-depth distributions with known truth.
# Run from R/:  Rscript test_calibrate_floor.R
# ------------------------------------------------------------------------------
source("calibrate_floor.R")

n_fail <- 0
ok <- function(label, cond) {
  if (isTRUE(cond)) cat("ok   ", label, "\n") else { cat("FAIL ", label, "\n"); n_fail <<- n_fail + 1 }
}

set.seed(42)

# ---- beta-binomial helper ----------------------------------------------------
ok("beta-binomial pmf sums to 1",
   abs(sum(exp(ldbetabinom(0:300, 300, 0.8, 999))) - 1) < 1e-10)
ok("large phi approaches the binomial",
   abs(exp(ldbetabinom(3, 400, 1e-3 * 1e8, (1 - 1e-3) * 1e8)) - dbinom(3, 400, 1e-3)) < 1e-6)

# ---- simulated sample: error-only positions plus real iSNVs and fixed sites --
# Error model: minor count ~ BetaBinomial(n, mu = 8e-4, phi = 2000), depth
# varying around 300 the way real coverage does.
sim_sample <- function(id, n_pos = 4e5, mu = 8e-4, phi = 2000, n_real = 150, n_fixed = 1500,
                       mean_depth = 300) {
  depth <- pmax(rnbinom(n_pos, mu = mean_depth, size = 20), 1)
  p <- rbeta(n_pos, mu * phi, (1 - mu) * phi)
  minor <- rbinom(n_pos, depth, p)
  truth <- rep("error", n_pos)
  r <- sample(n_pos, n_real)                     # real iSNVs, 3-50% minor allele
  minor[r] <- rbinom(n_real, depth[r], runif(n_real, 0.03, 0.5)); truth[r] <- "real"
  fx <- sample(setdiff(seq_len(n_pos), r), n_fixed)   # fixed differences: ref residue is error
  truth[fx] <- "fixed"
  list(pos = data.frame(sample_id = id, depth = depth, minor = minor, truth = truth),
       hist = aggregate(n_positions ~ sample_id + depth + minor,
                        data = data.frame(sample_id = id, depth = depth, minor = minor,
                                          n_positions = 1), FUN = sum))
}

s1 <- sim_sample("S1")
s2 <- sim_sample("S2", mu = 2e-3, phi = 500, mean_depth = 150)    # noisier, shallower library
hist <- rbind(s1$hist, s2$hist)

t0 <- Sys.time()
fl <- calibrate_floor(hist, fp_per_sample = 1)
cat(sprintf("      (calibrate_floor on 2 x 4e5 positions: %.1f s)\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
print(fl)

f1 <- fl$fits[fl$fits$sample_id == "S1", ]
f2 <- fl$fits[fl$fits$sample_id == "S2", ]
ok("all strata converged", all(fl$fits$converged))
ok("S1: error rate recovered within 10% in every stratum", all(abs(f1$mu / 8e-4 - 1) < 0.10))
ok("S2: error rate recovered within 10% in every stratum", all(abs(f2$mu / 2e-3 - 1) < 0.10))
ok("S2 overdispersion recovered within a factor of 2 (phi = 500)",
   all(f2$phi > 250 & f2$phi < 1000))

sm <- fl$summary
ok("expected false positives within budget", all(sm$expected_false <= 1 + 1e-9))
ok("noisier library gets the higher frequency floor", sm$f_at_median[2] > sm$f_at_median[1])

# Error-only positions called: the budget is 1 expected per sample, so a handful at most.
false_called <- function(s) {
  tb <- fl$table[fl$table$sample_id == s$pos$sample_id[1], ]
  e <- s$pos[s$pos$truth != "real", ]
  sum(e$minor >= tb$k_min[e$depth])
}
fc <- c(false_called(s1), false_called(s2))
cat(sprintf("      error positions called: S1 %d, S2 %d\n", fc[1], fc[2]))
ok("error positions called stays near the budget (<= 5)", all(fc <= 5))

recall <- function(s) {
  tb <- fl$table[fl$table$sample_id == s$pos$sample_id[1], ]
  r <- s$pos[s$pos$truth == "real" & s$pos$minor / s$pos$depth >= 0.05, ]
  mean(r$minor >= tb$k_min[r$depth])
}
ok("S1: >= 95% of real iSNVs at >= 5% are called", recall(s1) >= 0.95)

# Within a stratum the floor can only rise with depth.
mono <- tapply(seq_len(nrow(fl$table)), paste(fl$table$sample_id, fl$table$stratum),
               function(i) all(diff(fl$table$k_min[i]) >= 0))
ok("k_min non-decreasing in depth within each stratum", all(mono))
ok("floor never below min_alt", all(fl$table$k_min >= 3))
ok("floor never below min_af", all(fl$table$k_min >= 0.005 * fl$table$depth - 1e-9))

# Truncation: the real iSNVs in the tail must not drag the error fit upwards.
fl_clean <- calibrate_floor(rbind(
  aggregate(n_positions ~ sample_id + depth + minor, FUN = sum,
            data = transform(s1$pos[s1$pos$truth != "real", ], n_positions = 1)[, c("sample_id", "depth", "minor", "n_positions")])),
  fp_per_sample = 1)
ok("real iSNVs barely move the floor (median k_min equal)",
   fl_clean$summary$k_min_at_median == sm$k_min_at_median[1])

chk <- error_fit_check(fl, hist, "S1", k_max = 10)
ok("fit check: observed vs expected agree at k = 0..2 (within 2%)",
   all(abs(chk$observed[1:3] / chk$expected[1:3] - 1) < 0.02))

# ---- call_sites ----------------------------------------------------------------
sites <- data.frame(
  pair_id = "P", donor_sample_id = "S1", recipient_sample_id = "S2",
  chrom = "c", pos = 1:6, ref = "A", alt = "G",
  donor_depth     = c(300, 300, 300, 300, 0,  5000),
  donor_alt       = c(150, 300,   1,  20, 0,  1000),
  recipient_depth = c(150, 150, 150, 150, 150, 150),
  recipient_alt   = c(  0, 150,  75,   2, 0,  0)
)
flat <- call_sites(sites, 0.05)
ok("flat: 50/50 site called in donor", flat$called_in_donor[1])
ok("flat: fixed alt is not a call", !flat$called_in_donor[2] && !flat$called_in_recipient[2])
ok("flat: 1 read in 300 not called", !flat$called_in_donor[3])
ok("flat: 20/300 (6.7%) called at a 5% floor", flat$called_in_donor[4])
ok("flat: zero depth never called", !flat$called_in_donor[5])
ok("flat: k_min = max(ceiling(f n), min_alt)", flat$donor_k_min[1] == 15 && flat$recipient_k_min[1] == 8)

cal <- call_sites(sites, fl)
k300 <- fl$table$k_min[fl$table$sample_id == "S1" & fl$table$depth == 300]
ok("calibrated: k_min looked up by sample and depth", cal$donor_k_min[1] == k300)
ok("calibrated: depth beyond the table uses the deepest frequency floor",
   is.finite(cal$donor_k_min[6]) && cal$donor_k_min[6] >= k300)
ok("calibrated: 20/300 called at S1's floor", cal$called_in_donor[4])
ok("calibrated: unknown sample is an error",
   inherits(try(call_sites(transform(sites, donor_sample_id = "nope"), fl), silent = TRUE), "try-error"))

cat(if (n_fail) sprintf("\n%d FAILED\n", n_fail) else "\nall passed\n")
if (n_fail) quit(status = 1)
