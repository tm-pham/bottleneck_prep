# ------------------------------------------------------------------------------
# test_threshold_modes.R
#
# Checks the two ways of saying "not detected in the recipient":
#   flat T (default)  counts with k/n < T are zeroed, fit_bb(T = T)
#   floor (option)    counts below recipient_k_min are zeroed, fit_bb() reads
#                     the per-site limit from dat$k_min_R
#
#   1. k_min = ceiling(T * n) reproduces the flat-T likelihood exactly
#      (site_loglik, block_loglik, site_loglik_exp, fit_bb), so nothing that
#      used T changes.
#   2. Misuse is refused: T and k_min together, counts not zeroed at k_min_R.
#   3. as_bb_input(censor = "floor") on the synthetic pipeline output.
#   4. A small simulation with overdispersed sequencing error, to show what the
#      choice does to Nb (reported, with a loose check on the floor fit).
#
# Run from R/:  Rscript test_threshold_modes.R
# estimate.R location: env var ESTIMATE_R, else the default path below.
# ------------------------------------------------------------------------------
estimate_r <- Sys.getenv("ESTIMATE_R",
  "/Users/tm-pham/academia/UoU/EvoEpidemiology/TB_transmission_bottleneck/code/simulation/R/estimate.R")
source(estimate_r)
source(file.path(dirname(estimate_r), "estimate_expansion.R"))
source("as_bb_input.R")
source("calibrate_floor.R")

n_fail <- 0
ok <- function(label, cond) {
  if (isTRUE(cond)) cat("ok   ", label, "\n") else { cat("FAIL ", label, "\n"); n_fail <<- n_fail + 1 }
}
set.seed(7)

# ---- 1. k_min = ceiling(T n) is the flat threshold ---------------------------
S    <- 60
nu_D <- runif(S, 0.05, 0.6)
n    <- sample(30:900, S, replace = TRUE)
k    <- rbinom(S, n, sample(c(0, 0.1, 0.3, 1), S, replace = TRUE))
T    <- 0.02
k[k / n < T] <- 0L
km   <- ceiling(T * n)
cl   <- sample(1:12, S, replace = TRUE)

same <- function(a, b) isTRUE(all.equal(a, b, tolerance = 0))
for (Nb in c(1, 3, 10, 40)) {
  ok(sprintf("site_loglik:  T = 2%% and k_min = ceiling(T n) identical at Nb = %d", Nb),
     same(site_loglik(nu_D, k, n, Nb, T = T), site_loglik(nu_D, k, n, Nb, k_min = km)))
  ok(sprintf("block_loglik: identical at Nb = %d", Nb),
     same(block_loglik(nu_D, k, n, cl, Nb, T = T), block_loglik(nu_D, k, n, cl, Nb, k_min = km)))
  ok(sprintf("site_loglik_exp (alpha = 2): identical at Nb = %d", Nb),
     same(site_loglik_exp(nu_D, k, n, Nb, alpha = 2, T = T),
          site_loglik_exp(nu_D, k, n, Nb, alpha = 2, k_min = km)))
}

dat <- data.frame(pair = rep(c("A", "B", "C"), each = S / 3), nu_D = nu_D, k_R = k, n_R = n,
                  clone = cl)
grid <- c(1:10, 20, 50)
f_T  <- fit_bb(dat, T = T, nb_grid = grid)
f_k  <- fit_bb(transform(dat, k_min_R = km), nb_grid = grid)
ok("fit_bb: k_min_R column gives the same surface as T", same(f_T$ll, f_k$ll))
ok("fit_bb (blocks): same surface",
   same(fit_bb(dat, T = T, nb_grid = grid, blocks = TRUE)$ll,
        fit_bb(transform(dat, k_min_R = km), nb_grid = grid, blocks = TRUE)$ll))
ok("fit_bb_exp: same surface",
   same(fit_bb_exp(dat, alpha = 2, T = T, nb_grid = grid)$ll,
        fit_bb_exp(transform(dat, k_min_R = km), alpha = 2, nb_grid = grid)$ll))

# ---- 2. misuse ---------------------------------------------------------------
err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
ok("T and k_min together is an error", err(site_loglik(nu_D, k, n, 3, T = T, k_min = km)))
ok("fit_bb: k_min_R column plus T is an error",
   err(fit_bb(transform(dat, k_min_R = km), T = T, nb_grid = grid)))
bad <- transform(dat, k_min_R = km + 50L)     # counts that should have been zeroed
ok("fit_bb: counts below k_min_R that were not zeroed is an error",
   err(fit_bb(bad, nb_grid = grid)))
ok("k_min above depth censors everything (site carries no information)",
   all(abs(site_loglik(0.3, 0L, 40L, 7, k_min = 100L)) < 1e-12))

# ---- 3. as_bb_input on the synthetic pipeline output -------------------------
res <- "../tests/results"
if (file.exists(file.path(res, "bb_sites.tsv")) &&
    file.exists(file.path(res, "minor_hist.tsv"))) {
  sites <- read_bb_sites(file.path(res, "bb_sites.tsv"))
  fl    <- calibrate_floor(read_minor_hist(file.path(res, "minor_hist.tsv")))
  flat  <- as_bb_input(call_sites(sites, 0.02), T = 0.01, min_donor_af = 0.01)
  cal   <- call_sites(sites, fl)
  flr   <- as_bb_input(cal, censor = "floor", min_donor_af = 0.01)
  s10k  <- function(d) d[d$pair == "P1" & d$pos == 10000, ]
  ok("default (flat) mode: no k_min_R column", is.null(flat$k_min_R))
  ok("floor mode: k_min_R written", !is.null(flr$k_min_R) && all(flr$k_min_R >= 3))
  ok("site 10000 (lost in recipient, 1 error read): flat T = 1% keeps it as k_R = 1",
     s10k(flat)$k_R == 1)
  ok("site 10000: floor mode records it as not detected (k_R = 0)", s10k(flr)$k_R == 0)
  ok("floor mode: no recipient count left between 1 and k_min_R - 1",
     !any(flr$k_R > 0 & flr$k_R < flr$k_min_R))
  ok("floor mode needs call_sites() with a floor first", err(as_bb_input(sites, censor = "floor",
                                                             require_donor_call = FALSE)))
  ok("floor mode refuses a T", err(as_bb_input(cal, censor = "floor", T = 0.01)))
  ok("fit_bb runs on floor-mode input", is.matrix(fit_bb(flr, nb_grid = grid)$ll))
} else {
  cat("skip  synthetic pipeline checks (run the test profile first)\n")
}

# ---- 4. what the choice does to Nb, with overdispersed error -----------------
# Truth Nb = 5. Sequencing error per sample: mean 0.2% minor reads, varying
# between positions (beta-binomial, phi = 500), i.e. noisier than the
# estimator's built-in eps = 1e-3 assumes. Recipient depth 50-1000x.
mu <- 0.002; phi <- 500; a <- mu * phi; b <- (1 - mu) * phi
alpha_fp <- 1 / 4.2e6
Nb <- 5; P <- 40; S <- 15
sim <- do.call(rbind, lapply(seq_len(P), function(p) {
  nu_D <- runif(S, 0.05, 0.5)
  nR   <- sample(50:1000, S, replace = TRUE)
  nu_R <- rbinom(S, Nb, nu_D) / Nb
  err_k <- rbinom(S, nR, rbeta(S, a, b))                 # error reads at this site
  kR <- ifelse(nu_R == 0, err_k, ifelse(nu_R == 1, nR - err_k, rbinom(S, nR, nu_R)))
  data.frame(pair = paste0("p", p), nu_D = nu_D, k_raw = kR, n_R = nR)
}))
kmin_tab <- vapply(1:1000, function(d) floor_at_depth(d, a, b, alpha_fp)[["k"]], numeric(1))
sim$k_min_R <- pmax(kmin_tab[sim$n_R], 3)

nb_hat <- function(f) f$nb_grid[which.max(colSums(f$ll))]
grid <- c(1:25, seq(30, 100, 10), 150, 200)
d_flat1 <- transform(sim, k_R = ifelse(k_raw / n_R < 0.01, 0L, k_raw))
d_flat3 <- transform(sim, k_R = ifelse(k_raw / n_R < 0.03, 0L, k_raw))
d_floor <- transform(sim, k_R = ifelse(k_raw < k_min_R, 0L, k_raw))
est <- c(flat_1pct = nb_hat(fit_bb(d_flat1[, c("pair", "nu_D", "k_R", "n_R")], T = 0.01, nb_grid = grid)),
         flat_3pct = nb_hat(fit_bb(d_flat3[, c("pair", "nu_D", "k_R", "n_R")], T = 0.03, nb_grid = grid)),
         floor     = nb_hat(fit_bb(d_floor[, c("pair", "nu_D", "k_R", "n_R", "k_min_R")], nb_grid = grid)))
cat(sprintf("      Nb_hat with truth 5 (%d pairs x %d sites): flat 1%% = %d, flat 3%% = %d, floor = %d\n",
            P, S, est[1], est[2], est[3]))
ok("floor mode recovers Nb = 5 within 3..8", est[["floor"]] >= 3 && est[["floor"]] <= 8)

cat(if (n_fail) sprintf("\n%d FAILED\n", n_fail) else "\nall passed\n")
if (n_fail) quit(status = 1)
