# ------------------------------------------------------------------------------
# calibrate_floor.R
#
# Decides which sites are variants, now that the pipeline runs no variant
# caller. A minor allele is called when its read count is too large to be
# sequencing or mapping error, and "too large" is calibrated per sample from
# that sample's own error process.
#
# Almost every position in an Mtb genome is monomorphic within a host (a few
# hundred iSNVs in 4.4 Mb), so the minor-allele counts across all unmasked
# positions (minor_hist.tsv from the pipeline) are dominated by error. The
# distribution itself is raw: it holds real iSNVs too. Step 1 below is where
# error claim is actually made, by truncating them out of the fit.
#
#   1. Fit a beta-binomial to the minor-allele count k at depth n, per sample
#      and depth stratum. Overdispersion matters: some positions are more
#      error-prone than others, and a plain binomial underestimates the tail.
#      The fit is truncated at k <= max(af_cap * n, trunc_min), so the few
#      hundred real iSNVs and fixed differences do not inflate it.
#   2. Fix a false-positive budget BEFORE looking at any estimate:
#      fp_per_sample, the expected number of truly monomorphic positions that
#      get called anyway, per sample, genome-wide. Per position that is
#      alpha = fp_per_sample / (unmasked positions in the sample).
#   3. For each depth n, k_min(n) = smallest k with P(K >= k | n) <= alpha
#      under the fitted model, but never below min_alt reads or min_af of
#      depth (keep these at or above the pipeline's pre-filter, otherwise sites
#      the floor would call are missing from bb_sites.tsv). The floor as a
#      frequency is k_min(n) / n, so it falls as depth rises.
#
# Usage:
#   source("as_bb_input.R"); source("calibrate_floor.R")
#   sites <- read_bb_sites("../results/bb_sites.tsv")
#   hist  <- read_minor_hist("../results/minor_hist.tsv")
#   fl    <- calibrate_floor(hist, fp_per_sample = 1)
#   fl$summary                       # floor per sample at its median depth
#   error_fit_check(fl, hist, "SRR7276668")   # observed vs fitted error counts
#   sites <- call_sites(sites, fl)   # adds called_in_donor / called_in_recipient
#
#   sites_flat <- call_sites(sites, 0.05)    # a flat 5% floor, for comparison
# ------------------------------------------------------------------------------

read_minor_hist <- function(path) {
  h <- read.delim(path, sep = "\t", stringsAsFactors = FALSE)
  h$depth <- as.integer(h$depth)
  h$minor <- as.integer(h$minor)
  h$n_positions <- as.numeric(h$n_positions)
  h[h$depth > 0, ]
}

# Deprecated 2026-12-04: the file was error_hist.tsv and this was
# read_error_hist(). Renamed because the pipeline makes no error judgement:
# the distribution holds real iSNVs too, and only fit_error_stratum() separates
# them. Kept so older scripts keep working.
read_error_hist <- function(path) {
  warning("read_error_hist() is deprecated; use read_minor_hist()", call. = FALSE)
  read_minor_hist(path)
}

# log P(K = k | n) under a beta-binomial with shape parameters a, b.
ldbetabinom <- function(k, n, a, b) {
  lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b)
}

# Truncated beta-binomial MLE for one sample x depth stratum.
# h: data.frame(depth, minor, n_positions). Parameterised by the mean
# mu = a / (a + b) and precision phi = a + b; overdispersion rho = 1 / (phi + 1).
fit_error_stratum <- function(h, af_cap = 0.02, trunc_min = 4) {
  K <- pmax(floor(af_cap * h$depth), trunc_min)
  h <- h[h$minor <= K, ]
  n_all <- sum(h$n_positions)
  W <- rowsum(h$n_positions, h$depth)            # positions per depth, for Z(n)
  un <- as.numeric(rownames(W)); W <- W[, 1]
  Ku <- pmin(pmax(floor(af_cap * un), trunc_min), un)
  nn <- rep(un, Ku + 1); jj <- sequence(Ku + 1) - 1

  negll <- function(theta) {
    mu <- plogis(theta[1]); phi <- exp(theta[2])
    a <- mu * phi; b <- (1 - mu) * phi
    lz <- log(rowsum(exp(ldbetabinom(jj, nn, a, b)), nn)[, 1])
    -(sum(h$n_positions * ldbetabinom(h$minor, h$depth, a, b)) - sum(W * lz))
  }
  mu0 <- min(max(sum(h$n_positions * h$minor) / sum(h$n_positions * h$depth), 1e-7), 0.1)
  opt <- optim(c(qlogis(mu0), log(1e3)), negll, method = "L-BFGS-B",
               lower = c(qlogis(1e-9), log(0.5)), upper = c(qlogis(0.2), log(1e8)))
  mu <- plogis(opt$par[1]); phi <- exp(opt$par[2])
  data.frame(n_positions = n_all, mu = mu, phi = phi, rho = 1 / (phi + 1),
             a = mu * phi, b = (1 - mu) * phi, converged = opt$convergence == 0)
}

# Smallest k with P(K >= k | n) <= alpha, and that tail probability.
floor_at_depth <- function(n, a, b, alpha) {
  jmax <- min(n, max(50, ceiling(0.2 * n)))
  repeat {
    tail <- 1 - cumsum(exp(ldbetabinom(0:jmax, n, a, b)))   # P(K > j) = P(K >= j + 1)
    hit <- which(tail <= alpha)
    if (length(hit) || jmax == n) break
    jmax <- n
  }
  if (!length(hit)) return(c(k = n + 1, p = 0))
  k <- hit[1]                                    # tail[k] = P(K >= k), k = j + 1
  c(k = k, p = max(tail[k], 0))
}

# Depth strata: weighted quantiles of the sample's depth distribution, so every
# stratum holds a similar number of positions. Returns the upper cut points.
depth_cuts <- function(depth, w, n_strata) {
  o <- order(depth); depth <- depth[o]; cw <- cumsum(w[o]) / sum(w)
  unique(depth[vapply(seq_len(n_strata - 1) / n_strata,
                      function(p) which(cw >= p)[1], integer(1))])
}

calibrate_floor <- function(hist,
                            fp_per_sample = 1,
                            n_strata      = 8,
                            af_cap        = 0.02,
                            trunc_min     = 4,
                            min_alt       = 3,
                            min_af        = 0.005,
                            samples       = NULL) {
  if (is.null(samples)) samples <- sort(unique(hist$sample_id))
  per_sample <- lapply(samples, function(s) {
    h <- hist[hist$sample_id == s, ]
    if (!nrow(h)) stop("sample not in minor-allele-depth distribution: ", s)
    n_tot <- sum(h$n_positions)
    alpha <- fp_per_sample / n_tot

    cuts <- depth_cuts(h$depth, h$n_positions, n_strata)
    stratum_of <- function(d) 1L + vapply(d, function(x) sum(x > cuts), integer(1))
    h$stratum <- stratum_of(h$depth)
    fits <- do.call(rbind, lapply(sort(unique(h$stratum)), function(st) {
      hs <- h[h$stratum == st, ]
      cbind(sample_id = s, stratum = st, depth_min = min(hs$depth), depth_max = max(hs$depth),
            fit_error_stratum(hs, af_cap, trunc_min))
    }))

    depths <- seq_len(max(h$depth))
    # The top stratum can be empty when the last cut is the deepest position;
    # depths there use the deepest fitted stratum.
    st <- pmin(stratum_of(depths), max(fits$stratum))
    fk <- t(vapply(seq_along(depths), function(i) {
      f <- fits[fits$stratum == st[i], ]
      floor_at_depth(depths[i], f$a, f$b, alpha)
    }, numeric(2)))
    k_model <- fk[, "k"]
    k_min <- pmax(k_model, min_alt, ceiling(min_af * depths - 1e-9))
    # tail probability at the floor actually used (larger k -> smaller tail)
    p_exceed <- ifelse(k_min == k_model, fk[, "p"], vapply(seq_along(depths), function(i) {
      f <- fits[fits$stratum == st[i], ]
      if (k_min[i] > depths[i]) return(0)
      max(1 - sum(exp(ldbetabinom(0:(k_min[i] - 1), depths[i], f$a, f$b))), 0)
    }, numeric(1)))
    table <- data.frame(sample_id = s, depth = depths, stratum = st,
                        k_model = k_model, k_min = k_min, f = k_min / depths,
                        p_exceed = p_exceed)

    # Diagnostics on the sample's own unmasked positions.
    m <- match(h$depth, table$depth)
    dw <- rowsum(h$n_positions, h$depth)
    med <- as.numeric(rownames(dw))[which(cumsum(dw[, 1]) >= n_tot / 2)[1]]
    summary <- data.frame(
      sample_id          = s,
      n_positions        = n_tot,
      median_depth       = med,
      k_min_at_median    = table$k_min[med],
      f_at_median        = table$f[med],
      expected_false     = sum(dw[, 1] * table$p_exceed[as.numeric(rownames(dw))]),
      observed_called    = sum(h$n_positions[h$minor >= table$k_min[m]]),
      frac_depths_clamped = mean(table$k_min[unique(h$depth)] > table$k_model[unique(h$depth)])
    )
    list(table = table, fits = fits, summary = summary)
  })
  structure(list(
    table    = do.call(rbind, lapply(per_sample, `[[`, "table")),
    fits     = do.call(rbind, lapply(per_sample, `[[`, "fits")),
    summary  = do.call(rbind, lapply(per_sample, `[[`, "summary")),
    settings = list(fp_per_sample = fp_per_sample, n_strata = n_strata, af_cap = af_cap,
                    trunc_min = trunc_min, min_alt = min_alt, min_af = min_af)
  ), class = "bb_floor")
}

print.bb_floor <- function(x, ...) {
  s <- x$settings
  cat(sprintf("Calling floor: %g expected false positions per sample, %d depth strata, never below %d reads or %.3g\n\n",
              s$fp_per_sample, s$n_strata, s$min_alt, s$min_af))
  out <- x$summary
  out$f_at_median <- round(out$f_at_median, 4)
  out$expected_false <- round(out$expected_false, 2)
  out$frac_depths_clamped <- round(out$frac_depths_clamped, 2)
  print(out, row.names = FALSE)
  invisible(x)
}

# Observed vs fitted number of positions by minor-allele count, for one sample.
# Up to the floor the two should agree; that is the model check the tail
# extrapolation rests on. Above it, the excess of observed over expected is
# the real within-host variation (plus artefacts the masks have not removed).
error_fit_check <- function(fl, hist, sample_id, k_max = 30) {
  h <- hist[hist$sample_id == sample_id, ]
  tb <- fl$table[fl$table$sample_id == sample_id, ]
  dw <- rowsum(h$n_positions, h$depth)
  dep <- as.numeric(rownames(dw))
  exp_k <- numeric(k_max + 1)
  for (i in seq_along(dep)) {
    f <- fl$fits[fl$fits$sample_id == sample_id & fl$fits$stratum == tb$stratum[dep[i]], ]
    j <- 0:min(k_max, dep[i])
    exp_k[j + 1] <- exp_k[j + 1] + dw[i, 1] * exp(ldbetabinom(j, dep[i], f$a, f$b))
  }
  obs_k <- vapply(0:k_max, function(k) sum(h$n_positions[h$minor == k]), numeric(1))
  data.frame(minor = 0:k_max, observed = obs_k, expected = round(exp_k, 2),
             positions_with_floor_here = vapply(0:k_max, function(k)
               sum(dw[tb$k_min[dep] == k, 1]), numeric(1)))
}

# Adds called_in_donor / called_in_recipient (and the floor used, k_min) to
# bb_sites. `floor` is either a calibrate_floor() result or a single flat
# frequency (e.g. 0.05). An allele is called in a host when it has at least
# k_min reads AND the rest of the reads also number at least k_min, i.e. the
# host is polymorphic at this site: a fixed difference is not a call.
# min_alt defaults to the pipeline's own pre-filter when the table records it
# (bb_pair_summary.tsv, attached by read_bb_sites), so the floor can never call
# sites the table could not contain. Falls back to 3 for older tables.
call_sites <- function(sites, floor, min_alt = NULL,
                       allow_below_prefilter = FALSE) {
  if (is.null(min_alt)) {
    p <- attr(sites, "bb_provenance")
    min_alt <- if (!is.null(p) && !is.null(p$prefilter_min_alt)) {
      as.numeric(p$prefilter_min_alt)
    } else 3
  }
  # The pre-filter has a frequency arm as well as a read-count arm, and only the
  # read-count arm is enforced above. A floor whose implied frequency sits below
  # prefilter_min_af calls sites the pipeline never wrote: at depth 1000 with a
  # 0.005 pre-filter, a donor variant of 3-4 reads is simply absent from the
  # table, so it goes missing rather than being counted as uncalled.
  eff_af <- if (is.numeric(floor)) floor else suppressWarnings(min(floor$table$f, na.rm = TRUE))
  if (is.finite(eff_af) && exists("check_prefilter"))
    check_prefilter(sites, eff_af, allow_below_prefilter)
  kmin_for <- function(sample_id, depth) {
    if (is.numeric(floor)) {
      return(ifelse(depth > 0, pmax(ceiling(floor * depth - 1e-9), min_alt), Inf))
    }
    tb <- floor$table
    k <- rep(NA_real_, length(depth))
    for (s in unique(sample_id)) {
      t <- tb[tb$sample_id == s, ]
      if (!nrow(t)) stop("no floor for sample ", s, "; was it in minor_hist.tsv?")
      w <- which(sample_id == s)
      d <- depth[w]
      inside <- d >= 1 & d <= nrow(t)
      k[w[inside]] <- t$k_min[d[inside]]
      # Beyond the deepest position seen in the histogram: hold the frequency
      # floor of the deepest stratum constant.
      beyond <- d > nrow(t)
      k[w[beyond]] <- ceiling(t$f[nrow(t)] * d[beyond] - 1e-9)
      k[w[d < 1]] <- Inf
    }
    k
  }
  sites$donor_k_min     <- kmin_for(sites$donor_sample_id, sites$donor_depth)
  sites$recipient_k_min <- kmin_for(sites$recipient_sample_id, sites$recipient_depth)
  sites$called_in_donor <- sites$donor_alt >= sites$donor_k_min &
    sites$donor_depth - sites$donor_alt >= sites$donor_k_min
  sites$called_in_recipient <- sites$recipient_alt >= sites$recipient_k_min &
    sites$recipient_depth - sites$recipient_alt >= sites$recipient_k_min
  sites
}
