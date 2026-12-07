# Fit the community model and the single-species models in JAGS.
#
# Three chains, different starting values, different JAGS random-number generators.
# The community model can run its three chains at the same time. Each single-species
# model is small, so its three chains run one after another inside one JAGS call.

RNG_NAMES <- c(
  "base::Wichmann-Hill",
  "base::Marsaglia-Multicarry",
  "base::Super-Duper"
)
RNG_SEEDS <- c(11001L, 11002L, 11003L)

COMMUNITY_MONITOR <- c(
  "mu.a0", "mu.b0", "sd.a0", "sd.b0",
  "mu.a", "mu.b", "sd.a", "sd.b",
  "psi0", "p0"
)
SINGLE_MONITOR <- c("a0", "b0", "psi0", "p0")

community_inits <- function(n_chains, K, Kpsi, Kp, seed = 11L) {
  # seed 11 matches the starting-value draw I use for a full analysis.
  # Only the community intercepts are random. Spreads start at modest values
  # and species deviations start at zero so the first iterations stay finite.
  set.seed(seed)
  lapply(seq_len(n_chains), function(ch) {
    list(
      mu.a0 = rnorm(1, 0, 0.5),
      mu.b0 = rnorm(1, 0, 0.5),
      sd.a0 = 1,
      sd.b0 = 1,
      mu.a = rep(0, Kpsi),
      mu.b = rep(0, Kp),
      sd.a = rep(0.5, Kpsi),
      sd.b = rep(0.5, Kp),
      e.a0 = rep(0, K),
      e.b0 = rep(0, K),
      e.a = matrix(0, nrow = K, ncol = Kpsi),
      e.b = matrix(0, nrow = K, ncol = Kp),
      .RNG.name = RNG_NAMES[ch],
      .RNG.seed = RNG_SEEDS[ch]
    )
  })
}

single_species_inits <- function(species_index, n_chains, Kpsi, Kp) {
  lapply(seq_len(n_chains), function(ch) {
    list(
      a0 = 0,
      b0 = 0,
      a = rep(0, Kpsi),
      b = rep(0, Kp),
      .RNG.name = RNG_NAMES[((ch - 1L) %% 3L) + 1L],
      .RNG.seed = as.integer(21000L + species_index * 100L + ch)
    )
  })
}

run_jags <- function(model_file, data, inits, monitor,
                     n_adapt, n_burn, n_iter, n_thin,
                     parallel_chains = FALSE) {
  model_file <- normalizePath(model_file, mustWork = TRUE)
  n_chains <- length(inits)

  one_chain <- function(ch, model_file, data, inits, monitor,
                        n_adapt, n_burn, n_iter, n_thin) {
    jm <- rjags::jags.model(
      file = model_file,
      data = data,
      inits = inits[[ch]],
      n.chains = 1,
      n.adapt = n_adapt,
      quiet = TRUE
    )
    stats::update(jm, n.iter = n_burn)
    sm <- rjags::coda.samples(
      model = jm,
      variable.names = monitor,
      n.iter = n_iter,
      thin = n_thin
    )
    sm[[1]]
  }

  if (isTRUE(parallel_chains) && n_chains > 1L) {
    rscript <- Sys.which("Rscript")
    if (!nzchar(rscript)) rscript <- file.path(R.home("bin"), "Rscript")
    cl <- parallel::makePSOCKcluster(n_chains, rscript = rscript)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    ok <- parallel::clusterEvalQ(cl, {
      Sys.setenv(
        OPENBLAS_NUM_THREADS = "1",
        OMP_NUM_THREADS = "1",
        MKL_NUM_THREADS = "1"
      )
      suppressPackageStartupMessages({
        library(rjags)
        library(coda)
      })
      TRUE
    })
    if (!all(unlist(ok))) stop("A JAGS worker failed to load rjags.")
    samples <- parallel::clusterApply(
      cl,
      seq_len(n_chains),
      one_chain,
      model_file, data, inits, monitor, n_adapt, n_burn, n_iter, n_thin
    )
    return(coda::mcmc.list(samples))
  }

  samples <- lapply(
    seq_len(n_chains),
    one_chain,
    model_file, data, inits, monitor, n_adapt, n_burn, n_iter, n_thin
  )
  coda::mcmc.list(samples)
}

summarize_draws <- function(samples, params) {
  mat <- as.matrix(samples)
  missing <- setdiff(params, colnames(mat))
  if (length(missing)) {
    stop("Parameters not in the JAGS output: ", paste(missing, collapse = ", "))
  }
  sub <- samples[, params, drop = FALSE]
  gd <- coda::gelman.diag(sub, multivariate = FALSE, autoburnin = FALSE)
  rhat <- gd$psrf[, 1]
  names(rhat) <- rownames(gd$psrf)
  neff <- coda::effectiveSize(sub)
  rows <- lapply(params, function(p) {
    x <- mat[, p]
    qs <- stats::quantile(x, c(0.025, 0.5, 0.975), names = FALSE, na.rm = TRUE)
    data.frame(
      param = p,
      median = qs[2],
      lcl = qs[1],
      ucl = qs[3],
      p_positive = mean(x > 0),
      rhat = unname(rhat[[p]]),
      n_eff = unname(neff[[p]]),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
