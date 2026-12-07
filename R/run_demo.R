# Community occupancy demo.
#
# From the repository root:
#   Rscript R/run_demo.R
#
# The surveys are simulated in R/simulate_data.R. Edit the sampler settings
# in the block below. A full Holocentridae run used a much longer chain;
# those values are written next to the demo settings.

# ---- user settings ----------------------------------------------------------

# Demo length. Short enough to finish on a laptop.
# Samples kept per chain = floor(ITER / THIN).
ADAPT <- 1000L
BURN  <- 2000L
ITER  <- 4000L
THIN  <- 2L
N_CHAINS <- 3L

# Full Holocentridae runs used:
#   ADAPT = 1000, BURN = 5000, ITER = 10000, THIN = 10
#   (1000 kept draws per chain).
# If the largest R-hat was still above 1.05, I ran up to two extra rounds.
# Each extra round replaced the samples (it did not add them on) and used
# twice the iterations and twice the thinning:
#   round 1: ITER = 20000, THIN = 20
#   round 2: ITER = 40000, THIN = 40
# Starting values for those runs were drawn with set.seed(11).
# The three JAGS generators were Wichmann-Hill (seed 11001),
# Marsaglia-Multicarry (seed 11002), and Super-Duper (seed 11003).

N_SITES <- 250L
N_SPECIES <- 10L
SIM_SEED <- 2026L
INIT_SEED <- 11L
PARALLEL_CHAINS <- TRUE

# ---- paths ------------------------------------------------------------------

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
if (length(file_arg)) {
  ROOT <- dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
} else {
  ROOT <- normalizePath(getwd())
}
setwd(ROOT)

source(file.path(ROOT, "R", "simulate_data.R"))
source(file.path(ROOT, "R", "fit_models.R"))
source(file.path(ROOT, "R", "make_figures.R"))

say <- function(...) {
  cat(format(Sys.time(), "%H:%M:%S"), paste0(..., collapse = ""), "\n", sep = " ")
  flush.console()
}

write_csv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  num <- vapply(df, is.double, logical(1))
  if (any(num)) {
    df[num] <- lapply(df[num], function(x) round(x, 6))
  }
  write.csv(df, path, row.names = FALSE)
  invisible(path)
}

if (!requireNamespace("rjags", quietly = TRUE)) {
  stop("Install JAGS, then install the R package rjags.", call. = FALSE)
}
if (!requireNamespace("coda", quietly = TRUE)) {
  stop("Install the R package coda.", call. = FALSE)
}
suppressPackageStartupMessages({
  library(rjags)
  library(coda)
})

say("JAGS ", as.character(rjags::jags.version()),
    " | rjags ", as.character(packageVersion("rjags")),
    " | R ", paste(R.version$major, R.version$minor, sep = "."))

assert_likelihood_algebra()
say("Two-survey likelihood matches the binomial probability.")

t_all <- Sys.time()
say("Simulating ", N_SITES, " sites and ", N_SPECIES, " species, seed ", SIM_SEED, ".")
sim <- simulate_community(n_sites = N_SITES, n_species = N_SPECIES, seed = SIM_SEED)

missed <- sim$species$species[sim$species$n_sites_detected < 1L]
if (length(missed)) {
  stop(
    "These species were never detected: ", paste(missed, collapse = ", "),
    ". Change SIM_SEED, or raise their occupancy in R/simulate_data.R.",
    call. = FALSE
  )
}

write_csv(sim$sites, file.path(ROOT, "data", "sites.csv"))
write_csv(sim$detections, file.path(ROOT, "data", "detections.csv"))
write_csv(sim$species, file.path(ROOT, "data", "species_truth.csv"))
write_csv(sim$community, file.path(ROOT, "data", "community_truth.csv"))

say("Sites with at least one detection:")
for (i in seq_len(nrow(sim$species))) {
  sp <- sim$species[i, ]
  say("  ", sp$species, " ", sp$group,
      "  psi ", sprintf("%.3f", sp$true_psi0),
      "  p ", sprintf("%.3f", sp$true_p0),
      "  sites ", sp$n_sites_detected,
      "  detections ", sp$n_detections)
}

model_community <- file.path(ROOT, "models", "community_occupancy.jags")
model_single <- file.path(ROOT, "models", "single_species_occupancy.jags")

inits_comm <- community_inits(
  n_chains = N_CHAINS,
  K = sim$jags$K,
  Kpsi = sim$jags$Kpsi,
  Kp = sim$jags$Kp,
  seed = INIT_SEED
)
for (ch in seq_len(N_CHAINS)) {
  say("Chain ", ch, " start: mu.a0 ", sprintf("%.4f", inits_comm[[ch]]$mu.a0),
      ", mu.b0 ", sprintf("%.4f", inits_comm[[ch]]$mu.b0),
      ", ", inits_comm[[ch]]$.RNG.name, " seed ", inits_comm[[ch]]$.RNG.seed)
}

say("Fitting the community model (3 chains).")
t_fit <- Sys.time()
fit_comm <- run_jags(
  model_file = model_community,
  data = sim$jags,
  inits = inits_comm,
  monitor = COMMUNITY_MONITOR,
  n_adapt = ADAPT,
  n_burn = BURN,
  n_iter = ITER,
  n_thin = THIN,
  parallel_chains = PARALLEL_CHAINS
)
say("Community model finished in ",
    sprintf("%.1f", as.numeric(difftime(Sys.time(), t_fit, units = "mins"))),
    " min.")

say("Fitting single-species models.")
t_single <- Sys.time()
fit_single <- vector("list", sim$n_species)
for (k in seq_len(sim$n_species)) {
  say("  ", sim$species$species[k], " (", k, " of ", sim$n_species, ")")
  data_k <- list(
    y = as.integer(sim$jags$y[, k]),
    ones = rep(1L, sim$jags$N),
    N = sim$jags$N,
    X = sim$jags$X,
    W = sim$jags$W,
    Kpsi = sim$jags$Kpsi,
    Kp = sim$jags$Kp
  )
  fit_single[[k]] <- run_jags(
    model_file = model_single,
    data = data_k,
    inits = single_species_inits(k, N_CHAINS, sim$jags$Kpsi, sim$jags$Kp),
    monitor = SINGLE_MONITOR,
    n_adapt = ADAPT,
    n_burn = BURN,
    n_iter = ITER,
    n_thin = THIN,
    parallel_chains = FALSE
  )
}
say("Single-species models finished in ",
    sprintf("%.1f", as.numeric(difftime(Sys.time(), t_single, units = "mins"))),
    " min.")

dir.create(file.path(ROOT, "output", "mcmc"), recursive = TRUE, showWarnings = FALSE)
saveRDS(fit_comm, file.path(ROOT, "output", "mcmc", "community.rds"))
saveRDS(fit_single, file.path(ROOT, "output", "mcmc", "single.rds"))
saveRDS(sim, file.path(ROOT, "output", "mcmc", "simulation.rds"))

# ---- summaries --------------------------------------------------------------

psi_params <- sprintf("psi0[%d]", seq_len(sim$n_species))
p_params <- sprintf("p0[%d]", seq_len(sim$n_species))
occ_params <- sprintf("mu.a[%d]", seq_along(sim$occ_covariates))
det_params <- sprintf("mu.b[%d]", seq_along(sim$det_covariates))
sd_occ_params <- sprintf("sd.a[%d]", seq_along(sim$occ_covariates))
sd_det_params <- sprintf("sd.b[%d]", seq_along(sim$det_covariates))

sum_comm <- summarize_draws(
  fit_comm,
  c("mu.a0", "mu.b0", "sd.a0", "sd.b0", occ_params, det_params,
    sd_occ_params, sd_det_params, psi_params, p_params)
)

psi_comm <- sum_comm[match(psi_params, sum_comm$param), ]
p_comm <- sum_comm[match(p_params, sum_comm$param), ]

single_rows <- lapply(seq_len(sim$n_species), function(k) {
  summarize_draws(fit_single[[k]], c("psi0", "p0", "a0", "b0"))
})
psi_single <- do.call(rbind, lapply(single_rows, function(df) df[df$param == "psi0", ]))
p_single <- do.call(rbind, lapply(single_rows, function(df) df[df$param == "p0", ]))

species_est <- data.frame(
  species = sim$species$species,
  group = sim$species$group,
  n_sites_detected = sim$species$n_sites_detected,
  n_detections = sim$species$n_detections,
  true_psi0 = sim$species$true_psi0,
  true_p0 = sim$species$true_p0,
  naive_occupancy = sim$species$naive_occupancy,
  comm_median = psi_comm$median,
  comm_lcl = psi_comm$lcl,
  comm_ucl = psi_comm$ucl,
  comm_rhat = psi_comm$rhat,
  comm_neff = psi_comm$n_eff,
  single_median = psi_single$median,
  single_lcl = psi_single$lcl,
  single_ucl = psi_single$ucl,
  single_rhat = psi_single$rhat,
  single_neff = psi_single$n_eff,
  comm_p_median = p_comm$median,
  comm_p_lcl = p_comm$lcl,
  comm_p_ucl = p_comm$ucl,
  single_p_median = p_single$median,
  single_p_lcl = p_single$lcl,
  single_p_ucl = p_single$ucl,
  stringsAsFactors = FALSE
)
species_est$comm_width <- species_est$comm_ucl - species_est$comm_lcl
species_est$single_width <- species_est$single_ucl - species_est$single_lcl
species_est$comm_covers <- species_est$true_psi0 >= species_est$comm_lcl &
  species_est$true_psi0 <= species_est$comm_ucl
species_est$single_covers <- species_est$true_psi0 >= species_est$single_lcl &
  species_est$true_psi0 <= species_est$single_ucl
species_est$comm_abs_error <- abs(species_est$comm_median - species_est$true_psi0)
species_est$single_abs_error <- abs(species_est$single_median - species_est$true_psi0)

effect_truth <- c(
  depth = sim$community$value[sim$community$param == "mu_a_depth"],
  relief = sim$community$value[sim$community$param == "mu_a_relief"],
  visibility = sim$community$value[sim$community$param == "mu_b_visibility"],
  current = sim$community$value[sim$community$param == "mu_b_current"]
)
effect_labels <- c(
  depth = "Depth on occupancy",
  relief = "Relief on occupancy",
  visibility = "Visibility on detection",
  current = "Current on detection"
)
effect_process <- c(
  depth = "occupancy", relief = "occupancy",
  visibility = "detection", current = "detection"
)
effect_params <- c(occ_params, det_params)
effect_keys <- c(sim$occ_covariates, sim$det_covariates)
effect_rows <- sum_comm[match(effect_params, sum_comm$param), ]
effects <- data.frame(
  covariate = effect_keys,
  process = unname(effect_process[effect_keys]),
  label = unname(effect_labels[effect_keys]),
  median = effect_rows$median,
  lcl = effect_rows$lcl,
  ucl = effect_rows$ucl,
  truth = unname(effect_truth[effect_keys]),
  rhat = effect_rows$rhat,
  n_eff = effect_rows$n_eff,
  p_positive = effect_rows$p_positive,
  stringsAsFactors = FALSE
)
effects$covers_truth <- effects$truth >= effects$lcl & effects$truth <= effects$ucl
effects$excludes_zero <- effects$lcl > 0 | effects$ucl < 0

hyper_order <- c("mu.a0", "mu.b0", "sd.a0", "sd.b0", occ_params, det_params)
hyper_labels <- c(
  "Occupancy mean",
  "Detection mean",
  "Occupancy spread",
  "Detection spread",
  "Depth effect",
  "Relief effect",
  "Visibility effect",
  "Current effect"
)
hyper_rows <- sum_comm[match(hyper_order, sum_comm$param), ]
hyper <- data.frame(
  param = hyper_order,
  label = hyper_labels,
  median = hyper_rows$median,
  lcl = hyper_rows$lcl,
  ucl = hyper_rows$ucl,
  rhat = hyper_rows$rhat,
  n_eff = hyper_rows$n_eff,
  stringsAsFactors = FALSE
)

# Convergence table: hyperparameters, species occupancy, and species detection.
conv_comm <- sum_comm
conv_comm$model <- "community"
conv_single <- do.call(rbind, lapply(seq_len(sim$n_species), function(k) {
  df <- single_rows[[k]]
  df$param <- paste0(sim$species$species[k], ":", df$param)
  df$model <- "single"
  df
}))
convergence <- rbind(conv_comm, conv_single)

kept <- floor(ITER / THIN)
elapsed_min <- as.numeric(difftime(Sys.time(), t_all, units = "mins"))
key_params <- c(hyper_order, psi_params)
key_rows <- sum_comm[sum_comm$param %in% key_params, ]
meta <- data.frame(
  data = "simulated",
  n_sites = sim$n_sites,
  n_species = sim$n_species,
  n_surveys = sim$n_surveys,
  sim_seed = sim$seed,
  init_seed = INIT_SEED,
  n_chains = N_CHAINS,
  adapt = ADAPT,
  burn = BURN,
  iter = ITER,
  thin = THIN,
  kept_per_chain = kept,
  max_rhat_community = max(key_rows$rhat),
  min_neff_community = min(key_rows$n_eff),
  elapsed_min = elapsed_min,
  jags_version = as.character(rjags::jags.version()),
  rjags_version = as.character(packageVersion("rjags")),
  r_version = paste(R.version$major, R.version$minor, sep = "."),
  stringsAsFactors = FALSE
)

write_csv(species_est, file.path(ROOT, "output", "species_occupancy.csv"))
write_csv(effects, file.path(ROOT, "output", "community_effects.csv"))
write_csv(hyper, file.path(ROOT, "output", "community_hyperparameters.csv"))
write_csv(convergence, file.path(ROOT, "output", "convergence.csv"))
write_csv(meta, file.path(ROOT, "output", "run_meta.csv"))
writeLines(capture.output(sessionInfo()), file.path(ROOT, "output", "session_info.txt"))

# ---- figures ----------------------------------------------------------------

say("Writing figures.")
fig <- file.path(ROOT, "figures")
plot_naive_occupancy(species_est, file.path(fig, "naive_occupancy.png"))
plot_occupancy_vs_truth(species_est, file.path(fig, "occupancy_vs_truth.png"))
plot_effects_forest(effects, file.path(fig, "community_effects_forest.png"))
plot_model_comparison(species_est, file.path(fig, "community_vs_single_species.png"))
plot_convergence(hyper, species_est, file.path(fig, "convergence.png"))

# ---- plain-language summary -------------------------------------------------

fmt2 <- function(x) sprintf("%.2f", x)
fmt3 <- function(x) sprintf("%.3f", x)

rare <- species_est[species_est$group == "rare", ]
common <- species_est[species_est$group == "common", ]
lines <- c(
  "Demo summary. All of these numbers come from the simulated surveys.",
  "",
  sprintf(
    "I simulated %d sites, %d species, and %d surveys at each site (seed %d).",
    sim$n_sites, sim$n_species, sim$n_surveys, sim$seed
  ),
  sprintf(
    "Sites with at least one detection ranged from %d (%s) to %d (%s).",
    min(species_est$n_sites_detected),
    species_est$species[which.min(species_est$n_sites_detected)],
    max(species_est$n_sites_detected),
    species_est$species[which.max(species_est$n_sites_detected)]
  ),
  sprintf(
    "The sampler used %d chains, %d adaptation iterations, %d burn-in iterations, and %d sampling iterations thinned by %d (%d draws kept per chain).",
    N_CHAINS, ADAPT, BURN, ITER, THIN, kept
  ),
  sprintf("Wall time was %.1f minutes.", elapsed_min),
  sprintf(
    "Largest R-hat among the community hyperparameters and the species occupancy estimates: %.3f.",
    max(key_rows$rhat)
  ),
  sprintf(
    "Smallest effective sample size among those parameters: %.0f.",
    min(key_rows$n_eff)
  ),
  ""
)

lines <- c(lines, "Community covariate effects (log-odds per 1 SD). Posterior median, 95% interval, and the value used in the simulation:")
for (i in seq_len(nrow(effects))) {
  e <- effects[i, ]
  lines <- c(lines, sprintf(
    "  %s: median %s, interval %s to %s, simulated %s, R-hat %s, n_eff %.0f.",
    e$label, fmt2(e$median), fmt2(e$lcl), fmt2(e$ucl), fmt2(e$truth),
    fmt3(e$rhat), e$n_eff
  ))
}

lines <- c(lines, "", "Species occupancy at average depth and relief:")
for (i in seq_len(nrow(species_est))) {
  s <- species_est[i, ]
  lines <- c(lines, sprintf(
    "  %s (%s), seen at %d sites. Truth %s. Community %s (%s to %s, width %s). Single-species %s (%s to %s, width %s).",
    s$species, s$group, s$n_sites_detected, fmt2(s$true_psi0),
    fmt2(s$comm_median), fmt2(s$comm_lcl), fmt2(s$comm_ucl), fmt2(s$comm_width),
    fmt2(s$single_median), fmt2(s$single_lcl), fmt2(s$single_ucl), fmt2(s$single_width)
  ))
}

if (nrow(rare) && nrow(common)) {
  lines <- c(lines, "", sprintf(
    "Mean absolute error of the posterior median, common species: community %s, single-species %s.",
    fmt2(mean(common$comm_abs_error)), fmt2(mean(common$single_abs_error))
  ), sprintf(
    "Mean absolute error of the posterior median, rare species: community %s, single-species %s.",
    fmt2(mean(rare$comm_abs_error)), fmt2(mean(rare$single_abs_error))
  ), sprintf(
    "Mean 95%% interval width, common species: community %s, single-species %s.",
    fmt2(mean(common$comm_width)), fmt2(mean(common$single_width))
  ), sprintf(
    "Mean 95%% interval width, rare species: community %s, single-species %s.",
    fmt2(mean(rare$comm_width)), fmt2(mean(rare$single_width))
  ), sprintf(
    "Rare species whose simulated occupancy falls inside the 95%% interval: %d of %d (community), %d of %d (single-species).",
    sum(rare$comm_covers), nrow(rare), sum(rare$single_covers), nrow(rare)
  ))
}

summary_path <- file.path(ROOT, "output", "demo_summary.txt")
writeLines(lines, summary_path)
say("Wrote ", summary_path)
cat(paste(lines, collapse = "\n"), "\n", sep = "")
say("Done in ", sprintf("%.1f", elapsed_min), " min.")
