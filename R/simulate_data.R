# Simulate a reef-fish community for the occupancy demo.
#
# Ten species, a few hundred sites, two surveys at each site.
# Some species are common and some are rare, and detection is imperfect.
# Site identifiers are synthetic (site_001, ...). There are no coordinates
# and no survey records in this function.

assert_likelihood_algebra <- function() {
  # The JAGS likelihood has to match a binomial count of two surveys.
  psi <- 0.37
  p <- 0.41
  for (y in 0:2) {
    coef <- 1 + as.numeric(y == 1)
    L <- psi * coef * p^y * (1 - p)^(2 - y) + (1 - psi) * as.numeric(y == 0)
    L2 <- psi * stats::dbinom(y, size = 2, prob = p) + (1 - psi) * as.numeric(y == 0)
    if (!is.finite(L) || abs(L - L2) > 1e-12) {
      stop("The two-survey likelihood does not match dbinom(y, size = 2).")
    }
  }
  invisible(TRUE)
}

standardize <- function(x) {
  x <- as.numeric(x)
  s <- stats::sd(x)
  if (!is.finite(s) || s < 1e-8) {
    return(rep(0, length(x)))
  }
  (x - mean(x)) / s
}

# Evenly spaced standard-normal quantiles, scaled to mean 0 and sample sd 1.
# Reversing puts species 1 at the common end and the last species at the rare end.
species_deviations <- function(n_species) {
  probs <- (seq_len(n_species) - 0.5) / n_species
  e <- as.numeric(scale(qnorm(probs)))
  rev(e)
}

center <- function(x) {
  x - mean(x)
}

simulate_community <- function(n_sites = 250L, n_species = 10L, seed = 2026L) {
  if (n_sites < 50L) stop("n_sites should be at least 50 for this demo.")
  if (n_species < 6L) stop("n_species should be at least 6 so the community has common and rare species.")

  set.seed(seed)

  # Community hyperparameters on the log-odds scale. These are simulation
  # choices with a known answer. They are not estimates from a survey.
  # mu_a0 is the occupancy intercept of an average species at average covariates.
  mu_a0 <- qlogis(0.24)
  sd_a0 <- 1.20
  mu_b0 <- qlogis(0.32)
  sd_b0 <- 0.50

  # Slopes are also on the log-odds scale, per 1 SD of a standardized covariate.
  mu_a <- c(depth = -0.65, relief = 0.80)
  sd_a <- c(depth = 0.30, relief = 0.25)
  mu_b <- c(visibility = 0.70, current = -0.50)
  sd_b <- c(visibility = 0.20, current = 0.20)

  e_a0 <- species_deviations(n_species)
  # Rarer species are also harder to see. That is the case where a handful of
  # sightings is hard to interpret species by species.
  e_b0 <- e_a0
  a0 <- mu_a0 + sd_a0 * e_a0
  b0 <- mu_b0 + sd_b0 * e_b0

  draw_slopes <- function(mu, sd) {
    out <- matrix(NA_real_, n_species, length(mu))
    colnames(out) <- names(mu)
    for (j in seq_along(mu)) {
      # Centered noise: the average species has exactly the community mean slope.
      out[, j] <- mu[j] + sd[j] * center(rnorm(n_species))
    }
    out
  }
  slope_a <- draw_slopes(mu_a, sd_a)
  slope_b <- draw_slopes(mu_b, sd_b)

  # Simulated site conditions. Values are drawn, then standardized for the model.
  depth_m <- pmin(40, pmax(3, rnorm(n_sites, mean = 14, sd = 5)))
  relief <- rnorm(n_sites, mean = 0, sd = 1)
  visibility_m <- pmin(30, pmax(1, rnorm(n_sites, mean = 12, sd = 4)))
  current <- rnorm(n_sites, mean = 0, sd = 1)

  depth_z <- standardize(depth_m)
  relief_z <- standardize(relief)
  visibility_z <- standardize(visibility_m)
  current_z <- standardize(current)

  X <- cbind(depth_z, relief_z)
  W <- cbind(visibility_z, current_z)
  dimnames(X) <- NULL
  dimnames(W) <- NULL
  storage.mode(X) <- "double"
  storage.mode(W) <- "double"

  y <- matrix(0L, n_sites, n_species)
  survey_1 <- matrix(0L, n_sites, n_species)
  survey_2 <- matrix(0L, n_sites, n_species)

  for (k in seq_len(n_species)) {
    psi <- plogis(a0[k] + as.numeric(X %*% slope_a[k, ]))
    p <- plogis(b0[k] + as.numeric(W %*% slope_b[k, ]))
    occupied <- rbinom(n_sites, size = 1, prob = psi)
    s1 <- rbinom(n_sites, size = 1, prob = occupied * p)
    s2 <- rbinom(n_sites, size = 1, prob = occupied * p)
    survey_1[, k] <- s1
    survey_2[, k] <- s2
    y[, k] <- s1 + s2
  }

  species_id <- sprintf("sp%02d", seq_len(n_species))
  psi0 <- plogis(a0)
  p0 <- plogis(b0)
  group <- ifelse(psi0 >= 0.40, "common", ifelse(psi0 >= 0.15, "uncommon", "rare"))
  n_sites_detected <- colSums(y > 0)
  n_detections <- colSums(y)

  species <- data.frame(
    species = species_id,
    group = group,
    true_psi0 = psi0,
    true_p0 = p0,
    true_a0 = a0,
    true_b0 = b0,
    true_a_depth = slope_a[, "depth"],
    true_a_relief = slope_a[, "relief"],
    true_b_visibility = slope_b[, "visibility"],
    true_b_current = slope_b[, "current"],
    n_sites_detected = n_sites_detected,
    n_detections = n_detections,
    naive_occupancy = n_sites_detected / n_sites,
    stringsAsFactors = FALSE
  )

  community <- data.frame(
    param = c(
      "mu_a0", "sd_a0", "mu_b0", "sd_b0",
      "mu_a_depth", "mu_a_relief", "mu_b_visibility", "mu_b_current",
      "sd_a_depth", "sd_a_relief", "sd_b_visibility", "sd_b_current"
    ),
    value = c(
      mu_a0, sd_a0, mu_b0, sd_b0,
      mu_a[["depth"]], mu_a[["relief"]], mu_b[["visibility"]], mu_b[["current"]],
      sd_a[["depth"]], sd_a[["relief"]], sd_b[["visibility"]], sd_b[["current"]]
    ),
    stringsAsFactors = FALSE
  )

  site_id <- sprintf("site_%03d", seq_len(n_sites))
  sites <- data.frame(
    site_id = site_id,
    depth_m = depth_m,
    relief = relief,
    visibility_m = visibility_m,
    current = current,
    depth_z = depth_z,
    relief_z = relief_z,
    visibility_z = visibility_z,
    current_z = current_z,
    stringsAsFactors = FALSE
  )

  detections <- do.call(rbind, lapply(seq_len(n_species), function(k) {
    data.frame(
      site_id = site_id,
      species = species_id[k],
      survey_1 = survey_1[, k],
      survey_2 = survey_2[, k],
      n_detections = y[, k],
      stringsAsFactors = FALSE
    )
  }))

  jags <- list(
    y = y,
    ones = matrix(1L, n_sites, n_species),
    N = as.integer(n_sites),
    K = as.integer(n_species),
    X = X,
    W = W,
    Kpsi = ncol(X),
    Kp = ncol(W)
  )

  list(
    sites = sites,
    detections = detections,
    species = species,
    community = community,
    jags = jags,
    occ_covariates = c("depth", "relief"),
    det_covariates = c("visibility", "current"),
    seed = seed,
    n_sites = as.integer(n_sites),
    n_species = as.integer(n_species),
    n_surveys = 2L
  )
}
