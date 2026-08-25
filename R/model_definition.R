# Model definition, probability functions, and simulation data-generating process.
# Categories are stored internally as 1,...,K; manuscript labels are 0,...,K-1.
# The fitted item-step parameter is delta = -beta for nonreference categories.

softmax_stable <- function(x) {
  shifted <- x - max(x)
  weights <- exp(shifted)
  weights / sum(weights)
}

make_random_person_sample <- function(N, seed) {
  stopifnot(N >= 1L, seed >= 1L)
  set.seed(seed)
  list(
    theta = rnorm(N),
    z = cbind(rnorm(N), rnorm(N)),
    N = N,
    seed = seed
  )
}

make_random_pcm_pk_bank <- function(I, K, position_seed, magnitude_seed,
                                    sign_seed, sd_w = 1,
                                    step_meanlog = -0.7,
                                    step_sdlog = 0.35) {
  stopifnot(I >= 1L, K >= 3L)

  set.seed(position_seed)
  wk <- array(rnorm(I * K * 2L, sd = sd_w), dim = c(I, K, 2L))

  set.seed(magnitude_seed)
  magnitudes <- matrix(
    rlnorm(I * (K - 1L), meanlog = step_meanlog, sdlog = step_sdlog),
    nrow = I, ncol = K - 1L
  )

  set.seed(sign_seed)
  signs <- matrix(
    sample(c(-1L, 1L), I * (K - 1L), replace = TRUE),
    nrow = I, ncol = K - 1L
  )

  beta <- matrix(0, nrow = I, ncol = K)
  beta[, 2:K] <- magnitudes * signs

  list(
    I = I,
    K = K,
    beta = beta,
    wk = wk,
    signs = signs,
    position_seed = position_seed,
    magnitude_seed = magnitude_seed,
    sign_seed = sign_seed,
    sd_w = sd_w,
    step_meanlog = step_meanlog,
    step_sdlog = step_sdlog,
    sign_rule = "independent Rademacher signs with probability 0.5"
  )
}

pcm_pk_probabilities_adjacent <- function(theta, z, beta, wk, gamma) {
  K <- length(beta)
  stopifnot(
    length(theta) == 1L, length(z) == 2L,
    is.matrix(wk), nrow(wk) == K, ncol(wk) == 2L,
    beta[1L] == 0
  )
  distances <- sqrt(rowSums(sweep(wk, 2L, z, "-")^2))
  eta <- numeric(K)
  eta[1L] <- 0
  eta[2:K] <- theta + beta[2:K] - gamma * diff(distances)
  softmax_stable(cumsum(eta))
}

pcm_pk_probabilities_utility <- function(theta, z, beta, wk, gamma) {
  K <- length(beta)
  stopifnot(
    length(theta) == 1L, length(z) == 2L,
    is.matrix(wk), nrow(wk) == K, ncol(wk) == 2L,
    beta[1L] == 0
  )
  distances <- sqrt(rowSums(sweep(wk, 2L, z, "-")^2))
  category_score <- 0:(K - 1L)
  cumulative_beta <- c(0, cumsum(beta[2:K]))
  utility <- category_score * theta + cumulative_beta - gamma * distances
  softmax_stable(utility)
}

simulate_pcm_pk <- function(bank, persons, gamma, response_seed) {
  stopifnot(
    persons$N >= 1L, bank$I >= 1L,
    gamma > 0, response_seed >= 1L
  )
  N <- persons$N
  I <- bank$I
  K <- bank$K
  theta <- persons$theta
  z <- persons$z
  beta <- bank$beta
  wk <- bank$wk

  set.seed(response_seed)
  Y <- matrix(NA_integer_, nrow = N, ncol = I)
  truth_log_probability <- 0
  maximum_probability_sum_error <- 0
  maximum_formula_difference <- 0

  for (i in seq_len(I)) {
    wk_i <- matrix(wk[i, , ], nrow = K, ncol = 2L)
    for (j in seq_len(N)) {
      p_adjacent <- pcm_pk_probabilities_adjacent(
        theta[j], z[j, ], beta[i, ], wk_i, gamma
      )
      p_utility <- pcm_pk_probabilities_utility(
        theta[j], z[j, ], beta[i, ], wk_i, gamma
      )
      maximum_formula_difference <- max(
        maximum_formula_difference, abs(p_adjacent - p_utility)
      )
      maximum_probability_sum_error <- max(
        maximum_probability_sum_error, abs(sum(p_adjacent) - 1)
      )
      Y[j, i] <- sample.int(K, size = 1L, prob = p_adjacent)
      truth_log_probability <- truth_log_probability + log(p_adjacent[Y[j, i]])
    }
  }

  list(
    Y = Y,
    Kvec = rep(K, I),
    truth = list(
      theta = theta,
      delta = -beta,
      beta = beta,
      z = z,
      wk = wk,
      gamma = gamma
    ),
    meta = list(
      model = "PCM_PK",
      scheme = "independent random persons, bank, signs, and responses",
      N = N,
      I = I,
      K = K,
      gamma = gamma,
      response_seed = response_seed,
      person_seed = persons$seed,
      position_seed = bank$position_seed,
      magnitude_seed = bank$magnitude_seed,
      sign_seed = bank$sign_seed,
      sign_rule = bank$sign_rule,
      positive_beta = sum(beta[, -1L, drop = FALSE] > 0),
      negative_beta = sum(beta[, -1L, drop = FALSE] < 0),
      truth_mean_log_probability = truth_log_probability / (N * I),
      maximum_probability_sum_error = maximum_probability_sum_error,
      maximum_adjacent_utility_probability_difference =
        maximum_formula_difference
    )
  )
}

