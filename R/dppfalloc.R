
#' Fit determinantal point process feature allocation model.
#' hparams: a_K, b_K, a_tau, b_tau, a_sigma, b_sigma, pi, p_flip, xi,
#' sigma_pro_beta, theta
#' Note: in order for Z and Beta to be fixed, K must be fixed as well.
dppfalloc <- function(X, hparams, control, fixed=NULL, verbose=TRUE) {
  stime <- proc.time()

  s <- dppfalloc_initialize(X, hparams, fixed);
  mcmc <- list(s);

  for (iter in 2:control$niter) {
    if (is.null(fixed$Beta)) {
      s$Beta <- dppfalloc_update_Beta(X, s$Beta, s$Z, s$sigma2, s$tau2, hparams);
    }

    if (is.null(fixed$sigma2)) {
      s$sigma2 <- dppfalloc_update_sigma2(X, s$Beta, s$Z, hparams);
    }

    if (is.null(fixed$tau2)) {
      s$tau2 <- dppfalloc_update_tau2(s$Beta, hparams);
    }

    if (is.null(fixed$Z)) {
      s$Z <- dppfalloc_update_Z(X, s$Beta, s$sigma2, s$Z, hparams);
    }

    if (is.null(fixed$K)) {
      s <- dppfalloc_update_K(X, s$K, s$Beta, s$Z, s$sigma2, s$tau2, hparams, fixed);
    }

    mcmc[[iter]] <- s;

    if (verbose) {
      message("iter ", iter, "  K = ", s$K)
    }
  }

  if (verbose) {
    message("Elapsed time: ", proc.time()[3] - stime[3])
  }

  structure(mcmc, class="dppfalloc_mcmc")
}



# Initialize the MCMC chain with an estimate.
dppfalloc_initialize <- function(X, hparams, fixed) {
  N <- nrow(X);
  J <- ncol(X);

  # infer fixed values of K from fixed values of parameters
  if (is.null(fixed$K)) {
    if (!is.null(fixed$Z)) {
      fixed$K <- ncol(fixed$Z);
    } else if (!is.null(fixed$Beta)) {
      fixed$K <- nrow(fixed$Beta);
    }
  }

  # K is variable but K <= N
  # K - 1 \sim GammaPoisson(a_K, b_K)
  # But initially, bound a in [2, N]
  if (is.null(fixed$K)) {
    K <- min(max(2, rpois(1, rgamma(1, hparams$a_K, hparams$b_K)) + 1), N);
  } else {
    K <- fixed$K;
  }

  # initialize z as N x K binary matrix
  # each column is a random binary vector with event probability \pi, but
  # with a minimum of one event
  if (is.null(fixed$Z)) {
    Z <- matrix(unlist(lapply(1:K, function(k) rbvec(N, hparams$pi, 1))), N, K);
  } else {
    Z <- fixed$Z;
  }

  # sample tau2 from prior
  if (is.null(fixed$tau2)) {
    tau2 <- 1 / rgamma(1, hparams$a_tau, hparams$b_tau);
  } else {
    tau2 <- fixed$tau2;
  }

  # sample sigma2 from prior
  if (is.null(fixed$sigma2)) {
    sigma2 <- 1 / rgamma(1, hparams$a_sigma, hparams$b_sigma);
  } else {
    sigma2 <- fixed$sigma2;
  }

  # beta is K x J; sample from prior
  if (is.null(fixed$Beta)) {
    Beta <- matrix(rnorm(K*J, 0, sqrt(tau2)), K, J)
  } else {
    Beta <- fixed$Beta;
  }

  list(
    K = K,
    Beta = Beta,
    Z = Z,
    sigma2 = sigma2,
    tau2 = tau2
  )
}

# Update beta.
#
# Complete conditional posterior distribution:
# p(\beta_j \mid ...)
#   \propto p(y \mid \beta_j, Z, \sigma^2) p(\beta_j)
#   = exp( -\frac{1}{2} \sum_i \sum_j \frac{ (y_{ij} - z^{(i)} \beta_j)^2 }{\sigma^2} )
#     exp( -\frac{1}{2} \sum_k \frac{ (\beta_{kj})^2 }{\tau^2} )
#
# Metropolis-Hastings (random-walk) step using univariate normals.
# Proposal density is symmetrical, so forward and reverse proposals cancel out.
dppfalloc_update_Beta <- function(X, Beta, Z, sigma2, tau2, hparams, fractional=FALSE) {
  K <- nrow(Beta);
  J <- ncol(Beta);

  for (j in 1:J) {
    beta.j.old <- Beta[ , j, drop=FALSE];
    beta.j.new <- rnorm(K, beta.j.old, hparams$sigma_pro_beta);

    # D is N x J,  Z is N x K,  Beta is K x J
    # part of the difference that remains the same will cancel out later
    # D.same <- X[, -j, drop=FALSE] - Z %*% Beta[, -j, drop=FALSE];
    D.old <- X[, j] - Z %*% beta.j.old;
    D.new <- X[, j] - Z %*% beta.j.new;

    lratio.prior <- -0.5/tau2 * (sum(beta.j.new^2) - sum(beta.j.old^2));

    lratio.like <- -0.5/sigma2 * (sum(D.new^2) - sum(D.old^2));
    if (fractional) {
      lratio.like <- hparams$xi * lratio.like;
    }

    ratio <- exp(lratio.like + lratio.prior);

    # probabilistic step
    if (runif(1) < ratio) {
      Beta[, j] <- beta.j.new;
    }
  }

  Beta
}

# Update sigma^2 using Gibbs step.
dppfalloc_update_sigma2 <- function(X, Beta, Z, hparams) {
  D <- X - Z %*% Beta;
  N <- nrow(X);
  J <- ncol(X);
  1 / rgamma(1,
    hparams$a_sigma + N*J/2,
    hparams$b_sigma + sum(D^2)/2
  )
}

# Update tau2 using Gibbs step.
dppfalloc_update_tau2 <- function(Beta, hparams) {
  K <- nrow(Beta);
  J <- ncol(Beta);
  1 / rgamma(1,
    hparams$a_tau + K*J/2,
    hparams$b_tau + sum(Beta^2)/2
  )
}

# Randomly flip elements in binary vector.
# 
# @param x      binary vector
# @param prob   event probability (not account for minimum event constraint)
# @param e.min  minimum number of events
# @return binary vector
flip <- function(x, prob, e.min=0) {
  n <- length(x);
  e <- rpois(1, n * prob) + e.min;
  # sample elements and flip
  idx <- sample(1:n, e);
  x[idx] <- ifelse(x[idx] > 0, 0, 1);
  x
}

# Check whether z_k vector is valid:
# 1. At least one non-zero element
# 2. Does not match any existing columns in Z
is_valid_z <- function(z, Z=NULL) {
  if (is.null(z)) {
    FALSE
  } else if (sum(z) == 0) {
    FALSE
  } else if (!is.null(Z)) {
    !any(apply(Z, 2, function(z2) all(z2 == z)))
  } else {
    TRUE
  }
}

new_z <- function(N, prob, Z) {
  z <- NULL;
  while (!is_valid_z(z, Z)) {
    z <- rbvec(N, prob, 1);
  }
  z
}

perturb_z <- function(z0, prob, Z) {
  z <- NULL;
  while (!is_valid_z(z, Z)) {
    z <- flip(z0, prob, 1);
  }
  z
}

# Update Z.
#
# Update each column z_k
#
# Metropolis-Hastings (random-walk) step using flips.
dppfalloc_update_Z <- function(X, Beta, sigma2, Z, hparams, fractional=FALSE) {
  N <- nrow(X);
  J <- ncol(X);
  K <- nrow(Beta);

  if (K == 1) {

    z.k.old <- Z[, 1, drop=FALSE];
    z.k.new <- perturb_z(z.k.old, hparams$p_flip, Z);

    # K == 1  =>  C_{z} = [C_{z_1, z_1}] = [1]
    # thus, det(C) = deta([1]) = 1
    # and p(z_1 \mid ...) \propto p( X \mid z_1, \Beta)
    
    D.old <- X - z.k.old %*% Beta[1, , drop=FALSE];
    D.new <- X - z.k.new %*% Beta[1, , drop=FALSE];

    lratio.like <- -0.5/sigma2 * (sum(D.new^2) - sum(D.old^2));
    if (fractional) {
      lratio.like <- hparams$xi * lratio.like;
    }

    # flipping a single binary variable is symmetrical,
    # so proposal ratio is 1
  
    ratio <- exp(lratio.like);

    if (runif(1) < ratio) {
      Z[,1] <- z.k.new;
    }

  } else {

    C <- cov_matrix_cols(Z, hparams);

    for (k in 1:K) {
      C.sinv <- solve(C[-k,-k]);

      z.k.old <- Z[, k];

      # sample new z_k by random flipping
      z.k.new <- perturb_z(z.k.old, hparams$p_flip, Z);

      # changing the k column of Z affects the kth outer product
      # Z Beta = sum_k z_{.k} beta_{k.}
      # D is N x J,  z is N x K,  beta is K x J
      # part of the difference that remains the same will cancel out later
      # D.same <- X - Z[, -k, drop=FALSE] %*% Beta[-k, , drop=FALSE];
      D.old <- X - z.k.old %*% Beta[k, , drop=FALSE];
      D.new <- X - z.k.new %*% Beta[k, , drop=FALSE];

      # calculate ratio of likelihood of new z_k to old z_k
      lratio.like <- -0.5/sigma2 * (sum(D.new^2) - sum(D.old^2));
      if (fractional) {
        lratio.like <- hparams$xi * lratio.like;
      }

      # FIXME Can the proposal be considered symmetric (ratio = 1)?
      # calculate ratio of proposal densities
      # estimate Bernoulii probability based on old and new data,
      # but bound in the probability in (0, 1)
      #h.old <- min(max(1, sum(z.k.old)), N-1);
      #h.new <- min(max(1, sum(z.k.new)), N-1);
      #p.old <- h.old / N;
      #p.new <- h.new / N;
      # bernoulii_{q(z_new)}(z_old) / bernoulii_{q(z_old)}(z_new)
      #lratio.propose <- h.new*log(p.old) + (N - h.new)*log(1 - p.old) -
      #  ( h.old*log(p.new) + (N - h.old)*log(1 - p.new) );
      lratio.propose <- 0;

      # b = C(z_k, z_{-k})
      b.old <- C[k, -k, drop=FALSE];
      # apply covariance function on new z_k and Z for other components
      b.new <- cov_f_cvec_mat(z.k.new, Z[, -k, drop=FALSE], hparams);

      # Since covariance function C is defined with only the similarity kernel,
      # C(z_k, z_k) = 1
      ratio <- (1 - b.new %*% C.sinv %*% t(b.new)) / (1 - b.old %*% C.sinv %*% t(b.old)) *
        exp(lratio.like + lratio.propose);
      # If  z_k^{new} is identical to an existing z_l,
      # then (1 - b.new %*% C.sinv %*% t(b.new) would be 0.
      # However, if lratio.like happens to be large, then it may result in
      # 0 Inf, which is undefined
      # In this case, 0 is correct.
      if (is.na(ratio)) ratio <- 0;

      # probabilistic step
      if (runif(1) < ratio) {
        Z[,k] <- z.k.new;
      }
    }

  } # if (K == 1)

  Z
}

# Log likelihood function.
dppfalloc_llikelihood <- function(X, Beta, Z, sigma2) {
  D <- X - Z %*% Beta;
  sum(dnorm(as.numeric(D), 0, sqrt(sigma2), log=TRUE))
}

# Update K using reversible jump and fractional Bayes factor.
# All other variables will change too.
dppfalloc_update_K <- function(X, K, Beta, Z, sigma2, tau2, hparams, fixed) {
  K.min <- 1;
  N <- nrow(X);
  J <- ncol(X);

  Beta.new <- NULL;

  # randomly select a component;
  k <- sample(1:K, 1);

  # Step to increase and step to decrease K have equal probability,
  # subject to constraint on K;
  # since proposal probabilities are equal, they cancel out in the ratio.
  # Selecting a component to insert after or delete both use uniform
  # probability 1/K, so these cancel out too.
  # Therefore, q(K) / q(K.new) = 1
  K.new <- NULL;
  if (runif(1) < 0.5) {
    if (K < N) {
      K.new <- K + 1;

      before <- 1:k;
      if (k < K) {
        after <- (k+1):K;
      } else {
        after <- NULL;
      }
      
      # insert a randomly generated component at after selected component
      Beta.new <- rbind(
        Beta[before, , drop=FALSE],
        rnorm(J, 0, sqrt(tau2)),
        Beta[after, , drop=FALSE]
      );
      Z.new <- cbind(
        Z[, before, drop=FALSE],
        new_z(N, hparams$pi, Z),
        Z[, after, drop=FALSE]
      );
    }
  } else {
    if (K > K.min) {
      K.new <- K - 1;

      # delete selected component
      Beta.new <- Beta[-k, , drop=FALSE];
      Z.new <- Z[, -k, drop=FALSE];
    }
  }

  if (!is.null(K.new)) {
    # generate new sample from prior informed by a fraction \xi of the data
    # \omega = (Z, \beta, \sigma^2, \tau^2)
    # p1( \omege \mid K) \propto p( \omega \mid K) p( X \mid K, \omega)^{\xi}
    Beta.new <- dppfalloc_update_Beta(X, Beta.new, Z.new, sigma2, tau2, hparams, fractional=TRUE);
    sigma2.new <- dppfalloc_update_sigma2(X, Beta.new, Z.new, hparams);
    tau2.new <- dppfalloc_update_tau2(Beta.new, hparams);
    Z.new <- dppfalloc_update_Z(X, Beta.new, sigma2.new, Z.new, hparams, fractional=TRUE);

    # compute fractional likelikhood ratio
    ll.old <- dppfalloc_llikelihood(X, Beta, Z, sigma2);
    ll.new <- dppfalloc_llikelihood(X, Beta.new, Z.new, sigma2.new);
    lratio.like <- (1 - hparams$xi) * (ll.new - ll.old);

    # K - 1 \sim GammaPoisson(a_K, b_K)
    a_K <- hparams$a_K;
    b_K <- hparams$b_K;
    # diff is second - first, so log p(K.new) - p(K)
    lratio.prior <- diff(dgammapois(c(K-1, K.new-1), a_K, b_K, log=TRUE));

    # FIXME add new component requires generating data
    #       this should be considered in the proposal density?

    ratio <- exp(lratio.prior + lratio.like);
    
    if (runif(1) < ratio) {
      if (is.null(fixed$K)) {
        K <- K.new;
      }
      if (is.null(fixed$Beta)) {
        Beta <- Beta.new;
      }
      if (is.null(fixed$Z)) {
        Z <- Z.new;
      }
      if (is.null(fixed$sigma2)) {
        sigma2 <- sigma2.new;
      }
      if (is.null(fixed$tau2)) {
        tau2 <- tau2.new;
      }
    }
  }
  
  list(K=K, Beta=Beta, Z=Z, sigma2=sigma2, tau2=tau2)
}

