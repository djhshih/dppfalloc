library(devtools)

load_all()


allocation_plot <- function(x) {
  z <- t(x);
  #z <- z[nrow(z):1, ];
  col <- c("white", "black");
  image(1:nrow(z), 1:ncol(z), z, col=col, ylim=c(ncol(z), 1), las=1)
}

# Simulate data ##############################################################

set.seed(1);

N <- 30;
K <- 3;
J <- 10;
tau2 <- 0.6^2;
sigma2 <- 0.4^2;

means <- c(0, 3, -3);
Beta <- matrix(
  unlist(lapply(means, function(m) rnorm(J, m, sqrt(tau2)))),
  ncol=J, byrow=TRUE
);

Z <- matrix(sample(c(0, 1), N*K, TRUE), N, K);
Z <- Z[order(Z[,1], Z[,2], Z[,3]), ]

X <- Z %*% Beta + rnorm(N*J, 0, sqrt(sigma2));

image(t(Beta))
allocation_plot(Z);
image(t(X))



# Set parameters #############################################################

# hyperparameters
hparams <- list(
  a_K = 300,
  b_K = 100,
  a_tau = 2,
  b_tau = 1,
  a_sigma = 2,
  b_sigma = 1,
  p_flip = 0.05,
  xi = 0.3,
  sigma_pro_beta = 0.1,
  theta = 5,
  pi = 0.1
);

# fixed parameters
fixed <- list();
#fixed$K <- 3;
#fixed$Beta <- Beta;
#fixed$Z <- Z;

# MCMC control parameters
control <- list(
  niter = 2000,
  burn.in = 1000,
  thin = 2
);


# Fit model ##################################################################

mcmc <- dppfalloc(X, hparams, control, fixed);

summary(unlist(lapply(mcmc, function(x) x$Z)))

par(mfrow=c(2, 1))
image(t(Beta))
image(t(mcmc[[control$niter]]$Beta))

mcmc2 <- mcmc[seq(control$burn.in+1, control$niter, control$thin)];
class(mcmc2) <- class(mcmc);
y <- estimate(mcmc2);

Z.hat <- y$Z;
par(mfrow=c(2, 1))
allocation_plot(Z);
allocation_plot(Z.hat);

cor_columns <- function(X, Y) {
  z <- apply(X, 2,
    function(x) {
      apply(Y, 2,
        function(y) {
          cor(x, y)
        }
      )
    }
  );
  t(matrix(z, nrow=ncol(Y)))
}

z.cor <- cor_columns(Z, Z.hat);

for (i in 1:nrow(z.cor)) {
  j <- which.max(z.cor[i,]);
  message(i, " matches ", j);
  print(Z[,i])
  print(Z.hat[, j])
}


if (!is.null(fixed$K)) {

  norms.Beta <- unlist(lapply(mcmc,
    function(s) {
      norm(Beta - s$Beta, "F")
    }
  ));
  plot(norms.Beta)

  norms.Z <- unlist(lapply(mcmc,
    function(s) {
      norm(Z - s$Z, "F")
    }
  ));
  plot(norms.Z)

}

se.tau2 <- unlist(lapply(mcmc,
  function(s) {
    (tau2 - s$tau2)^2
  }
));
plot(se.tau2)

se.sigma2 <- unlist(lapply(mcmc,
  function(s) {
    (sigma2 - s$sigma2)^2
  }
));
plot(se.sigma2)

Ks <- unlist(lapply(mcmc,
  function(s) {
    s$K
  }
));

idx <- control$burn.in:control$niter;
plot(Ks[idx])
plot(se.sigma2[idx])


# Plot results ###############################################################



# Write output ###############################################################


