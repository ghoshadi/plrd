sigma.eps <- 0.1295

mu_1 <- function(x) ifelse(x < 0, 0.48 + 1.27*x + 7.18*x^2 + 20.21*x^3 + 21.54*x^4 + 7.33*x^5,
                           0.52 + 0.84*x - 3*x^2 + 7.99*x^3 - 9.01*x^4 + 3.56*x^5)
mu_2 <- function(x) ifelse(x < 0, 3.71 + 2.30*x + 3.28*x^2 + 1.45*x^3 + 0.23*x^4 + 0.03*x^5,
                           0.26 + 18.49*x - 54.81*x^2 + 74.30*x^3 - 45.02*x^4 + 9.83*x^5)
mu_3 <- function(x) ifelse(x < 0, 0.48 + 1.27*x - 0.5*7.18*x^2 + 0.7*20.21*x^3 + 1.1*21.54*x^4 + 1.5*7.33*x^5,
                           0.52 + 0.84*x - 0.1*3*x^2 - 0.3*7.99*x^3 - 0.1*9.01*x^4 + 3.56*x^5)
mu_4 <- function(x) (3 + as.numeric(x > 0))*x^2

beta_design <- function(mu) function(n) {
  x <- 2*rbeta(n, 2, 4) - 1
  data.frame(x = x, y = mu(x) + rnorm(n, sd = sigma.eps))
}

# setting 0: pure noise; settings 1-3: Calonico et al. (2014); setting 4: Imbens and Kalyanaraman (2012)
settings <- list(
  list(name = "Pure noise", truth = 0, draw = function(n) {
    x <- runif(n, -1, 1)
    data.frame(x = x, y = rnorm(n))
  }),
  list(name = "Setting 1", truth = mu_1(1e-9) - mu_1(-1e-9), draw = beta_design(mu_1)),
  list(name = "Setting 2", truth = mu_2(1e-9) - mu_2(-1e-9), draw = beta_design(mu_2)),
  list(name = "Setting 3", truth = mu_3(1e-9) - mu_3(-1e-9), draw = beta_design(mu_3)),
  list(name = "Setting 4", truth = mu_4(1e-9) - mu_4(-1e-9), draw = beta_design(mu_4)))
