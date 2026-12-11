# High-Dimensional Markowitz Optimisation: p = 50 ETFs, n = 40 months

#   Q1. Simulate a 50 x 40 return matrix from a multivariate normal
#   Q2. Classical MLE covariance and Markowitz weights (show the failure)
#   Q3. Regularised covariance estimators: Ledoit-Wolf and Graphical Lasso
#   Q4. In-sample vs out-of-sample Frobenius MSE, Bias^2 and Variance
#   Q5. Scree plot of eigenvalues (ill-conditioning)

library(MASS)
library(glasso)
set.seed(123)

p = 50      # number of sector ETFs
n = 40      # number of months
B = 200     # Monte Carlo replications for Q4

header = function(x) cat("\n", strrep("=", 72), "\n", x, "\n",
                          strrep("=", 72), "\n", sep = "")

## 1. Simulate returns 
header("Q1. SIMULATING THE 50 x 40 RETURN MATRIX")

# "True" covariance: one market factor + 5 sector factors + idiosyncratic noise
sector      = rep(1:5, each = 10)
beta_mkt    = runif(p, 0.7, 1.3)
load_sector = runif(p, 0.5, 1.0)

L = matrix(0, p, 6)
L[, 1] = beta_mkt * 0.035                               # market vol per month
for (k in 1:5) L[sector == k, k + 1] = load_sector[sector == k] * 0.025

Sigma_true = tcrossprod(L) + diag(runif(p, 0.02, 0.04)^2)
mu_true    = 0.004 + 0.005 * beta_mkt + rnorm(p, 0, 0.002)

etf = sprintf("ETF%02d", 1:p)
dimnames(Sigma_true) = list(etf, etf)
names(mu_true) = etf

# mvrnorm returns observations in rows (n x p)
X = mvrnorm(n, mu = mu_true, Sigma = Sigma_true)
colnames(X) = etf

returns = t(X)                                          # p x n = 50 x 40
colnames(returns) = sprintf("M%02d", 1:n)

cat("Dimension of return matrix (assets x months):", dim(returns), "\n\n")
print(round(returns[1:6, 1:6], 4))

## 2. Classical MLE and Markowitz failure
header("Q2. CLASSICAL MLE AND MARKOWITZ WEIGHTS")

mle_cov = function(X) {
  Xc = scale(X, center = TRUE, scale = FALSE)
  crossprod(Xc) / nrow(X)                                # divisor n (MLE)
}

S    = mle_cov(X)
eig  = eigen(S, symmetric = TRUE, only.values = TRUE)$values
tol  = max(eig) * p * .Machine$double.eps
rk   = sum(eig > tol)

cat("Rank of MLE covariance     :", rk, "out of", p,
    " (theoretical maximum n - 1 =", n - 1, ")\n")
cat("Numerically zero eigenvalues:", p - rk, "\n")
cat("Smallest eigenvalue        :", format(min(eig), digits = 3), "\n")
cat("Reciprocal condition number:", format(rcond(S), digits = 3), "\n")
cat("Determinant                :", format(det(S), digits = 3), "\n\n")

# Global minimum variance (GMV): w = S^-1 1 / (1' S^-1 1)
gmv_from_precision = function(P) {
  w = as.vector(P %*% rep(1, ncol(P)))
  w / sum(w)
}

# Proof 1: direct inversion
cat("Proof 1: solve(S) \n")
attempt = tryCatch(solve(S), error = function(e) e)
if (inherits(attempt, "error")) {
  cat("FAILED:", conditionMessage(attempt), "\n\n")
} else {
  cat("solve() returned a matrix, but max |S %*% S^-1 - I| =",
      max(abs(S %*% attempt - diag(p))), "\n\n")
}

# Proof 2: Cholesky (requires positive definiteness)
cat("Proof 2: chol(S)\n")
ch = tryCatch(chol(S), error = function(e) e)
if (inherits(ch, "error")) {
  cat("FAILED:", conditionMessage(ch), "\n\n")
} else {
  cat("chol() completed only through round-off; smallest pivot =",
      min(diag(ch)), "\n\n")
}

# Proof 3: perturb S at round-off level -> forced weights are numerical noise
cat("Proof 3: forced inversion after round-off sized perturbations of S\n")
noise = t(sapply(1:6, function(i) {
  Z = matrix(rnorm(p * p, 0, 1e-15), p, p)
  w = gmv_from_precision(solve(S + (Z + t(Z)) / 2, tol = 1e-30))
  c(trial          = i,
    gross_leverage = sum(abs(w)),
    min_weight     = min(w),
    max_weight     = max(w),
    true_vol       = sqrt(drop(t(w) %*% Sigma_true %*% w)))
}))
print(signif(noise, 4))
cat("The inputs agree to about 12 significant digits, yet the 'optimal' weights differ.\n")

# Proof 4: no unique optimum - many different portfolios show "zero risk"
cat("\nProof 4: infinitely many 'zero risk' fully invested portfolios\n")
V_null = eigen(S, symmetric = TRUE)$vectors[, (rk + 1):p]   # null space of S
a      = colSums(V_null)                                    # V_null' 1
w0     = drop(V_null %*% a) / sum(a^2)                      # sums to 1
z      = rnorm(ncol(V_null))
z      = z - a * sum(a * z) / sum(a^2)                      # keeps the budget
dir    = drop(V_null %*% z)
dir    = dir / sqrt(sum(dir^2))
alts = t(sapply(c(0, 1, 5), function(k) {
  w = w0 + k * dir
  c(step           = k,
    budget         = sum(w),
    gross_leverage = sum(abs(w)),
    in_sample_var  = drop(t(w) %*% S %*% w),
    true_vol       = sqrt(drop(t(w) %*% Sigma_true %*% w)))
}))
print(signif(alts, 4))
cat("In-sample variance is zero (to round-off) for all of them; true risk is not.\n")

##3. Regularised covariance estimators 
header("Q3. REGULARISED COVARIANCE ESTIMATORS")

# (a) Ledoit-Wolf (2004): (1 - delta) * S + delta * m * I
ledoit_wolf = function(X) {
  n  = nrow(X); p = ncol(X)
  Xc = scale(X, center = TRUE, scale = FALSE)
  S  = crossprod(Xc) / n
  m  = sum(diag(S)) / p
  d2 = sum((S - m * diag(p))^2)
  b2 = sum(sapply(seq_len(n), function(i) sum((tcrossprod(Xc[i, ]) - S)^2))) / n^2
  delta = min(b2, d2) / d2
  Sig = (1 - delta) * S + delta * m * diag(p)
  dimnames(Sig) = list(colnames(X), colnames(X))
  list(Sigma = Sig, delta = delta)
}

# (b) Graphical Lasso, fitted on the correlation scale and rescaled.
#     Penalty chosen by K-fold cross-validated Gaussian likelihood.
glasso_fit = function(S, lambda) {
  s = sqrt(diag(S))
  f = glasso(S / tcrossprod(s), rho = lambda, penalize.diagonal = FALSE)
  P = f$wi / tcrossprod(s)
  list(Sigma = f$w * tcrossprod(s), Precision = (P + t(P)) / 2)
}

glasso_cv = function(X, lambdas = exp(seq(log(0.02), log(0.8), length.out = 12)),
                      K = 5) {
  n = nrow(X)
  fold = sample(rep(1:K, length.out = n))
  loss = sapply(lambdas, function(lam) {
    mean(sapply(1:K, function(k) {
      tr = X[fold != k, , drop = FALSE]
      va = X[fold == k, , drop = FALSE]
      f  = glasso_fit(mle_cov(tr), lam)
      vc = sweep(va, 2, colMeans(tr))
      Sv = crossprod(vc) / nrow(va)
      -as.numeric(determinant(f$Precision)$modulus) + sum(Sv * f$Precision)
    }))
  })
  best = lambdas[which.min(loss)]
  c(glasso_fit(mle_cov(X), best), lambda = best)
}

lw = ledoit_wolf(X)
gl = glasso_cv(X)
dimnames(gl$Sigma) = list(etf, etf)

cat("Ledoit-Wolf shrinkage intensity (delta):", round(lw$delta, 4), "\n")
cat("Graphical Lasso penalty (lambda, by CV):", round(gl$lambda, 4), "\n\n")
cat("Ledoit-Wolf covariance (first 5 x 5):\n")
print(round(lw$Sigma[1:5, 1:5], 5))
cat("\nGraphical Lasso covariance (first 5 x 5):\n")
print(round(gl$Sigma[1:5, 1:5], 5))

condition_number = function(M) {
  e = eigen(M, symmetric = TRUE, only.values = TRUE)$values
  if (min(e) <= max(e) * ncol(M) * .Machine$double.eps) Inf else max(e) / min(e)
}

# Repaired Markowitz weights
w_lw     = gmv_from_precision(solve(lw$Sigma))
w_gl     = gmv_from_precision(gl$Precision)
w_eq     = rep(1 / p, p)
w_oracle = gmv_from_precision(solve(Sigma_true))

port_row = function(w, Sig_hat) {
  c(gross_leverage = sum(abs(w)),
    min_weight     = min(w),
    max_weight     = max(w),
    predicted_vol  = if (is.null(Sig_hat)) NA else sqrt(drop(t(w) %*% Sig_hat %*% w)),
    true_vol       = sqrt(drop(t(w) %*% Sigma_true %*% w)))
}
portfolios = rbind(Ledoit_Wolf  = port_row(w_lw, lw$Sigma),
                    Graph_Lasso  = port_row(w_gl, gl$Sigma),
                    Equal_Weight = port_row(w_eq, NULL),
                    Oracle       = port_row(w_oracle, Sigma_true))
cat("\nGlobal minimum variance portfolios (monthly volatility):\n")
print(round(portfolios, 4))

cat("\nCondition numbers:\n")
print(signif(c(True        = condition_number(Sigma_true),
               MLE         = condition_number(S),
               Ledoit_Wolf = condition_number(lw$Sigma),
               Graph_Lasso = condition_number(gl$Sigma)), 4))

weights_table = data.frame(ETF = etf,
                            Ledoit_Wolf = round(w_lw, 5),
                            Graph_Lasso = round(w_gl, 5))
write.csv(weights_table, "gmv_weights.csv", row.names = FALSE)

## 4. In-sample vs out-of-sample evaluation 
header(paste("Q4. FROBENIUS MSE, BIAS^2 AND VARIANCE  (", B, "replications )"))

# For D_b = Sigma_hat_b - Reference_b :
#   MSE      = mean ||D_b||_F^2
#   Bias^2   = ||mean(D_b)||_F^2
#   Variance = mean ||D_b - mean(D_b)||_F^2
#   so that MSE = Bias^2 + Variance (exactly)
#
# References:
#   In-sample     : MLE covariance of the TRAINING sample
#   Out-of-sample : MLE covariance of an INDEPENDENT test sample (n = 40)
#   Oracle        : the true Sigma (possible only in simulation)

estimators = c("MLE", "Ledoit_Wolf", "Graph_Lasso")
references = c("In_Sample", "Out_of_Sample", "Oracle_True_Sigma")

D = array(0, dim = c(p * p, B, length(estimators), length(references)),
           dimnames = list(NULL, NULL, estimators, references))

for (b in 1:B) {
  X_tr = mvrnorm(n, mu_true, Sigma_true)
  X_te = mvrnorm(n, mu_true, Sigma_true)
  S_tr = mle_cov(X_tr)
  S_te = mle_cov(X_te)
  
  est = list(MLE         = S_tr,
              Ledoit_Wolf = ledoit_wolf(X_tr)$Sigma,
              Graph_Lasso = glasso_cv(X_tr)$Sigma)
  ref = list(In_Sample = S_tr, Out_of_Sample = S_te,
              Oracle_True_Sigma = Sigma_true)
  
  for (e in estimators) for (r in references) D[, b, e, r] = est[[e]] - ref[[r]]
  if (b %% 50 == 0) cat("  completed replication", b, "of", B, "\n")
}

decompose = function(M) {
  mean_D = rowMeans(M)
  c(MSE      = mean(colSums(M^2)),
    Bias_Sq  = sum(mean_D^2),
    Variance = mean(colSums((M - mean_D)^2)))
}

results = do.call(rbind, lapply(references, function(r) {
  do.call(rbind, lapply(estimators, function(e) {
    v = decompose(D[, , e, r])
    data.frame(Reference = r, Estimator = e, MSE = v[["MSE"]],
               Bias_Sq = v[["Bias_Sq"]], Bias_Norm = sqrt(v[["Bias_Sq"]]),
               Variance = v[["Variance"]])
  }))
}))

stopifnot(all(abs(results$MSE - results$Bias_Sq - results$Variance) <=
                1e-10 * pmax(results$MSE, 1e-12)))

cat("\n")
print(format(results, digits = 4, scientific = TRUE), row.names = FALSE)
write.csv(results, "evaluation_results.csv", row.names = FALSE)
cat("\nMLE in-sample error is zero by construction (it is compared with itself).\n")
cat("This is overfitting, not accuracy: judge the estimators out of sample.\n")

# Are the MSE differences versus the MLE larger than Monte Carlo noise?
cat("\nPaired MSE difference vs MLE (negative = better than MLE):\n")
for (r in references[-1]) for (e in estimators[-1]) {
  d = colSums(D[, , e, r]^2) - colSums(D[, , "MLE", r]^2)
  cat(sprintf("  %-18s %-12s diff = % .3e   std.error = %.3e\n",
              r, e, mean(d), sd(d) / sqrt(B)))
}

## 5. Scree plot 
header("Q5. SCREE PLOT")
get_eig = function(M) eigen(M, symmetric = TRUE, only.values = TRUE)$values
E = cbind(True = get_eig(Sigma_true),
           MLE = get_eig(S),
           Ledoit_Wolf = get_eig(lw$Sigma),
           Graph_Lasso = get_eig(gl$Sigma))

floor_val = 1e-20                       # so that zeros can be drawn on a log axis
E_log = pmax(E, floor_val)

cols = c("black", "#D55E00", "#0072B2", "#009E73")
pchs = c(1, 16, 17, 15)
labs = c("True", "MLE", "Ledoit-Wolf", "Graphical Lasso")

scree_plot = function() {
  op = par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  on.exit(par(op))
  
  matplot(1:p, E, type = "b", lty = 1, pch = pchs, col = cols, cex = 0.7,
          xlab = "Eigenvalue index", ylab = "Eigenvalue",
          main = "Scree plot (linear scale)")
  legend("topright", labs, col = cols, pch = pchs, lty = 1, bty = "n")
  
  matplot(1:p, E_log, type = "b", lty = 1, pch = pchs, col = cols, cex = 0.7,
          log = "y", xlab = "Eigenvalue index", ylab = "Eigenvalue (log scale)",
          main = "Ill-conditioning (log scale)")
  abline(v = n - 0.5, lty = 2, col = "grey40")
  text(n - 1, 1e-10, "MLE rank limit\nn - 1 = 39", pos = 2, cex = 0.85)
  legend("bottomleft", labs, col = cols, pch = pchs, lty = 1, bty = "n")
}
scree_plot()


