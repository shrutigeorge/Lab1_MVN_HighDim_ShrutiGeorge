# High-Dimensional Markowitz Portfolio Optimisation

## Project Overview

This project studies a problem that can occur when building investment
portfolios using the **Markowitz Mean-Variance Optimisation** method.

Imagine an investment firm managing **50 sector-specific ETFs**, but
having only **40 months of historical return data**. The firm needs to
estimate how the ETFs move together to calculate portfolio risk.
However, there are more assets than observations (`p > n`), which makes
the usual covariance estimate singular and difficult to invert.

The project demonstrates this problem and compares two methods that can
produce more stable covariance estimates:

-   **Ledoit-Wolf Shrinkage**
-   **Graphical Lasso**

The analysis is performed in R using simulated ETF returns.

## The Scenario
You are hired as a Quantitative Data Architect for a boutique investment firm. The firm manages
a portfolio of p = 50 sector-specific ETFs. You are given n = 40 months of historical returns.
The portfolio manager wants to use Markowitz Mean-Variance Optimization to allocate funds, which
requires calculating the inverse of the covariance matrix (Σ).
However, because p > n, the classical Maximum Likelihood Estimator (MLE) of the covariance matrix
is singular. The traditional optimization model has crashed.

  Item                                                Value
  ------------------------- -------------------------------
  Number of ETFs (`p`)                                   50
  Number of months (`n`)                                 40
  Monte Carlo repetitions                               200
  Main issue                  More assets than observations

The returns are simulated using a common market factor, five sector
factors, and individual ETF noise. This creates a simple example of how
assets may be related in a financial market.

> **Note:** The dataset is simulated for this project. It is not actual
> historical ETF market data.

## What the Project Does

### 1. Simulates ETF Returns

A multivariate normal model is used to generate monthly returns for 50
ETFs over 40 months.

The resulting return matrix has **50 rows (ETFs) and 40 columns
(months)**. Returns are stored as decimals, so `0.02` represents a 2%
return and `-0.03` represents a 3% loss.

### 2. Shows Why the Classical Covariance Estimate Fails

Markowitz portfolio optimisation requires the covariance matrix to be
inverted.

The sample covariance matrix is **50 × 50**, but it is estimated from
only 40 observations. After centering the data, its maximum possible
rank is:

\[ n - 1 = 40 - 1 = 39 \]

The simulation produced these results:

  Measure                                               Result
  ----------------------------- ------------------------------
  Number of assets                                          50
  Maximum possible rank                                     39
  Observed rank                                             39
  Zero eigenvalues                                          11
  Reciprocal condition number     Approximately `2.90 × 10⁻¹⁹`

This means the covariance matrix is singular and cannot be reliably
inverted. As a result, the standard calculation of minimum-variance
portfolio weights fails.

Small changes to the estimated covariance matrix can also produce
extremely large portfolio weights. This can lead to unrealistic levels
of borrowing and short-selling.

### 3. Applies Regularisation Methods

To address the problem, the project uses two regularised covariance
estimators.

**Ledoit-Wolf Shrinkage**

This method moves the sample covariance estimate towards a simpler, more
stable target. It reduces the effect of estimation noise and helps
produce an invertible matrix.

-   Estimated shrinkage intensity: **0.0943**

**Graphical Lasso**

This method estimates a sparse precision matrix (the inverse covariance
matrix). It applies a penalty to reduce weak relationships and produce a
more structured estimate.

-   Cross-validated penalty: **0.1496**

Both methods produce covariance estimates that can be used to calculate
portfolio weights.

### 4. Compares Portfolio Results

The project calculates Global Minimum Variance (GMV) portfolio weights
using the regularised estimates. It also compares them with an
equal-weight portfolio and an oracle portfolio based on the known
simulated covariance matrix.

  Portfolio method                   Gross leverage   True monthly volatility
  -------------------------------- ---------------- -------------------------
  Ledoit-Wolf                                4.2444                     2.92%
  Graphical Lasso                            3.0271                     2.65%
  Equal Weight                               1.0000                     3.66%
  Oracle (known true covariance)             3.4593                     2.29%

**What this tells us:**

-   The Ledoit-Wolf and Graphical Lasso estimates both allow the
    portfolio weights to be calculated.
-   In this simulation, Graphical Lasso gives lower true volatility and
    lower gross leverage than Ledoit-Wolf.
-   The equal-weight portfolio is a simple benchmark and does not
    require covariance matrix inversion.
-   The oracle portfolio is an ideal benchmark because it uses the true
    covariance matrix, which would not normally be known in a real
    investment setting.

Gross leverage is the sum of the absolute portfolio weights. A higher
value indicates a larger combined exposure, including short positions.

### 5. Evaluates Covariance Estimation

The project runs **200 Monte Carlo repetitions** and compares the
estimators using Mean Squared Error (MSE), bias, and variance.

The results show a bias-variance trade-off:

-   Regularisation can reduce estimation variance.
-   However, it can introduce additional bias.
-   A regularised method does not automatically have the lowest MSE in
    every simulation.

In this experiment, the MLE had the lowest MSE in the direct
true-covariance comparison, while Graphical Lasso had the lowest
variance. This does **not** mean the MLE solves the portfolio
optimisation problem: its covariance estimate is still singular when
there are more assets than observations.

### 6. Uses Scree Plots to Visualise the Problem

The eigenvalue plots show the difference between the covariance
estimates.

-   The MLE eigenvalues fall to approximately zero after the 39th
    non-zero dimension.
-   Ledoit-Wolf and Graphical Lasso produce positive eigenvalues across
    all 50 dimensions.
-   This visually confirms why the classical estimate is singular and
    why regularisation helps.

## Main Conclusion

When the number of assets is greater than the number of observations,
the classical sample covariance matrix may be singular. In this example,
50 ETFs are estimated using only 40 months of returns, so the covariance
matrix has rank 39 and cannot be reliably inverted.

Ledoit-Wolf Shrinkage and Graphical Lasso provide more stable covariance
estimates, allowing minimum-variance portfolio weights to be calculated.
The results also show that portfolio stability and covariance estimation
accuracy are not exactly the same thing: the best method can depend on
whether we are evaluating portfolio risk, leverage, bias, variance, or
overall MSE.

**Overall, the project demonstrates why regularised covariance
estimation is useful in high-dimensional portfolio optimisation.**

## Tools and Packages

-   **R**
-   `MASS` -- multivariate normal simulation
-   `glasso` -- Graphical Lasso estimation

## How to Run

1.  Install R and RStudio.

2.  Install the required packages:

    ``` r
    install.packages("MASS")
    install.packages("glasso")
    ```

3.  Open the R script in RStudio.

4.  Run the script to reproduce the simulation, covariance estimates,
    portfolio comparisons, Monte Carlo evaluation, and scree plots.

## Important Limitations

-   The returns are simulated and do not represent actual ETF
    performance.
-   The experiment uses one particular factor structure and simulation
    setup.
-   Results may change with different random samples and model
    assumptions.
-   The oracle portfolio is only a benchmark because the true covariance
    matrix is known only in the simulation.
-   The portfolio calculations allow short-selling; practical investment
    constraints may produce different weights.
-   The results are for educational and statistical analysis, not
    investment recommendations.
