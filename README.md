# Grade-specific quantile regression simulation

`pm2_5.R` compares four methods for estimating student-specific outcome quantiles across grades. The script generates synthetic data with one random intercept per student and grade-specific effects on the mean and residual variance. Because the generating parameters are known, each estimator can be compared with the true conditional quantiles.

## Methods

| Method | Description |
| --- | --- |
| Naive | Estimates each quantile using posterior mean parameters and the estimated student intercept. |
| Corrected | Adjusts the student intercept and residual variance using information across grades. |
| QRSubsets | Selects a predictor subset for each grade and quantile, then applies the student-level correction. |
| rqPen | Fits adaptive-LASSO quantile regression separately by grade after subtracting estimated student intercepts. |

The default design has three grades, 20 predictors and seven quantiles ranging from 0.01 to 0.99. The first six predictors affect both the mean and the residual scale.

## Requirements

Place `pm2_5.R` and `simulation_v1_f.stan` in the R working directory. The script compiles the Stan model at startup, so a working RStan C++ toolchain is required. 

```r
install.packages(c("tidyverse", "MASS", "rqPen", "rstan", "devtools"))
devtools::install_github("jfeldman396/QRSubsets")
```

## Run one replication

In RStudio, run the setup and function definitions through the end of `make_metric_boxplot()`, stopping before **Example usage**. Sourcing the entire script starts the full simulation. The following example fits the median for 300 students.

```r
one <- run_one_sim(
  N_val = 300, sigma_a_val = 10, p = 8,
  TAU = 0.50, seed = 123
)

subset(one$calibration, grade == 1 & split == "test")
subset(one$selection, grade == 1)
```

## Full study and outputs

The full study runs 200 replications per setting. It varies sample size (1,000, 2,000 or 5,000 students) and random-intercept standard deviation (5, 15 or 20) in separate experiments. The two output files are `sim_N_200_train_test.rds` and `sim_sigma_a_200_train_test.rds`.

Before running `Rscript pm2_5.R`, update the final plotting example to read `sim_N_200_train_test.rds`. The current example looks for `sim_N_200_test.rds`.

Results include empirical calibration, mean quantile check loss and variable-selection rates. Calibration is the fraction of responses at or below the estimated quantile. For example, at `tau = 0.90`, the target fraction is 0.90. See plots for an example of test check loss and test calibration under different settings considered.

**Interpreting the test split.** The default split assigns 80% of students to training and 20% to testing. Stan fits each split using that split's observed outcomes, and QRSubsets repeats subset selection on the test split. The rqPen coefficients come from training, but its test predictions use student intercepts estimated from test outcomes. These details matter when interpreting the reported test metrics.
