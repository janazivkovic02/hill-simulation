# Simulations for the Hill estimator in R^d

R code for the simulations for internship on topic of *Slowly varying functions with
remainder in R^d*.

The simulations study the error of the Hill estimator in all directions at once,
in dimensions 2, 3 and 5. They check:

1. **Rate:** how fast the error decreases with the sample size.
2. **Threshold:** how the error depends on the threshold.
3. **Direction:** how the bias changes with the direction.

## How to run

You need R, with no extra packages. Run this in the folder with the scripts:

```bash
Rscript hill_simulate.R              # all three simulations
Rscript hill_simulate.R direction    # only one: rate, threshold or direction
Rscript hill_figures.R               # figures, after the simulations
```

Results are saved in `results/`, and the figures as PDF files in this folder.
The seeds are fixed, so the numbers can be reproduced. All three simulations
together took about 1.5 hours on 14 cores; the number of cores is `n_cores` at
the top of `hill_simulate.R`.