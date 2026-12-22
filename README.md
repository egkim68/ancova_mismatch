# ancova_mismatch

Code and results for "Errors That Grow With Sample Size: Hypothesis and Variance Mismatch in Analysis of Covariance."

- `explore_ancova.R`, `explore_ancova_ext.R`, `scaling_ancova.R`: the simulations (confirmatory run, extension, scaling experiment)
- `analysis.R`: the reported results, from the saved output
- `analytic.R`: the exact calculations for normal errors
- `example_salaries.R`: the applied example in the Supplementary Material
- `validate_ancova.R`, `validate_python_ancova.py`: checks against base R, car, and statsmodels
- `output/`: saved results
- `docs/PROTOCOL_ancova_v1.md`: the protocol, fixed before the confirmatory run

R 4.3.3 with car 3.1.2. To rerun a simulation (several hours):

    Sys.setenv(SIM_OUTPUT_ROOT = "output", SIM_MODE = "full", SIM_SEED = "8419"); source("explore_ancova.R")
    Sys.setenv(SIM_OUTPUT_ROOT = "output", SIM_MODE = "ext", SIM_SEED = "7207"); source("explore_ancova_ext.R")
    Sys.setenv(SIM_OUTPUT_ROOT = "output", SC_REPS = "500", SC_DESIGNS = "20", SC_SEED = "9300000"); source("scaling_ancova.R")
