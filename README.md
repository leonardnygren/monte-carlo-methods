# Monte Carlo Methods

A collection of MATLAB projects exploring **Monte Carlo simulation, variance reduction, sequential importance sampling, and particle filtering**. The projects apply probabilistic and statistical methods to problems in renewable energy, combinatorics, and stochastic population modelling.

Originally developed as coursework for *Monte Carlo and Empirical Methods for Stochastic Inference* at **Lund University**, with subsequent revisions for portfolio presentation.

## Projects

### 1. [Monte Carlo Simulation of Wind Power](./monte-carlo-wind-power/)

Estimates electricity generation from a **Vestas V164 wind turbine** using Weibull models for wind speed. The analysis compares standard Monte Carlo with several variance-reduction techniques to improve estimation precision.

**Topics covered:**
- Monte Carlo estimates and approximate 95% confidence intervals
- Conditional sampling, control variates, importance sampling, and antithetic sampling
- Expected power production, capacity factor, and availability factor
- Dependence between two turbines' wind speeds, including joint production and covariance

See the [wind-power project folder](./monte-carlo-wind-power/) for its MATLAB implementation, report, and detailed documentation.

### 2. [Sequential Monte Carlo: Self-Avoiding Walks and Particle Filtering](./sequential-monte-carlo/)

Explores **sequential Monte Carlo (SMC)** through two applications: counting self-avoiding walks on integer lattices and reconstructing a hidden population process from noisy observations.

**Topics covered:**
- Naive random-walk simulation, sequential importance sampling (SIS), and SIS with resampling (SISR)
- Effective sample size (ESS) and systematic resampling
- Estimation of self-avoiding walk counts and asymptotic parameters through regression
- Particle filtering for a hidden Markov model, including pointwise uncertainty intervals

See the [sequential Monte Carlo project folder](./sequential-monte-carlo/) for its MATLAB implementation, report, and detailed documentation.

## Methods and tools

- **Language:** MATLAB
- **Statistical methods:** Monte Carlo estimation, confidence intervals, variance reduction, importance sampling, sequential Monte Carlo, particle filtering, and regression
- **Mathematical modelling:** Weibull distributions, dependent random variables, self-avoiding walks, and hidden Markov models

## Repository structure

```text
monte-carlo-methods/
├── README.md
├── monte-carlo-wind-power/
└── sequential-monte-carlo/
```

Each project is self-contained. Open its folder for the source code, any required data files, and instructions for running the analyses. MATLAB toolbox requirements may differ by project.

## Attribution

The original course assignments and reports were completed collaboratively by **Leonard Nygren and Ruolin Wang**. The repository presents the projects and subsequent revisions as part of a quantitative programming and statistical modelling portfolio.
