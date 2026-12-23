# Testing Dark Matter Halo Models Against Galaxy Rotation Curves

### Galactic Dynamics | Dark Matter Halo Modelling | Computational Astrophysics

[![Python](https://img.shields.io/badge/Python-3.x-blue.svg)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-Scientific%20Computing-013243.svg)](https://numpy.org/)
[![SciPy](https://img.shields.io/badge/SciPy-Optimization-8CAAE6.svg)](https://scipy.org/)
[![Matplotlib](https://img.shields.io/badge/Matplotlib-Visualization-orange.svg)](https://matplotlib.org/)
[![Research](https://img.shields.io/badge/Project-Computational%20Astrophysics-purple.svg)]()

## Overview

This project investigates the structure of galactic dark matter halos through the modelling and comparison of galaxy rotation curves.

It implements three widely studied dark matter density-profile models:

1. Navarro–Frenk–White (NFW) — centrally cusped dark matter halo.
2. Burkert — centrally cored dark matter halo.
3. Pseudo-isothermal — centrally cored dark matter halo.

The objective is to examine how different halo density distributions influence predicted galactic rotation velocities and how effectively these models reproduce a given rotation curve.

The computational framework combines dark matter halo modelling, baryonic mass contributions, nonlinear least-squares optimization, parameter estimation, and information-criterion-based model comparison.

A synthetic galaxy with an underlying Burkert dark matter halo is generated to investigate the ability of the different models to recover the underlying rotation-curve behaviour.

## Scientific Objectives

- Implement different theoretical dark matter halo profiles.
- Investigate the cusp-versus-core problem in galactic dynamics.
- Generate synthetic galaxy rotation-curve observations.
- Incorporate stellar disk, gas, and bulge contributions.
- Calculate theoretical circular velocities for competing halo models.
- Estimate halo parameters using nonlinear least-squares optimization.
- Compare competing models using chi-squared statistics and Bayesian Information Criterion (BIC).
- Examine the ability of cored and cusped profiles to reproduce galactic rotation curves.

## Theoretical Framework

### 1. Galaxy Rotation Curves

Galaxy rotation curves describe the orbital velocity of stars and gas as a function of galactocentric radius.

For a circular orbit:

\[
v_c(r)=\sqrt{\frac{GM(<r)}{r}}
\]

where:

- \(v_c(r)\) is circular velocity.
- \(G\) is the gravitational constant.
- \(M(<r)\) is the enclosed mass within radius \(r\).

The observed rotation curves of many galaxies exhibit approximately flat outer velocity profiles.

This behaviour motivates the investigation of additional gravitational contributions from dark matter halos.

### 2. Navarro–Frenk–White Halo

The NFW profile describes a centrally cusped dark matter distribution.

Its density profile is:

\[
\rho_{\mathrm{NFW}}(r)=
\frac{\rho_s}
{(r/r_s)(1+r/r_s)^2}
\]

where:

- \(\rho_s\) is the characteristic density.
- \(r_s\) is the characteristic scale radius.

The enclosed mass is:

\[
M(r)=4\pi\rho_s r_s^3
\left[
\ln(1+x)-\frac{x}{1+x}
\right]
\]

where \(x=r/r_s\).

The implementation evaluates its halo velocity contribution using:

\[
v_{\mathrm{NFW}}^2(r)=
v_0^2
\frac{\ln(1+x)-x/(1+x)}{x}
\]

### 3. Burkert Halo

The Burkert profile describes a cored dark matter distribution with approximately constant central density.

Its density profile is:

\[
\rho_{\mathrm{B}}(r)=
\frac{\rho_0}
{(1+r/r_c)[1+(r/r_c)^2]}
\]

where:

- \(\rho_0\) is the central density.
- \(r_c\) is the core radius.

The corresponding enclosed mass is:

\[
M(r)=\pi\rho_0r_c^3
\left[
\ln(1+x^2)+2\ln(1+x)-2\tan^{-1}(x)
\right]
\]

The implemented halo velocity contribution is:

\[
v_{\mathrm{B}}^2(r)=
v_0^2
\frac{
\ln(1+x)+\frac{1}{2}\ln(1+x^2)-\tan^{-1}(x)
}{x}
\]

### 4. Pseudo-Isothermal Halo

The pseudo-isothermal profile provides another cored halo model:

\[
\rho_{\mathrm{ISO}}(r)=
\frac{\rho_0}{1+(r/r_c)^2}
\]

Its enclosed mass is:

\[
M(r)=4\pi\rho_0r_c^3
\left[
x-\tan^{-1}(x)
\right]
\]

The corresponding implemented velocity contribution is:

\[
v_{\mathrm{ISO}}^2(r)=
v_0^2
\left[
1-\frac{\tan^{-1}(x)}{x}
\right]
\]

For all three implementations, \(x=r/r_s\) or \(r/r_c\), as appropriate.

## Baryonic Contributions

Galactic rotation curves are influenced by both dark matter and ordinary matter.

The model includes contributions from:

- Stellar disk.
- Interstellar gas.
- Central bulge.

The total squared circular velocity is constructed as:

\[
v_{\mathrm{total}}^2(r)=
v_{\mathrm{gas}}^2+
\Upsilon_d v_{\mathrm{disk}}^2+
1.4\Upsilon_d v_{\mathrm{bulge}}^2+
v_{\mathrm{halo}}^2
\]

where \(\Upsilon_d\) is the stellar mass-to-light scaling parameter.

The implementation uses the gas contribution in its signed-velocity form and includes a factor of 1.4 for the bulge term.

This framework allows the different halo profiles to be compared while accounting for the contributions of visible matter.

## Computational Methodology

### 1. Synthetic Galaxy Generation

A synthetic galaxy is generated with an underlying Burkert halo.

The simulation generates:

- 30 radial measurement positions.
- Radial coverage from 0.5 to 20 kpc.
- Synthetic rotation velocities.
- Gaussian observational noise.
- Velocity uncertainties of 4 km/s.

The synthetic model includes stellar disk and gas contributions, with the bulge contribution set to zero.

This provides a controlled test of how different halo profiles reproduce an underlying cored dark matter distribution.

### 2. Nonlinear Least-Squares Optimization

The three halo models are independently fitted to the rotation-curve data using SciPy's `least_squares` optimizer.

The fitted parameters are:

\[
\theta=(v_0,r_s,\Upsilon_d)
\]

where:

- \(v_0\) is the halo velocity normalization.
- \(r_s\) represents the halo scale or core radius.
- \(\Upsilon_d\) is the stellar mass-to-light scaling parameter.

The fitting procedure includes:

- Parameter bounds.
- Multiple initial scale-radius guesses.
- Observational uncertainty weighting.
- A Gaussian prior on the mass-to-light scaling parameter.

The adopted prior is:

\[
\Upsilon_d=0.5\pm0.15
\]

Multiple starting values are used to reduce sensitivity to the initial optimization conditions.

### 3. Statistical Model Comparison

The goodness of fit is evaluated using the chi-squared statistic:

\[
\chi^2=
\sum_{i=1}^{N}
\left(
\frac{v_{\mathrm{obs},i}-v_{\mathrm{model},i}}
{\sigma_i}
\right)^2
+
\left(
\frac{\Upsilon_d-0.5}{0.15}
\right)^2
\]

The implementation also calculates:

\[
\mathrm{BIC}=\chi^2+k\ln N
\]

where:

- \(k=3\) is the number of fitted parameters.
- \(N\) is the number of rotation-curve measurements.

The relative BIC is calculated as:

\[
\Delta\mathrm{BIC}_i=
\mathrm{BIC}_i-\mathrm{BIC}_{\mathrm{min}}
\]

Lower BIC values indicate a preferred model under this adopted statistical comparison.

## Results and Visualizations

The generated rotation-curve plot compares the three theoretical halo models with synthetic observational measurements.

### Rotation Curve Comparison

The visualization includes:

- NFW cusped halo prediction.
- Burkert cored halo prediction.
- Pseudo-isothermal cored halo prediction.
- Synthetic observational velocity measurements.
- Associated observational uncertainty bars.

The underlying synthetic galaxy is constructed using a Burkert halo.

The resulting comparison illustrates how different central density structures influence the predicted rotation velocities.

### Physical Interpretation

**NFW profile:** Represents a cusped central density distribution and provides a theoretical comparison motivated by cosmological dark matter halo simulations.

**Burkert profile:** Represents a central density core and is used as the underlying halo model in the synthetic experiment.

**Pseudo-isothermal profile:** Provides an alternative cored density distribution for comparison with the Burkert and NFW models.

The outer rotation curves approach approximately flat velocities, while the inner regions exhibit more pronounced differences between the halo profiles.

The exercise demonstrates the importance of the inner rotation-curve shape when investigating the central structure of dark matter halos.

## Technologies and Libraries

| Technology | Application |
|---|---|
| Python | Scientific programming |
| NumPy | Numerical calculations and array operations |
| SciPy | Nonlinear least-squares optimization |
| Matplotlib | Rotation-curve visualization |

## Installation

Clone the repository:

```bash
git clone https://github.com/srikth/Testing-Dark-Matter-Halo-Models-Against-Galaxy-Rotation-Curves.git
```

Navigate into the project directory:

```bash
cd Testing-Dark-Matter-Halo-Models-Against-Galaxy-Rotation-Curves
```

Install the dependencies:

```bash
pip install numpy scipy matplotlib
```

## Execution

Run the simulation:

```bash
python main.py
```

The program:

1. Generates the synthetic galaxy if no external dataset is supplied.
2. Calculates the rotation curves for the three halo models.
3. Fits the halo parameters using nonlinear least squares.
4. Evaluates chi-squared and BIC statistics.
5. Prints the fitted model parameters and comparison statistics.
6. Generates and saves the rotation-curve visualization.

The generated figure is saved as:

```text
rotation_curve_fit.png
```

### Using
