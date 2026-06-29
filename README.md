# Ising model in 2D under a spatially uniform, time-dependent random magnetic field

This repository contains the computer codes used to generate the results presented in the article *Barrier crossing in a two-state system: Effect of bias and stochastic fields*. 

The simulations study a two-dimensional Ising model with periodic boundary conditions, driven by a spatially uniform but time-dependent stochastic magnetic field.

## Contents

- `HistogramsMagnetization.f90`: computes the stationary probability distribution of the magnetization, $P(m)$.

- `EscapeTimes.f90`: computes the mean first-passage (or escape) time from a fully ordered state.

- `dranxor.f90`: pseudo-random number generator used in all simulations.

## Compilation

All codes were compiled and tested with Intel Fortran Compiler:

   ifort (IFORT) 2021.10.0 20230609

The following compilation command was used: 

  ifort program_name.f90 dranxor.f90 -O3 -no-prec-div -fp-model fast=2 -march=sandybridge -mtune=core-avx2 -o program_name.x
  
## How to cite

If you use these numerical codes in your research, please cite:

> *Barrier crossing in a two-state system: Effect of bias and stochastic fields*
> 
> Sara Oliver-Bonafoux, Raúl Toral, and Amitabha Chakrabarti


