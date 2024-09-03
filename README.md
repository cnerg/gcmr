# Gas-Cooled Microreactor
This repository contains models of the [Virtual Test Bed GCMR](https://mooseframework.inl.gov/virtual_test_bed/microreactors/gcmr/) using Open Source Software. The directories are organized by simulation type, i.e. which physics are modeled.

## Standalone Depletion
Contains an OpenMC depletion model of the GCMR for both the infinite assembly and full core. The assembly simulations have subdirectories that all model the GCMR with different representation of the TRISO fuel: fully explicit, two-layer TRISO, kernel-only, and full volume homogenization

## Standalone Multiphysics
Contains a Cardinal multiphysics model (OpenMC-MOOSE-THM coupling) for both the infinite assembly and full core.

## Coupled Multiphysics + Depletion
Contains a Cardinal model with coupled multiphysics-depletion modeling for both infinite assembly and full core.