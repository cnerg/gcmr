# GCMR Cardinal simulations (OpenMC/MOOSE/THM)
This directory houses a Cardinal mulitphysics simulation of the gcmr, with specification [here for the full core](https://mooseframework.inl.gov/virtual_test_bed/microreactors/gcmr/GCMR_Core_Neutronics.html). It couples OpenMC for neutron transport, MOOSE's Heat Transfer Module for solid heat conduction, and THM for 1D fluid flow.

## Infinite Assembly Models
The `infinite_assemblies` directory houses multiphysics simulations for each of the different types of assemblies in the full-core GCMR (`inner`, `middle`, `outer`). Their designs are specified in the September 30, 2024 ANL report Assessment and validation of NEAMS tools for high-fidelity multiphysics transient modeling of microreactors," as well as on the VTB.

## Sixth Core Assembly Model
The `sixth_core` directory houses a multiphysics simulation modeling $\frac{1}{6}$ th of the full-core, taking advantage of rotational symmetry.