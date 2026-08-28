# GCMR Cardinal simulations (OpenMC/MOOSE/THM)
This directory houses a Cardinal mulitphysics simulation of the gcmr, with specification [here for the full core](https://mooseframework.inl.gov/virtual_test_bed/microreactors/gcmr/GCMR_Core_Neutronics.html). It couples OpenMC for neutron transport, MOOSE's Heat Transfer Module for solid heat conduction, and THM for 1D area-averaged thermal hydraulics.

## Infinite Assembly Models
The `infinite_assemblies` directory houses multiphysics simulations for each of the different types of assemblies in the full-core GCMR (`inner`, `middle`, `outer`). Their designs are specified in the September 30, 2024 ANL report Assessment and validation of NEAMS tools for high-fidelity multiphysics transient modeling of microreactors," as well as on the VTB.

## Sixth Core Assembly Model
The `sixth_core` directory houses a multiphysics simulation modeling $\frac{1}{6}$ th of the full-core, taking advantage of rotational symmetry.

## Multiphysics Criticality Search
The `crit_search` directory contains an input file `multiphysics_crit_search.i` that `!include ../sixth_core/openmc.i` and adds the extra syntax to do a critiality search. There are instructions for how to navigate the `geometry.xml` input file to find necessary `cell_ids` to rotate the drums to search for k=1. Note that the rotation has to be about the z-axis since the drum cylinders are defined as `openmc.ZCylinder`s and rotated to align with the y-axis horizontal flow. Any re-definition of a paramter uses MOOSE's `:=` syntax. Be aware that anything not overwritten will be exactly as it appears in `openmc.i`, so make sure that that file is updated appropriately if needed.