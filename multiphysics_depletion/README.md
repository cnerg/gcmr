# GCMR multiphysics and depletion simulations
This directory houses all simulations that run depletion with some degree of multiphysics involved. The `BOL_mp_depl` directory contains simulations in which an OpenMC/MOOSE/THM simulation is conducted at the beginning of life (BOL) followed by a depletion simulation which uses those multiphysics temperature and density solutions for transport. Within the `BOL_mp_depl` directory, there is a `theta_crit_depl` directory where the critical depletion simulation with control drum angle proscribed by interpolating the individual simulations in the angle subdirectories of the `BOL_mp_depl`. 

 The `mp_crit_search_depl` directory contains simulations in which a mutliphysics search-for-keff is conducted before every depletion step.

## BOL_mp_depl
Each subdirectory contains a drum angle for a BOL muiltiphysics simulations. Then, the multiphysics solutions inform a depletion simulation at each drum angles to create an interpolation table of eigenvalue versus drum angle over burnup. This table can then be used to predict a critical-drum angle versus burnup history to estimate a near-critical depleiton strategy.

## BOL_mp_depl/theta_crit_depl
In order to get this simulation to run, there must be a `fuel_fill_list.npy` and `poison_fill_list.npy` file that is produced from `zone_and_deplete.py`, as well as the individual properties files that were produced from the multiphysics simulations at BOL.