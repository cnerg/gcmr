This directory contains simulations that only model depletion.
## infinite assemblies
To run a depletion simulation, two steps are necessary. First, navigate to the proper directory and build the desired model via
```
python make_gcmr_model.py -f FUEL_REP
```
where the choices for `FUEL_REP` are `"explicit"`, `"kernel_only"`, `"two_layer"`, or `"full_volume"`.

 The `-f` (fuel representation) is the only required flag, but user can override the defaults if desired for the following
- `--n_refl_axial` or `-nr` for the number of reflector layers
- `--n_act_axial` or `-na` for the number or core layers
- `--n_particles` or `-p` for the number of particles per batch
- `--n_inactive` or `-i` for the number of inactive cycles
- `--n_active` or `-a` for the number of active cycles

With these choices, OpenMC will generate the necessary XML files for transport. Next, navigate to the power subdirectory desired or create a new one. If a new power is desired, symlink to the depletion script `ln -s /path/to/deplete.py deplete.py`. To start the depletion simulation, run
```
mpiexec -np NUM_MPI_PROCS python deplete.py -np NUM_MPI_PROCS -pf POWER_FRACTION
```
Only the power fraction is required. It should be a number greater than zero and less than or equal to one. The more MPI processes used, the faster depletion will run, but it will also require more memory. Generally, it is best to pick the largest number memory will allow.

A script is provided to submit a job on INL's Bitterroot cluster. If you use this script, make sure to launch the simulation with the argument for power fraction. For example, the command
```
sbatch bitterroot_depletion.sh 0.5
```
from the correct directory would launch a depletion simulation on INL's Bitterroot cluster at 50% power.

If the simulation is a continuation of a previous simulation, add a `c` to the `sbatch` command at the end to trigger a continue run, which will pick up where the last simulation left off. For example
```
sbatch bitterroot_depletoin.sh 0.5 c
```
could be used to continue another 50% power simulation. The requirements for a continue run are 
- A previous simulation exists with a corresponding `depletion_results.h5` file in the directory the script is being run from
- The power level and timesteps for the already completed simulation match those in the beginning of the newly submitted script.

The simulation will then determine how many steps have already been completed and resume there.