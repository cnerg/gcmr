This directory contains simulations that only model depletion.
## infinite assemblies
To run a depletion simulation, two steps are necessary. First, go to the "inf_assemblues" directory build the desired model via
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

With these choices, OpenMC will make a directory for the given FUEL_REP is necessary, and generate the necessary XML files for transport. Next, navigate to the power subdirectory desired or create a new one. If a new power is desired, symlink to the depletion script `ln -s /path/to/deplete.py deplete.py`. To start the depletion simulation, run
```
mpiexec -np NUM_MPI_PROCS python deplete.py -np NUM_MPI_PROCS -pf POWER_FRACTION
```
Only the power fraction is required. It should be a number greater than zero and less than or equal to one. The more MPI processes used, the faster depletion will run, but it will also require more memory. Generally, it is best to pick the largest number memory will allow.

A script is provided to submit a job on INL's Bitterroot cluster. If you use this script, it is not necessary to make new directories for each power level.  This script can be launched from this directory with arguments for the FUEL_REP and the POWER_PERCENT, where the POWER_PERCENT is a value between 0 and 100.  This script will make the necessary directory and launch the depletion script with the appropriate power level from that directory.
```
sbatch bitterroot_depletion.sh kernel_only 50
```
would launch a depletion simulation on INL's Bitterroot cluster for the kernel_only representation at 50% power.

If the simulation is a continuation of a previous simulation, add a `c` to the `sbatch` command at the end to trigger a continue run, which will pick up where the last simulation left off. For example
```
sbatch bitterroot_depletion.sh two_layer 50 c
```
could be used to continue another 50% power simulation. The requirements for a continue run are 
- A previous simulation exists with a corresponding `depletion_results.h5` file in the directory the script is being run from
- The power level and timesteps for the already completed simulation match those in the beginning of the newly submitted script.

The simulation will then determine how many steps have already been completed and resume there.