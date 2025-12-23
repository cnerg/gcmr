#!/bin/sh

#SBATCH --partition=short              # default general (options: general, short, hbm)
#SBATCH --time=0-01:30:00              # run time in days-hh:mm:ss (6 hours max for short, 168 hours max for general)
#SBATCH --nodes=1                      # number of job nodes (max is 168 nodes on general, 336 nodes on short)
#SBATCH --ntasks-per-node=112          # mpi ranks per node
#SBATCH --cpus-per-task=1              # threads per mpi rank
#SBATCH --wckey=edu_res                # project code
#SBATCH --error=setup_inputs.err.%J    # job error file
#SBATCH --output=setup_inputs.txt.%J   # job output file

module purge
module load py-openmc use.moose cardinal-openmpi
export APPTAINERENV_OPENMC_CROSS_SECTIONS=~/cross_sections/endfb-viii.0-hdf5/cross_sections.xml
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

base_path=/scratch/groslewi/cnerg/gcmr/multiphysics_depletion/BOL_mp_depl
build_script_path=/scratch/groslewi/cnerg/gcmr/multiphysics_standalone/sixth_core

# note that you must provide a list of angles to build
for angle in "$@"; do
  echo "setting up for drum angle ${angle}"
  mkdir -p "${base_path}"/"${angle}" && cd "${base_path}"/"${angle}"
  python "${build_script_path}"/make_sixth_core.py -r "${angle}"
  cardinal-opt -i solid_mesh.i alpha="${angle}" --mesh-only --n-threads=${SLURM_CPUS_PER_TASK}
  cardinal-opt -i fluid_mesh.i alpha="${angle}" --mesh-only --n-threads=${SLURM_CPUS_PER_TASK}
done