#!/bin/sh

#SBATCH --partition=general                   # default general (options: general, short, hbm)
#SBATCH --time=0-168:00:00                    # run time in days-hh:mm:ss (6 hours max for short, 168 hours max for general)
#SBATCH --nodes=32                            # number of job nodes (max is 168 nodes on general, 336 nodes on short)
#SBATCH --ntasks-per-node=1                   # mpi ranks per node
#SBATCH --cpus-per-task=112                   # cpus per mpi rank
#SBATCH --wckey=edu_res                       # project code
#SBATCH --error=sixth_core.err.%J             # job error file
#SBATCH --output=sixth_core.txt.%J            # job output file


module purge
module load use.moose cardinal-openmpi
JOB_DIR=${PWD}
export APPTAINERENV_OPENMC_CROSS_SECTIONS=~/cross_sections/endfb-viii.0-hdf5/cross_sections.xml
let NUM_THREADS=2*${SLURM_CPUS_PER_TASK} # hyper threading

mpiexec -np ${SLURM_NNODES} cardinal-opt -i ${JOB_DIR}/openmc.i --n-threads=${NUM_THREADS}