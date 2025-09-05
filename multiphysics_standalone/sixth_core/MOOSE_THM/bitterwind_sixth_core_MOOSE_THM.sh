#!/bin/sh

#SBATCH --partition=short                     # default general (options: general, short, hbm)
#SBATCH --time=0-06:00:00                      # run time in days-hh:mm:ss (6 hours max for short, 168 hours max for general)
#SBATCH --nodes=32                            # number of job nodes (max is 168 nodes on general, 336 nodes on short)
#SBATCH --ntasks-per-node=1                   # mpi ranks per node
#SBATCH --cpus-per-task=112                    # threads per mpi rank
#SBATCH --wckey=edu_res                       # project code
#SBATCH --error=sixth_core_MOOSE_THM.err.%J   # job error file
#SBATCH --output=sixth_core_MOOSE_THM.txt.%J  # job output file


module purge
module load use.moose cardinal-openmpi
JOB_DIR=${PWD}

mpiexec -np ${SLURM_NNODES} cardinal-opt -i ${JOB_DIR}/solid_main.i --n-threads=${SLURM_CPUS_PER_TASK}