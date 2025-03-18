#!/bin/sh

#SBATCH --partition=general      # default general (option short or hbm)
#SBATCH --time=0-168:00:00        # run time in days-hh:mm:ss (6 hours is the max for short, 7 days is the max for general)
#SBATCH --nodes=24               # number of job nodes (max is 168 nodes on general, 336 nodes on short)
#SBATCH --ntasks-per-node=1      # mpi ranks per node
#SBATCH --cpus-per-task=112      # threads per mpi rank
#SBATCH --wckey=moose            # project code
#SBATCH --error=inner.err.%J
#SBATCH --output=inner.txt.%J


module purge
module load py-openmc

export APPTAINERENV_OPENMC_CROSS_SECTIONS=~/cross_sections/endfb-viii.0-hdf5/cross_sections.xml
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

# make sure to launch this script with an argument for the power fraction so $1 evalutes to a number greater than 0 and less than or equal to 1
# if sbatch submitted with a c after the pf argument, then do a continue run
if [[ $2 == "c" ]]; then
    mpiexec -np ${SLURM_NNODES} python deplete.py -np ${SLURM_NNODES} -pf $1 -c
else
    mpiexec -np ${SLURM_NNODES} python deplete.py -np ${SLURM_NNODES} -pf $1
fi
