#!/bin/bash

#SBATCH --partition=general               # default general (options: general, short, hbm)
#SBATCH --time=0-19:00:00                 # run time in days-hh:mm:ss (6 hours max for short, 168 hours max for general)
#SBATCH --nodes=6                                  # number of job nodes (mpi ranks)
#SBATCH --ntasks-per-node=1                        # mpi ranks per node
#SBATCH --cpus-per-task=384                        # cpus per mpi rank
#SBATCH --wckey=mrxtr                              # project code
#SBATCH --mem=0                                    # full memory of node
#SBATCH --error=zone_and_deplete_from_sif.err.%J   # job error file
#SBATCH --output=zone_and_deplete_from_sif.txt.%J  # job output file

module purge
module load container-mpich

INPUTS_DIR=${PWD}
export PYTHONUNBUFFERED=1
export OPENMC_CROSS_SECTIONS=/scratch/groslewi/cross_sections/endfb-viii.0-hdf5/cross_sections.xml
srun apptainer exec /scratch/groslewi/py-openmc_a533fcd_HDF5v1.10.8_1.sif python ${INPUTS_DIR}/../zone_and_deplete.py