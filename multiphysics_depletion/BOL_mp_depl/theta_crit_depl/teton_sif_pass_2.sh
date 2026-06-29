#!/bin/bash

#SBATCH --partition=general            # default general (options: general, short, hbm)
#SBATCH --time=0-24:00:00             # run time in days-hh:mm:ss (6 hours max for short, 168 hours max for general)
#SBATCH --nodes=12                     # number of job nodes (mpi ranks) 
#SBATCH --ntasks-per-node=1            # mpi ranks per node
#SBATCH --cpus-per-task=384            # cpus per mpi rank
#SBATCH --wckey=edu_res                # project code
#SBATCH --mem=0                        # full memory of node
#SBATCH --error=pass_2_reflective.err.%J   # job error file
#SBATCH --output=pass_2_reflective.txt.%J  # job output file

module load container-mpich

export PYTHONUNBUFFERED=1
export OPENMC_CROSS_SECTIONS=~/cross_sections/endfb-viii.0-hdf5/cross_sections.xml
srun apptainer exec /home/groslewi/py-openmc_HDF5v1.10.8.sif python run_interpolated_critical_depletion.py -bp /scratch/groslewi/cnerg/gcmr/multiphysics_depletion/BOL_mp_depl/
