#!/bin/bash

#SBATCH --partition=general               # default general (options: general, short, hbm)
#SBATCH --time=0-24:00:00                 # run time in days-hh:mm:ss (6 hours max for short, 168 hours max for general)
#SBATCH --nodes=6                         # number of job nodes (mpi ranks) 
#SBATCH --ntasks-per-node=1               # mpi ranks per node
#SBATCH --cpus-per-task=384               # cpus per mpi rank
#SBATCH --wckey=edu_res                   # project code
#SBATCH --mem=0                           # full memory of node
#SBATCH --error=zone_and_deplete.err.%J   # job error file
#SBATCH --output=zone_and_deplete.txt.%J  # job output file

module load aocc/5.1.0-gcc13-gnpi
module load cray-mpich/9.0.1-aocc5-nqex
module load py-openmc/0.15.3-aocc5-cmpc9-7wls
module load py-endf/0.1.12-aocc5-jhro

# launch the script from the directory containing the XML, which should be in a drum angle directory within BOL_MP_DEPL (zone_and_deplete.py is one level up)
INPUTS_DIR=${PWD}
export PYTHONUNBUFFERED=1
export OPENMC_CROSS_SECTIONS=~/cross_sections/endfb-viii.0-hdf5/cross_sections.xml
srun --mpi=cray_shasta python ${INPUTS_DIR}/../zone_and_deplete.py