#!/bin/sh

#SBATCH --partition=short            # default general (options: general, short, hbm)
#SBATCH --time=0-06:00:00            # run time in days-hh:mm:ss (6 hours max for short, 168 hours max for general)
#SBATCH --nodes=48                   # number of job nodes (mpi ranks) (max is 168 nodes on general, 336 nodes on short)
#SBATCH --ntasks-per-node=1          # mpi ranks per node
#SBATCH --cpus-per-task=112          # cpus per mpi rank
#SBATCH --wckey=mrxtr                # project code
#SBATCH --mem=0                      # full memory of node
#SBATCH --error=sixth_core.err.%J    # job error file
#SBATCH --output=sixth_core.txt.%J   # job output file


module purge
module load use.moose openmpi/4.1.5_ucx1.14.1
# The multiapp simluation files are located at SIM_FILES_DIR while the actual mesh and XML inputs are located at INPUTS_DIR
SIM_FILES_DIR=/scratch/groslewi/cnerg/gcmr/multiphysics_standalone/sixth_core
INPUTS_DIR=${PWD}
export APPTAINERENV_OPENMC_CROSS_SECTIONS=~/cross_sections/endfb-viii.0-hdf5/cross_sections.xml

echo "using a Cardinal from source build with this commit hash"
cd ~/cardinal && git rev-parse --short HEAD && cd -
echo "running simulation with XML and mesh inputs from ${INPUTS_DIR} while simulation files are located at ${SIM_FILES_DIR}"

mpiexec -np ${SLURM_NNODES} ~/cardinal/cardinal-opt -i ${SIM_FILES_DIR}/openmc.i inputs_dir=${INPUTS_DIR} --n-threads=${SLURM_CPUS_PER_TASK}