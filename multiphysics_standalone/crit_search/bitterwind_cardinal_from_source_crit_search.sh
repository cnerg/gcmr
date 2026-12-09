#!/bin/sh

#SBATCH --partition=short           # default general (options: general, short, hbm)
#SBATCH --time=0-6:00:00            # run time in days-hh:mm:ss (6 hours max for short, 168 hours max for general)
#SBATCH --nodes=24                  # number of job nodes (mpi ranks) (max is 168 nodes on general, 336 nodes on short)
#SBATCH --ntasks-per-node=1         # mpi ranks per node
#SBATCH --cpus-per-task=112         # cpus per mpi rank
#SBATCH --wckey=mrxtr               # project code
#SBATCH --mem=0                     # full memory of node
#SBATCH --error=crit_search.err.%J  # job error file
#SBATCH --output=crit_search.txt.%J # job output file
#SBATCH --array=0-8                 # job array to spawn jobs for each tolerance

TOL_ARRAY=(0.1 0.25 0.5 1 2 3 4 5 10)

module purge
module load use.moose openmpi/4.1.5_ucx1.14.1
export APPTAINERENV_OPENMC_CROSS_SECTIONS=/scratch/${USER}/cross_sections/endfb-viii.0-hdf5/cross_sections.xml

echo "using a Cardinal from source build with this commit hash"
cd ~/cardinal && git rev-parse --short HEAD && cd -

# allow command line to specify full core power in MW (default 20 MW)
POWER=${1:-20}
FULL_CORE_POWER=$((POWER*1000000))
# create a directory and run there
mkdir -p "${POWER}_MW"
cd "${POWER}_MW"

echo "Running a multiphysics search for keff with a search tolerance on critical drum angle of ${TOL_ARRAY[$SLURM_ARRAY_TASK_ID]} degrees at ${POWER} MW"

mpiexec -np ${SLURM_NNODES} ~/cardinal/cardinal-opt -i ../multiphysics_crit_search.i tol=${TOL_ARRAY[$SLURM_ARRAY_TASK_ID]} full_core_power=${FULL_CORE_POWER} --n-threads=${SLURM_CPUS_PER_TASK}
