#!/bin/bash

#SBATCH --partition=general           # default general (options: general short hbm)
#SBATCH --time=0-168:00:00            # run time in days-hh:mm:ss (6 hours max for short 168 hours max for general)
#SBATCH --nodes=16                    # number of job nodes (mpi ranks) 
#SBATCH --ntasks-per-node=6           # mpi ranks per node
#SBATCH --cpus-per-task=64            # cpus per mpi rank
#SBATCH --wckey=mrxtr                 # project code
#SBATCH --mem=0                       # full memory of node
#SBATCH --exclusive                   # only allow this job on the node
#SBATCH --no-requeue                  # do not allow the job to be restarted if there is a node issue
#SBATCH --error=mp_search_tol_2_depl.err.%J   # job error file
#SBATCH --output=mp_search_tol_2_depl.txt.%J  # job output file

export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=true
export OMP_PLACES=cores
export OMPI_MCA_osc=rdma # necessary for OpenMPI 5.X or MOOSE will hang
export OPENMC_CROSS_SECTIONS=/scratch/groslewi/cross_sections/endfb-viii.0-hdf5/cross_sections.xml

let N_MPI=${SLURM_NNODES}*${SLURM_NTASKS_PER_NODE}

time_steps=(0.5 0.5 2 2 5 10 15 30 30 30 30 30 30 30 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60 60)
search_tol=2
echo "Starting a coupled multiphyscs + depletion simulation with MP Search tol=${search_tol}. Looping over the folowing (units of days) time_steps=${time_steps[@]}"
step=${1:-0} # 0 if no first command line argument is specified

# check if a T_IC is specified as the second command line argument
if [ -n "$2" ]; then
    T_IC="$2"
else 
    # if not, grab the average fuel temperature from csv
    module purge
    module load container-mpich
    T_prev_av_fuel=$(srun -n 1 apptainer exec /scratch/groslewi/py-openmc_a533fcd_HDF5v1.10.8_1.sif python grab_Tavg_fuel.py)
    T_IC=$((T_prev_av_fuel + 100)) # if reading av fuel temp from csv, add 100K for burnout region
fi

# loop over depletion steps starting from the step index
for dt in "${time_steps[@]:step}"
do
    echo "Staring outer loop step=${step} with T_IC=${T_IC}"
    # do multiphysics search
    mkdir -p "step_${step}_dt_${dt}"
    module purge
    module load openmpi/5.0.9-gcc13-3nks 
    srun --mpi=pmix -n ${N_MPI} /scratch/groslewi/teton_cardinal/cardinal-opt -i multiphysics_crit_search.i T_IC=${T_IC} tol=${search_tol} --n-threads=${SLURM_CPUS_PER_TASK}
    # copy properties file to backup, needed for depletion step
    cp properties.h5 "step_${step}_dt_${dt}"
    # move all MP simulation outputs to backup, not needed for depletion step
    cp *.csv "step_${step}_dt_${dt}"
    cp mp_crit*.e "step_${step}_dt_${dt}"

    # do single depletion step
    module purge
    module load container-mpich
    srun apptainer exec /scratch/groslewi/py-openmc_a533fcd_HDF5v1.10.8_1.sif python update_model_and_run_single_depletion_step.py --base_path=${SLURM_SUBMIT_DIR} --n_procs=${N_MPI} --curr_step="${step}" -ts "${time_steps[@]}" 
    # the updated materials.xml and current depletion_results.h5 should be backed up in the step folder
    # but should persist for the next Cardinal solve to update nuclide densities. 
    # the other depl outputs should all be grouped in the output directory specified by the python file, 
    # but we back it up on the step for posterity
    cp materials.xml "step_${step}_dt_${dt}"
    cp depl_outputs/depletion_results.h5 "step_${step}_dt_${dt}"

    # look up T_IC for the next iteration if no IC is specified on the command line
    if [ -n "$2" ]; then 
        :
    else 
        T_prev_av_fuel=$(srun -n 1 apptainer exec /scratch/groslewi/py-openmc_a533fcd_HDF5v1.10.8_1.sif python grab_Tavg_fuel.py)
        T_IC=$((T_prev_av_fuel + 100)) # if reading av fuel temp from csv, add 100K for burnout region
    fi
    ((step++))
done

echo "Congratulations! You've completed the simulation :)"
