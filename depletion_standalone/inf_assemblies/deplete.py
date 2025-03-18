import openmc
import openmc.deplete
import common_input as specs
from mpi4py import MPI
from pathlib import Path
from argparse import ArgumentParser

comm = MPI.COMM_WORLD
rank = comm.Get_rank()

def main(num_procs, power_fraction, continue_run):
    if power_fraction > 1 or power_fraction <= 0:
        raise ValueError(
            f"The power fraction supplied ({power_fraction}) must be greater than zero and less than or equal to one"
        )

    # this file is intended to be run via a symlink from gcmr/depletion_standalone/inf_assemblies/FUEL_REP/POWER where the XML files are found at FUEL_REP
    sim_path = Path(__file__).parent.parent

    model = openmc.Model.from_xml(
        geometry=f"{sim_path}/geometry.xml",
        materials=f"{sim_path}/materials.xml",
        tallies=f"{sim_path}/tallies.xml",
        settings=f"{sim_path}/settings.xml",
    )
    if num_procs > 1:
        openmc.deplete.pool.NUM_PROCESSES = num_procs
    else:
        openmc.deplete.pool.USE_MULTIPROCESSING = False

    # full power values
    power = specs.sys_power  # W (full power)
    time_steps = [1] * 5 + [5] * 3 + [15] * 3 + [60] * 30  #  timesteps
    # in order to accrue the same burnup as full powere for each step at the given poweer
    power = power * power_fraction
    time_steps = [t / power_fraction for t in time_steps]
    if rank == 0:
        print(
            f"This simulation will deplete at {power} W with the following time steps (units of days) {time_steps}"
        )
    if(continue_run):
        prev_results = openmc.deplete.Results("depletion_results.h5")
        operator = openmc.deplete.CoupledOperator(model, prev_results=prev_results, chain_file=f"{sim_path}/casl_chain.xml")
        integrator = openmc.deplete.CECMIntegrator(operator, time_steps, power=power, timestep_units="d", continue_timesteps=True)
    else:
        operator = openmc.deplete.CoupledOperator(model, chain_file=f"{sim_path}/casl_chain.xml")
        integrator = openmc.deplete.CECMIntegrator(operator, time_steps, power=power, timestep_units="d")

    integrator.integrate(final_step=True, output=True)


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument(
        "-np",
        "--n_procs",
        dest="np",
        type=int,
        default=1,
        help="number of processes to deplete with",
    )
    ap.add_argument(
        "-pf",
        "--power_fraction",
        dest="power_fraction",
        type=float,
        default=1,
        help="the fraction of full power (0,1] to deplete the fuel at",
    )
    ap.add_argument(
        "-c",
        "--continue",
        dest="continue_run"
        action="store_true",
        help="whether to run depletion as a continue run or not",
    )
    args = ap.parse_args()
    main(args.np, args.power_fraction, args.continue_run)
