import openmc
import openmc.deplete
from pathlib import Path
from argparse import ArgumentParser


def main(multiprocessing, num_procs=1):
    sim_path = Path(__file__).parent

    model = openmc.Model.from_xml(
        geometry=f"{sim_path}/geometry.xml",
        materials=f"{sim_path}/materials.xml",
        tallies=f"{sim_path}/tallies.xml",
        settings=f"{sim_path}/settings.xml",
    )
    if not multiprocessing:
        openmc.deplete.pool.USE_MULTIPROCESSING = False
    else:
        openmc.deplete.pool.NUM_PROCESSES = num_procs

    operator = openmc.deplete.CoupledOperator(model, f"{sim_path}/casl_chain.xml")
    power = 22500  # W (tenth power)
    time_steps = (
        [1 * 10] * 5 + [5 * 10] * 3 + [15 * 10] * 3 + [60 * 10] * 30
    )  # time steps with burnup equivalent to full power
    integrator = openmc.deplete.CECMIntegrator(
        operator, time_steps, power=power, timestep_units="d"
    )
    integrator.integrate(final_step=True, output=True)


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument(
        "-multiprocessing",
        dest="mp",
        type=bool,
        default=True,
        help="Whether to deplete with multiple processes",
    )
    ap.add_argument(
        "-n_procs",
        dest="np",
        type=int,
        default=1,
        help="number of processes to deplete with",
    )
    args = ap.parse_args()
    main(args.mp, args.np)
