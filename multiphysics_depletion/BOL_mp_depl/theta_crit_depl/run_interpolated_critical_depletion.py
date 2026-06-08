# script heavily inspired by Kevin Sawatzky @nuclearkevin
import sys, os
import common_input as specs
from mpi4py import MPI
import numpy as np
from argparse import ArgumentParser

import warnings
warnings.filterwarnings("ignore")

import openmc, openmc.lib, openmc.deplete

comm = MPI.COMM_WORLD
rank = comm.Get_rank()

def build_rotated_model(base_path, theta_crit):
    """
    Build the current version of the critical model i.e., rotate the drums to the predicted critical
    angle and load the properties of the nearest available drum angle (from the list
    [0,30,60,90,120,150,180]).

    Parameters
    ----------
    base_path : str, path to the XML and properties file to use
    theta_crit : float, value of the critical

    Returns
    -------
    m : openmc.Model object with critical rotation/properties and zoning
    """
    # reset ID mixins on each new model build, important for multiphysics mapping (by id + instance)
    openmc.Material.reset_ids()
    openmc.Cell.reset_ids()
    openmc.Surface.reset_ids()
    openmc.Universe.reset_ids()
    openmc.PlotBase.reset_ids()

    # get the angle closest to theta_crit
    theta_prop = find_closest_prop(theta_crit)

    # depl_outputs has zoned properties
    # start with unzoned geometry/materials and then upate them after to avoid XML element limits
    # other XML in depl_outputs has desired information
    # materials has all zoned materials
    # settings has the properties file specified
    m = openmc.Model.from_xml(
        geometry=f"{base_path}/{theta_prop}/geometry.xml",
        materials=f"{base_path}/{theta_prop}/materials.xml",
        tallies=f"{base_path}/{theta_prop}/depl_outputs/tallies.xml",
        settings=f"{base_path}/{theta_prop}/depl_outputs/settings.xml",
    )
    # add zoned materials after loading unzoned geometry
    m.materials = openmc.Materials.from_xml(f"{base_path}/{theta_prop}/depl_outputs/materials.xml")
    m.settings.output["tallies"] = False # turn off producing tallies.out, get tally results from step openmc.StatePoint files
    mpi_print(f"Loading properties from {m.settings.properties_file}")

    # get all cells in the geometry
    cell_dict = m.geometry.get_all_cells()
    # rotate drums to theta_crit
    # verify ids by searching XML for the three cells with the same rotation
    drum_cell_ids = [319172, 319177, 319182]
    for id in drum_cell_ids:
        # rotation about z-axis as these drums are later rotated by 90 degrees for y-alignment
        cell_dict[id].rotation = (0, 0, theta_crit)

    # find the fuel cell and poison cell in the geometry, load the material instance
    # lists from npy, and assign them here to create correct geometry definition
    # see zone_and_deplete.py for explanation of cell_id values
    TRISO_fuel_cell_id = 1
    TRISO_fuel_cell = cell_dict[TRISO_fuel_cell_id]
    TRISO_fuel_cell.fill = np.load("fuel_fill_list.npy", allow_pickle=True)

    poison_cell_id = 125867
    poison_cell = cell_dict[poison_cell_id]
    poison_cell.fill = np.load("poison_fill_list.npy", allow_pickle=True)

    # get the latest materials and update XML for the multiphysics model next iteration
    if os.path.isfile("depletion_results.h5"):
        mpi_print("Loading depleted materials from the previous step.")
        result_mats = openmc.deplete.Results(
            f"{base_path}/theta_crit_depl/depletion_results.h5"
        ).export_to_materials(burnup_index=-1)
        m.materials = result_mats

    return m  # model has correct drum rotation


def find_closest_prop(theta_crit):
    """
    Locates the angle with properties closest to the given critical angle

    Paramters
    __________
    theta_crit : float, the current critical angle

    Returns
    _______
    int, the angle in prop_angles closest to theta_crit
    """

    prop_angles = [0, 30, 60, 90, 120, 150, 180]
    diff = [abs(angle - theta_crit) for angle in prop_angles]
    min_diff_idx = diff.index(min(diff))
    return prop_angles[min_diff_idx]


def continue_single_depletion_step(dts, powers, curr_model):
    """
    This function runs a single depletion step as a continuation of an exisitng
    depletion simulation. This requries that the dts and powers passed in are
    carefully constructed such that they match the local depletion_results.h5 data
    and only contain one more step. This is done so that the curr_model passed in
    has the correct properties for the current step, which has been rotated to the
    current step critical angle.

    Parameters
    ----------
    dts : list of int, the timesteps in units of days. must contain exactly one new timestep to be run
    powers: list of float, the power in units of W. must contain exactly one new power to be run
    curr_model : openmc.Model, the model for this timestep, including the rotation of the drums to the critical angle and the nearest properties loaded
    """
    if len(dts) == 1:
        ct = False
        pr = None
    else:
        ct = True
        if os.path.isfile("depletion_results.h5"):
            pr = openmc.deplete.Results("depletion_results.h5")
        else:
            raise ValueError(
                f"The number of timesteps ({len(dts)}) provided at this current step is greater one but no "
                "depletion_results.h5 file can be found to create prev_results = openmc.deplte.Results!"
            )

    op = openmc.deplete.CoupledOperator(
        curr_model,
        prev_results=pr,
        chain_file="../../../depletion_standalone/casl_chain.xml",
    )
    openmc.deplete.CECMIntegrator(
        op, dts, powers, timestep_units="d", continue_timesteps=ct
    ).integrate(final_step=False)


def main(base_path, num_procs):
    """
    This function is responsible for loading in the details of the critical schedule and looping
    over each step/angle, building the model for the current step, and running one depletion step.

    Parameters
    ----------
    base_path : str, path to the XML and properties file to use
    num_procs : int, number of proceses to use during depletion
    """
    if num_procs > 1:
        openmc.deplete.pool.NUM_PROCESSES = num_procs
    else:
        openmc.deplete.pool.USE_MULTIPROCESSING = False

    # Load the power history and timesteps (second and final column in CSV)
    _, time_steps, _, _, critical_angles = np.loadtxt(
        "schedule.csv", skiprows=1, delimiter=",", unpack=True
    )

    time_steps_in_progress = []
    for dt, angle in zip(time_steps, critical_angles):
        # append the newest timestep to time_steps_in_progress
        time_steps_in_progress.append(dt)

        # build model for the current critical angle and then run a single depletion step
        # using the continue_timesteps feature and the new time_steps_in_progress
        mpi_print(
            f"Building new model for depletion with {dt} [d] and drum rotated to {angle} degrees"
        )
        critical_model = build_rotated_model(base_path, angle)
        mpi_print("Running the next depletion step")

        continue_single_depletion_step(
            time_steps_in_progress,
            [specs.full_core_power / 6] * len(time_steps_in_progress),
            critical_model,
        )

    openmc.lib.finalize()  # cleanup openmc.lib

def mpi_print(message):
    if rank==0:
        print(message)

if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument(
        "-bp",
        "--base_path",
        dest="base_path",
        type=str,
        help="the path to the ",  # TODO
    )
    ap.add_argument(
        "-np",
        "--n_procs",
        dest="np",
        type=int,
        default=1,
        help="number of processes to deplete with",
    )
    args = ap.parse_args()
    main(args.base_path, args.np)
