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
    angle and load the properties of the most recent multiphysics simulation. 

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

    # depl_outputs has zoned properties
    # start with unzoned geometry/materials and then upate them after to avoid XML element limits
    # other XML in depl_outputs has desired information
    # materials has all zoned materials
    # settings has the properties file specified

    # the XML in the current workign directory should have an un-zoned geometry, zoned-materials, and settings with a properties file with the current directory
    # the ModelModifier in Cardinal will update the zoning in the geometry so it is aware of the updated materials from each step
    # a zoned copy of everything will be put in an output_dir specified to the depletion operator
    m = openmc.Model.from_xml(
        geometry=f"{base_path}/geometry.xml",
        materials=f"{base_path}/materials.xml",
        settings=f"{base_path}/settings.xml",
    )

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

    m.settings.properties_file = f"{base_path}/properties.h5" # Cardinal should put the properties file in the same location as it reads XML
    return m  # model has correct drum rotation and material compositions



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
        if os.path.isfile("depl_outputs/depletion_results.h5"):
            pr = openmc.deplete.Results("depl_outputs/depletion_results.h5")
        else:
            raise ValueError(
                f"The number of timesteps ({len(dts)}) provided at this current step is greater one but no "
                "depletion_results.h5 file can be found to create prev_results = openmc.deplte.Results!"
            )

    op = openmc.deplete.CoupledOperator(
        curr_model,
        prev_results=pr,
        chain_file="../../depletion_standalone/casl_chain.xml",
    )
    op.output_dir = "depl_outputs"
    openmc.deplete.CECMIntegrator(
        op, dts, powers, timestep_units="d", continue_timesteps=ct
    ).integrate(final_step=True)



def main(base_path, num_procs, time_steps, curr_step):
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
    # grab the last value of the critical_value column, note there is a row corresponding to t=0 where no search was done
    crit_angle_col = 1
    crit_angle = np.loadtxt("mp_crit_tol_2.csv", skiprows=1, delimiter=",",usecols=crit_angle_col)[-1] # grab final row item
    # build model for the current critical angle and then run a single depletion step
    # using the continue_timesteps feature and the new time_steps_in_progress
    times_to_give_depl = time_steps[0:curr_step+1] # all simulated time steps with one new unsimulated step
    mpi_print(
        f"Building new model for depletion with the drums rotated to {crit_angle} degrees for a {times_to_give_depl[-1]} [d] step"
    )
    critical_model = build_rotated_model(base_path, crit_angle) # rotated, properties loaded, zoned
    mpi_print("Running the next depletion step")

    continue_single_depletion_step(
        times_to_give_depl,
        [specs.full_core_power / 6] * len(times_to_give_depl),
        critical_model,
    )

    mpi_print("Exporting materials from the current depletion step for the next multiphysics search.")
    current_mats = openmc.deplete.Results(f"{base_path}/depl_outputs/depletion_results.h5").export_to_materials(burnup_index=-1)
    current_mats.export_to_xml()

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
        help="the path to the directory containing XML and properties",
    )
    ap.add_argument(
        "-np",
        "--n_procs",
        dest="np",
        type=int,
        default=1,
        help="number of processes to deplete with",
    )
    ap.add_argument(
        "-ts",
        "--time_steps",
        dest="time_steps",
        type=float,
        nargs="+",
        help="The depletion steps to run",
    )
    ap.add_argument(
        "-cs",
        "--curr_step",
        type=int,
        help="The index of the current step corresponding to args.time_steps"
    )
    args = ap.parse_args()
    main(args.base_path, args.np, args.time_steps, args.curr_step)
