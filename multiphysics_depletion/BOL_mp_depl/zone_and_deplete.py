import openmc
import openmc.deplete
import common_input as specs
from mpi4py import MPI
from pathlib import Path
from argparse import ArgumentParser
import numpy as np
from collections import Counter


comm = MPI.COMM_WORLD
rank = comm.Get_rank()


def main(
    num_procs,
    continue_run,
    n_core_layers,
    N_TRISOs_per_layer,
    clustering,
    model_path=None,
):
    """TODO"""
    # load model from XML
    if model_path is not None:
        model = openmc.Model.from_xml(model_path)
    else:
        model = openmc.Model.from_xml()
    geometry = model.geometry
    geometry.determine_paths() # call this to get the number of instances the TRISO fuel cell appears
    # extract the TRISO fuel cell
    cell_dict = geometry.get_all_cells()
    TRISO_fuel_cell_id = 1 # TRISO sphere is the first cell in the model
    TRISO_fuel_cell = cell_dict[TRISO_fuel_cell_id]
    TRISO_fuel_mat = TRISO_fuel_cell.fill
    TRISO_cell_num_instances = TRISO_fuel_cell.num_instances
    if not isinstance(TRISO_fuel_mat, openmc.Material):
        raise TypeError(
            f"The cell specified {TRISO_fuel_cell} has a fill {TRISO_fuel_mat} that is not an openmc.Material. Please make sure the cell index is correct"
        )
    TRISO_fuel_cell.fill = create_zoning_material_instance_list(
        TRISO_fuel_mat, TRISO_cell_num_instances, n_core_layers, N_TRISOs_per_layer, clustering
    )
    model.geometry = geometry
    model.materials = list(geometry.get_all_materials().values())
    model.export_to_model_xml()
    if num_procs > 1:
        openmc.deplete.pool.NUM_PROCESSES = num_procs
    else:
        openmc.deplete.pool.USE_MULTIPROCESSING = False

    time_steps = [1, 2, 2, 5, 10, 15] + [30] * 7 + [60] * 40
    prev_results = (
        openmc.deplete.Results("depletion_results.h5") if (continue_run) else None
    )
    operator = openmc.deplete.CoupledOperator(
        model,
        prev_results=prev_results,
        chain_file=Path(__file__).parent.parent.parent.parent.parent / "depletion_standalone/casl_chain.xml",
    )
    integrator = openmc.deplete.CECMIntegrator(
        operator,
        time_steps,
        power=specs.full_core_power / 6,
        timestep_units="d",
        continue_timesteps=continue_run,
    )
    integrator.integrate(final_step=True, output=True)


def create_zoning_material_instance_list(
    fuel_material, n_instances, n_core_layers, N_TRISOs_per_layer, clustering
):
    """TODO"""
    zone_counts = Counter(clustering) # count the number of occurrences of each cluster ID
    fuel_materials = [] # list to store all materials for all fuel spheres in the reactor
    # loop through each layer, build the material list for that layer, append
    for layer in range(n_core_layers):
        v_TRISO_in_compact = (
            4 / 3 * np.pi * np.power(specs.fuel_compact_radius, 3) * N_TRISOs_per_layer
        )
        if n_instances % n_core_layers != 0:
            raise ValueError(
                "The remainder of n_instances / n_core layers is not zero which indicates an issue with the number of layers selected"
            )
        # empty list that is the length of the number of fuel materials per layer
        # safe to use integer division when the remainder is zero
        radial_materials = [None] * (n_instances // n_core_layers)

        # create map of materials and set their volume corresponding to the number of the
        # number of times each material appears in an axial layer
        cluster_materials = {}
        for cluster_id in np.unique(clustering):
            cluster_materials[cluster_id] = fuel_material.clone()
            cluster_materials[cluster_id].volume = (
                zone_counts[cluster_id] * v_TRISO_in_compact
            )  # distribmat volume needs to be sum of all occurrences

        for fill_idx, cluster_entry in enumerate(clustering):
            radial_materials[fill_idx] = cluster_materials[cluster_entry]

        fuel_materials += radial_materials
    return fuel_materials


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
        "-ncl",
        "--n_core_layers",
        dest="n_core_layers",
        type=int,
        default=10,
        help="Number of axial divisions in the core: default 10",
    )
    ap.add_argument(
        "-c",
        "--continue",
        dest="continue_run",
        action="store_true",
        help="whether to run depletion as a continue run or not",
    )
    ap.add_argument(
        "-m",
        "--model-path",
        dest="model_path",
        type=str,
        default=None,
        help="The path to the openmc XML files",
    )
    args = ap.parse_args()
    path_to_clustering = Path(__file__).parent / "clusters.txt"
    clustering = np.loadtxt(path_to_clustering, dtype=int)
    path_to_particles = Path(__file__).parent.parent.parent.parent.parent / "multiphysics_standalone/sixth_core/packed_particles_per_layer.txt"
    N_TRISOs, N_poisons = np.loadtxt(path_to_particles,skiprows=1,unpack=True)
    main(
        args.np, args.continue_run, args.n_core_layers, int(N_TRISOs), clustering
    )  # TODO zone poison
