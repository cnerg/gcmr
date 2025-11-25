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
    N_poisons_per_layer,
    fuel_clustering,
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
    # the IDs can be found by searching XML for the surface ID of a sphere with the correct radius
    # then finding the cell with the region inside that sphere
    # TRISO sphere is the first cell in the model, there is only one sphere in the model filled with the fuel
    TRISO_fuel_cell_id = 1
    TRISO_fuel_cell = cell_dict[TRISO_fuel_cell_id]
    TRISO_fuel_mat = TRISO_fuel_cell.fill
    TRISO_cell_num_instances = TRISO_fuel_cell.num_instances
    check_cell_filled_with_mat(TRISO_fuel_cell)
    TRISO_fuel_cell.fill = create_zoning_material_instance_list(
        TRISO_fuel_mat,
        TRISO_cell_num_instances,
        n_core_layers,
        N_TRISOs_per_layer,
        specs.kernel_radius,
        fuel_clustering,
    )
    #  surface 125846 is the sphere for the Gd2O3 cell corresponding to cell 125867, there is only one sphere in the model filled with the
    poison_cell_id = 125867
    poison_cell = cell_dict[poison_cell_id]
    poison_mat = poison_cell.fill
    check_cell_filled_with_mat(poison_cell)
    print(f"cell {poison_cell} and fill {poison_mat}")
    # cluster poison so that there is one zone per assembly
    compacts_per_assembly = [4, 12, 8, 12, 8, 6, 6, 6, 4, 6, 6, 6, 4, 6, 6, 6, 6]
    poison_clustering = sum(
        [
            [assembly_num] * num_compacts
            for assembly_num, num_compacts in enumerate(compacts_per_assembly)
        ],
        [],
    )  # create flat list of number of poison compacts per assembly to zone them by assembly
    poison_cell_num_instances = poison_cell.num_instances
    poison_cell.fill = create_zoning_material_instance_list(
        poison_mat,
        poison_cell_num_instances,
        n_core_layers,
        N_poisons_per_layer,
        specs.Gd2O3_poison_radius,
        poison_clustering,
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
    material,
    n_instances,
    n_core_layers,
    N_full_spheres_per_layer,
    sphere_radius,
    clustering,
):
    """TODO"""
    zone_counts = Counter(clustering) # count the number of occurrences of each cluster ID
    materials = []  # materials for all fuel spheres in the reactor
    v_spheres_in_compact = (
        4 / 3 * np.pi * np.power(sphere_radius, 3) * N_full_spheres_per_layer
    )
    if n_instances % (n_core_layers * len(clustering)) != 0:
        raise ValueError(
            f"There is not an integer number of trisos per layer or per fuel compact which "
            f"indicates an issue with the number of layers {n_core_layers} and/or the number "
            f" of entries in the clustering selected {len(clustering)}"
        )
    N_spheres_per_layer = n_instances // n_core_layers
    N_spheres_per_compact = n_instances // (
        n_core_layers * len(clustering)
    )  # number of spheres per compact per layer
    # loop through each layer, build the material list for that layer, append
    for layer in range(n_core_layers):
        # empty list that is the length of the number of fuel materials per layer
        radial_materials = [None] * N_spheres_per_layer
        # create map of materials and set their volume corresponding to the number of the
        # number of times each material appears in an axial layer
        cluster_materials = {
            cluster_id: material.clone() for cluster_id in np.unique(clustering)
        }
        for cluster_id, cluster_material in cluster_materials.items():
            # distribmat volume needs to be sum of all occurrences
            cluster_material.volume = zone_counts[cluster_id] * v_spheres_in_compact

        for fill_idx, cluster_entry in enumerate(clustering):
            start_idx = fill_idx * N_spheres_per_compact
            radial_materials[start_idx : start_idx + N_spheres_per_compact] = [
                cluster_materials[cluster_entry]
            ] * N_spheres_per_compact
        materials += radial_materials
    return materials


def check_cell_filled_with_mat(cell):
    if not isinstance(cell.fill, openmc.Material):
        raise TypeError(
            f"The cell specified {cell} has a fill {cell.fill} that is not an openmc.Material. Please make sure the cell index is correct"
        )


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
    fuel_clustering = np.loadtxt(path_to_clustering, dtype=int)
    path_to_particles = Path(__file__).parent.parent.parent.parent.parent / "multiphysics_standalone/sixth_core/packed_particles_per_layer.txt"
    N_TRISOs, N_poisons = np.loadtxt(path_to_particles,skiprows=1,unpack=True)
    main(
        args.np,
        args.continue_run,
        args.n_core_layers,
        int(N_TRISOs),
        int(N_poisons),
        fuel_clustering,
    )
