import openmc
import openmc.deplete
import common_input as specs
import convert_specs_to_openmc_units as units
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
    inputs_path,
    viz_clusters,
):
    """
    This function sets up and runs a depletion simulation that zones the fuel based on an external clustering.

    Parameters
    ----------
    num_procs : int, number of MPI processes to use
    continue_run : bool, whether or not this depletion simulation is continuing from an exisitng one
    n_core_layers : int, number of axial layers in the core
    N_TRISOs_per_layer : int, number of TRISO spheres in a fuel compact
    N_poisons_per_layer : int, number of Gd2O3 spheres in poison compact
    fuel_clustering : list of int, each integer corresponds to a cluster that denotes which fuel compacts are depleted together
    inputs_path: path to the model XML/properties.h5 if it lives somewhere besides the drum angle directory
    """
    # load model from XML, assume it is one level up from launch if other path not specified
    path_to = inputs_path if inputs_path is not None else Path.cwd()
    print(f"loading XML and properties.h5 from {path_to}")
    model = openmc.Model.from_xml(
        geometry=f"{path_to}/geometry.xml",
        materials=f"{path_to}/materials.xml",
        settings=f"{path_to}/settings.xml",
    )
    geometry = model.geometry
    cell_dict = geometry.get_all_cells()

    # cluster poison so that there is one zone per assembly
    # this ordering follows the cell instance ordering of the model, which increases axially within an
    # assembly before moving to the next assembly within the same layer

    # the assembly where the instances begin is the one directly below the noon drum the
    # ordering increases by assembly from left to right skipping to the next "row" in the
    # hexagonal lattice. this can be verified by looking at the cell instance in paraview
    poison_compacts_per_assembly_cell_instance_ordering = [
        6,
        6,
        4,
        6,
        6,
        6,
        6,
        6,
        6,
        6,
        8,
        12,
        6,
        4,
        12,
        8,
        4,
    ]
    poison_clustering = [
        zone
        for sublist in (
            [assembly_num] * num_compacts
            for assembly_num, num_compacts in enumerate(
                poison_compacts_per_assembly_cell_instance_ordering
            )
        )
        for zone in sublist
    ]  # create flat list of number of poison compacts per assembly to zone them by assembly

    # in order to prevent the visualized model and normal model from interfering with one another
    # only allow one at a time to be run, since they both derive from the same geometry object
    if viz_clusters:
        visualize_clustering_and_export_simplified_XML(
            geometry, cell_dict, n_core_layers, fuel_clustering, poison_clustering
        )
        model.settings.export_to_xml(path="cluster_viz")
    else:
        geometry.determine_paths(
            instances_only=True
        )  # generate distributed cell instances
        model.materials = list(geometry.get_all_materials().values())
        model.import_properties(filename=f"{path_to}/properties.h5")
        # the IDs can be found by searching XML for the surface ID of a sphere with the correct radius
        # then finding the cell with the region inside that sphere
        # TRISO sphere is the first cell in the model, there is only one sphere in the model filled with the fuel
        TRISO_fuel_cell_id = 1
        TRISO_fuel_cell = cell_dict[TRISO_fuel_cell_id]
        TRISO_fuel_mat = TRISO_fuel_cell.fill
        check_cell_filled_with_mat(TRISO_fuel_cell)
        TRISO_cell_num_instances = TRISO_fuel_cell.num_instances
        TRISO_fuel_cell.fill = create_zoning_material_instance_list(
            TRISO_fuel_mat,
            TRISO_cell_num_instances,
            n_core_layers,
            N_TRISOs_per_layer,
            specs.kernel_radius,
            fuel_clustering,
        )

        # surface 125846 is the sphere for the Gd2O3 cell corresponding to cell 125867, there is only one sphere in the model filled with gadolinium oxide
        poison_cell_id = 125867
        poison_cell = cell_dict[poison_cell_id]
        poison_mat = poison_cell.fill
        check_cell_filled_with_mat(poison_cell)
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
            chain_file=Path(__file__).parent.parent.parent.parent.parent
            / "depletion_standalone/casl_chain.xml",
        )
        operator.output_dir = "depl_outputs"  # put all outputs within a subdirectory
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
    """
    Populates a list of materials which groups fuel compacts into clusters based on the clustering
    and assigns their correct volume based on the total number of TRISO spheres common to that
    material. Note that the n_instances does not need to match N_full_spheres_per_layer due to
    the way that the create_triso_lattice function adds more instances than the total number of
    original spheres.

    Parameters
    ----------
    material : openmc.Material, the type of material that fills each instance
    n_instances : int, the number of times the cell appears in the model
    n_core_layers : int, number of axial layers in the core
    N_full_spheres_per_layer : int, the physical number of spheres in the compact
    sphere_radius : float, the radius of the spherical cell
    clustering : list of int, each integer corresponds to a cluster that denotes which compacts are depleted together

    Returns
    -------
    materials : list of openmc.Material, list of materials of length n_instances with proper volumes for depletion
    """
    # count the number of occurrences of each cluster ID
    zone_counts = Counter(clustering)
    materials = []  # materials for all fuel spheres in the reactor
    v_spheres_in_compact = (
        4 / 3 * np.pi * np.power(sphere_radius, 3) * N_full_spheres_per_layer
    )  # the number of spheres passed here is the true number of spheres in physical space
    n_compacts = len(clustering)
    if n_instances % (n_core_layers * n_compacts) != 0:
        raise ValueError(
            f"There is not an integer number of trisos per layer or per fuel compact which "
            f"indicates an issue with the number of layers {n_core_layers} and/or the number "
            f"of entries in the clustering selected {n_compacts}"
        )
    # NOTE: the total number of instances of the cell is greater than the number of actual spheres in the model
    # due to the way the create_triso_lattice function adds extra cell instances when a particle is split between
    # two or more of the rectangular lattice elements
    # this number of spheres per compact per layer should be used for the instance list
    N_sphere_instances_per_layer = n_instances // n_core_layers
    N_sphere_instances_per_compact = n_instances // (n_core_layers * n_compacts)
    # loop through each layer, build the material list for that layer, append
    for layer in range(n_core_layers):
        # empty list that is the length of the number of fuel materials per layer
        radial_materials = [None] * N_sphere_instances_per_layer
        # create map of materials and set their volume corresponding to the number of the
        # number of times each material appears in an axial layer
        cluster_materials = {}
        for cluster_id in np.unique(clustering):
            # distribmat volume needs to be sum of all occurrences
            mat_w_name_and_cluster_id = material.clone()
            mat_w_name_and_cluster_id.name = f"{material.name}_cluster_{cluster_id}"
            cluster_materials[cluster_id] = mat_w_name_and_cluster_id
            cluster_materials[cluster_id].volume = (
                zone_counts[cluster_id] * v_spheres_in_compact
            )

        for fill_idx, cluster_entry in enumerate(clustering):
            start_idx = fill_idx * N_sphere_instances_per_compact
            radial_materials[start_idx : start_idx + N_sphere_instances_per_compact] = [
                cluster_materials[cluster_entry]
            ] * N_sphere_instances_per_compact
        materials += radial_materials
    return materials


def check_cell_filled_with_mat(cell):
    if not isinstance(cell.fill, openmc.Material):
        raise TypeError(
            f"The cell specified {cell} has a fill {cell.fill} that is not an openmc.Material. Please make sure the cell index is correct"
        )


def visualize_clustering_and_export_simplified_XML(
    geometry, cell_dict, n_core_layers, fuel_clustering, poison_clustering
):

    # surface 318252 is the fuel z-cylinder with radius 0.85
    # there are 81 cylinders with region -318252 but only one is filled with a universe
    # the others (located outside the 1/6th slice) are filled with graphite to make identical_cell_fills work
    # the only cell filled with a universe inside this cylinder has ID 125865
    TRISO_fuel_cyl_cell_id = 125865
    TRISO_fuel_cell = cell_dict[TRISO_fuel_cyl_cell_id]
    # make fake material for visualization purposes
    dummy_fuel_for_viz = openmc.Material(name="dummy_fuel_cluster_viz")
    dummy_fuel_for_viz.set_density("g/cm3", specs.kernel_density)
    dummy_fuel_for_viz.add_nuclide("U235", 6.8794e-02)
    dummy_fuel_for_viz.add_nuclide("U238", 2.7604e-01)
    dummy_fuel_for_viz.add_element("C", 1.3793e-01)
    dummy_fuel_for_viz.add_nuclide("O16", 5.1724e-01)

    TRISO_fuel_cell.fill = create_zoning_material_instance_list(
        dummy_fuel_for_viz,
        len(fuel_clustering) * n_core_layers,
        n_core_layers,
        1,
        specs.kernel_radius,
        fuel_clustering,
    )  # call with 1 sphere per cyl and num_fuel_compacts * num_layers instances

    # surface 125843 is the poison z-cylinder with radius 0.25
    # the only cell filled with a universe with region inside this cylinder has ID 318078
    poison_fuel_cyl_cell_id = 318078
    poison_fuel_cell = cell_dict[poison_fuel_cyl_cell_id]
    # make fake material for visualization purposes
    dummy_poison_for_viz = openmc.Material(name="dummy_poison_cluster_viz")
    dummy_poison_for_viz.set_density("g/cm3", specs.Gd2O3_density)
    dummy_poison_for_viz.add_nuclide("Gd152", 0.000517484)
    dummy_poison_for_viz.add_nuclide("Gd154", 0.00556725)
    dummy_poison_for_viz.add_nuclide("Gd155", 0.0375515)
    dummy_poison_for_viz.add_nuclide("Gd156", 0.0516050)
    dummy_poison_for_viz.add_nuclide("Gd157", 0.0392018)
    dummy_poison_for_viz.add_nuclide("Gd158", 0.0618279)
    dummy_poison_for_viz.add_nuclide("Gd160", 0.0537291)
    dummy_poison_for_viz.add_nuclide("O16", 0.75)
    dummy_poison_for_viz.depletable = True

    poison_fuel_cell.fill = create_zoning_material_instance_list(
        dummy_poison_for_viz,
        len(poison_clustering) * n_core_layers,
        n_core_layers,
        1,
        specs.Gd2O3_poison_radius,
        poison_clustering,
    )  # call with 1 sphere per cyl and num_poison_compacts * num_layers instances

    materials = openmc.Materials(list(geometry.get_all_materials().values()))

    # export to a separate dir to prevent collisions with other XML
    geometry.export_to_xml(path="cluster_viz")
    materials.export_to_xml(path="cluster_viz")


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
        "-p",
        "--inputs_path",
        dest="inputs_path",
        type=str,
        default=None,
        help="The path containing the XML and properties.h5 file. If not specified, it's in the current working directory",
    )
    ap.add_argument(
        "-vc",
        "--viz_clusters",
        dest="viz_clusters",
        action="store_true",
        help="Export XML for a simplified sixth core replacing TRISO and poison compacts with a material for each cluster",
    )
    args = ap.parse_args()

    units.convert_specs_to_openmc_units()
    path_to_clustering = Path(__file__).parent / "clusters.txt"
    fuel_clustering = np.loadtxt(path_to_clustering, dtype=int)
    path_to_particles = (
        Path(__file__).parent.parent.parent.parent.parent
        / "multiphysics_standalone/sixth_core/packed_particles_per_layer.txt"
    )
    N_TRISOs, N_poisons = np.loadtxt(path_to_particles, skiprows=1, unpack=True)
    if args.viz_clusters:
        cluster_viz = Path("cluster_viz")
        cluster_viz.mkdir(parents=True, exist_ok=True)
    main(
        args.np,
        args.continue_run,
        args.n_core_layers,
        int(N_TRISOs),
        int(N_poisons),
        fuel_clustering,
        args.inputs_path,
        args.viz_clusters,
    )
