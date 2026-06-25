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
    viz_clusters,
    inputs_path,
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
    if rank == 0:
        print(f"loading XML and properties.h5 from {inputs_path}") # TODO mpi_print
    model = openmc.Model.from_xml(
        geometry=f"{inputs_path}/geometry.xml",
        materials=f"{inputs_path}/materials.xml",
        settings=f"{inputs_path}/settings.xml",
    )
    geometry = model.geometry
    cell_dict = geometry.get_all_cells()

    # cluster poison so that there is one zone per assembly
    # this ordering follows the cell instance ordering of the model, which increases axially within an
    # assembly before moving to the next assembly within the same layer

    # the assembly where the instances begin is the one directly below the noon drum the
    # ordering increases by assembly from left to right skipping to the next "row" in the
    # hexagonal lattice. this can be verified by looking at the cell instance in paraview
    # fmt: off
    assembly_fuel_compacts = [48, 48, 26, 48, 48, 48, 48, 48, 48, 48, 22, 42, 48, 26, 42, 22, 8]
    assembly_poison_compacts = [6, 6, 4, 6, 6, 6, 6, 6, 6, 6, 8, 12, 6, 4, 12, 8, 4]
    # fmt: on
    poison_clustering = [
        zone
        for sublist in (
            [assembly_num] * num_compacts
            for assembly_num, num_compacts in enumerate(assembly_poison_compacts)
        )
        for zone in sublist
    ]  # create flat list of number of poison compacts per assembly to zone them by assembly

    # in order to prevent the visualized model and normal model from interfering with one another
    # only allow one at a time to be run, since they both derive from the same geometry object
    if viz_clusters:
        import colorcet as cc
        from PIL import ImageColor as IC

        visualize_clustering_and_export_simplified_XML(
            model.geometry,
            n_core_layers,
            assembly_fuel_compacts,
            fuel_clustering,
            assembly_poison_compacts,
            poison_clustering,
        )
        model.settings.run_mode = "plot"
        model.settings.export_to_xml(path="cluster_viz")
    else:
        geometry.determine_paths(instances_only=True)  # generate distribcell paths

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
            assembly_fuel_compacts,
            fuel_clustering,
        )
        np.save(
            "fuel_fill_list.npy", TRISO_fuel_cell.fill
        )  # save npy version of this list for quick reading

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
            assembly_poison_compacts,
            poison_clustering,
        )
        np.save(
            "poison_fill_list.npy", poison_cell.fill
        )  # save npy version of this list for quick reading

        model.materials = list(geometry.get_all_materials().values())
        model.settings.properties_file = f"{inputs_path}/properties.h5"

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
            chain_file=Path(__file__).resolve().parent.parent.parent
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
    N_full_spheres_per_compact,
    sphere_radius,
    compacts_per_assembly,
    clustering,
):
    """
    Populates a list of materials which groups fuel compacts into clusters based on the clustering
    and assigns their correct volume based on the total number of TRISO spheres common to that
    material. Note that the n_instances does not need to match N_full_spheres_per_compact due to
    the way that the create_triso_lattice function adds more instances than the total number of
    original spheres.

    Parameters
    ----------
    material : openmc.Material, the type of material that fills each instance
    n_instances : int, the number of times the cell appears in the model
    n_core_layers : int, number of axial layers in the core
    N_full_spheres_per_compact : int, the physical number of spheres in the compact
    sphere_radius : float, the radius of the spherical cell
    clustering : list of int, each integer corresponds to a cluster that denotes which compacts are depleted together

    Returns
    -------
    materials : list of openmc.Material, list of materials of length n_instances with proper volumes for depletion
    """
    # count the number of occurrences of each cluster ID
    zone_counts = Counter(clustering)
    materials = []  # will populate a list of all fuel spheres in the reactor
    v_spheres_in_compact = (
        4 / 3 * np.pi * np.power(sphere_radius, 3) * N_full_spheres_per_compact
    )  # the number of spheres passed here is the true number of spheres in physical space
    # there are as many compacts per layer as there are cluster IDs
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
    N_sphere_instances_per_compact = n_instances // (n_core_layers * n_compacts)

    # create map of materials and set their volume corresponding to the number of the
    # number of times each material appears in an axial layer
    cluster_materials = {layer: {} for layer in range(n_core_layers)}
    # fmt: off
    for cluster_ID in np.unique(clustering):
        for layer in range(n_core_layers):
            cluster_materials[layer][cluster_ID] = material.clone()
            cluster_materials[layer][cluster_ID].name = f"{material.name}_cluster_{cluster_ID}_layer_{layer}"
            # distribmat volume needs to be sum of all occurrences per layer
            cluster_materials[layer][cluster_ID].volume = zone_counts[cluster_ID] * v_spheres_in_compact
    # fmt: on

    # loop over the clustering IDs n_compacts_per_assembly cluster IDs at a time
    # assign materials for assembly layer by layer
    clustering_start_idx = 0
    for num_compacts_per_assembly in compacts_per_assembly:
        clustering_end_idx = clustering_start_idx + num_compacts_per_assembly
        clustering_sublist = clustering[clustering_start_idx:clustering_end_idx]
        # loop through each layer and add the spheres for each compacts layer into the materials for the pin
        for layer in range(n_core_layers):
            for cluster_ID in clustering_sublist:
                pin_materials = [
                    cluster_materials[layer][cluster_ID]
                ] * N_sphere_instances_per_compact
                materials += pin_materials
        clustering_start_idx = clustering_end_idx

    return materials


def check_cell_filled_with_mat(cell):
    if not isinstance(cell.fill, openmc.Material):
        raise TypeError(
            f"The cell specified {cell} has a fill {cell.fill} that is not an openmc.Material. Please make sure the cell index is correct"
        )


def convert_zoned_material_name_to_RGB_tuple(
    material_name, cluster_ID_loc, indexed_color_pallete
):
    """
    Given an openmc.Material used for zoning, generate the RGB tuple corresponding
    to the color from the indexed_color_pallete for that zone. The zone number
    corrresponds to the actual ordering of colors used in the clustering
    code, and so this function extracts the cluster ID from the material name
    string, gets the hex color from the color pallete and converts it to an RGB
    tuple needed for the openmc.Plot.

    Parameters
    ----------
    material_name : str, the name of the openmc.Material
    cluster_ID_loc : int, the locator idx of the cluster ID in the split string list
    indexed_color_pallete : iterable of str, where the str is a hex color code

    Returns
    -------
    tuple : an RGB tuple compatible with the openmc-plotter (3 values between 0 and 255)
    """
    cluster_id = int(material_name.split("_")[cluster_ID_loc])
    return IC.getcolor(indexed_color_pallete[cluster_id], "RGB")


def create_color_dict_from_mats(materials):
    """
    Create a color dictionary suitable for the openmc.Plot given all the materials in a
    problem. The current naming convention has underscores between parts of the material
    name with the cluster ID being the 6th piece of information, which is why cluster_ID_loc
    is hard coded at 5 now. This value should be changed if a different naming convention
    were to be adopted.

    Parameters
    ----------
    materials: list of openmc.Material objects

    Returns
    -------
    color_dict : dictionary, key is material ID and value is either an RGB tuple or "black"
    """
    color_dict = {}
    cluster_ID_loc = 5
    for mat in materials:
        color = "black"
        if "cluster" in mat.name:
            if "fuel" in mat.name:
                # use the glasbey_dark color palette to match the clustering code
                color = convert_zoned_material_name_to_RGB_tuple(
                    mat.name,
                    cluster_ID_loc,
                    cc.glasbey_dark,
                )
            else:
                # use the b_glasbey_category10 if it's not fuel that's clustered
                color = convert_zoned_material_name_to_RGB_tuple(
                    mat.name,
                    cluster_ID_loc,
                    cc.b_glasbey_category10,
                )
        color_dict[mat.id] = color  # must be an SVG string or RGB tuple
    return color_dict


def visualize_clustering_and_export_simplified_XML(
    geometry,
    n_core_layers,
    num_fuel_compacts_per_assembly,
    fuel_clustering,
    num_poison_compacts_per_assembly,
    poison_clustering,
):
    """
    This function exists to create XML that can be loaded into the plotter to visualize the spatial distribution of clusters.

    geometry : openmc.Geometry object to modify and export
    n_core_layers : int, number of axial layers in the core
    num_fuel_compacts_per_assembly : a list of fuel compacts per assembly where each entry corresponds to an assembly in their instance order
    fuel_clustering : list of int, each integer corresponds to a cluster that denotes which fuel compacts are depleted together
    num_poison_compacts_per_assembly : a list of poison compacts per assembly where each entry corresponds to an assembly in their instance order
    poison_clustering :  list of int, each integer corresponds to a cluster that denotes which poison compacts are depleted together
    """
    cell_dict = geometry.get_all_cells()
    # surface 318252 is the fuel z-cylinder with radius 0.85
    # there are 81 cylinders with region -318252 but only one is filled with a universe
    # the others (located outside the 1/6th slice) are filled with graphite to make identical_cell_fills work
    # the only cell filled with a universe inside this cylinder has ID 125865
    TRISO_fuel_cyl_cell_id = 125865
    TRISO_fuel_cell = cell_dict[TRISO_fuel_cyl_cell_id]
    # make fake material for visualization purposes
    dummy_fuel_for_viz = openmc.Material(name="dummy_fuel_cluster_viz")
    dummy_fuel_for_viz.set_density("g/cm3", specs.kernel_density)
    dummy_fuel_for_viz.add_nuclide("U235", 1.0)

    TRISO_fuel_cell.fill = create_zoning_material_instance_list(
        dummy_fuel_for_viz,
        len(fuel_clustering) * n_core_layers,
        n_core_layers,
        1,
        specs.kernel_radius,
        num_fuel_compacts_per_assembly,
        fuel_clustering,
    )  # call with 1 sphere per cyl and num_fuel_compacts * num_layers instances

    # surface 125843 is the poison z-cylinder with radius 0.25
    # the only cell filled with a universe with region inside this cylinder has ID 318078
    poison_fuel_cyl_cell_id = 318078
    poison_fuel_cell = cell_dict[poison_fuel_cyl_cell_id]
    # make fake material for visualization purposes
    dummy_poison_for_viz = openmc.Material(name="dummy_poison_cluster_viz")
    dummy_poison_for_viz.set_density("g/cm3", specs.Gd2O3_density)
    dummy_poison_for_viz.add_elements_from_formula("Gd2O3")
    dummy_poison_for_viz.depletable = True

    poison_fuel_cell.fill = create_zoning_material_instance_list(
        dummy_poison_for_viz,
        len(poison_clustering) * n_core_layers,
        n_core_layers,
        1,
        specs.Gd2O3_poison_radius,
        num_poison_compacts_per_assembly,
        poison_clustering,
    )  # call with 1 sphere per cyl and num_poison_compacts * num_layers instances

    # export XML after geometry/material modification and before plotting
    materials = openmc.Materials(list(geometry.get_all_materials().values()))
    geometry.export_to_xml(path="cluster_viz")
    materials.export_to_xml(path="cluster_viz")

    # make a slice plot of the zoning
    zoned_plot = openmc.Plot()
    zoned_plot.filename = "zoned_core"
    zoned_plot.origin = (
        specs.outer_reflector_radius / 2,
        specs.refl_height + specs.active_height / 2 + 1,
        specs.outer_reflector_radius / 2,
    )
    zoned_plot.color_by = "material"
    zoned_plot.basis = "xz"

    zoned_plot.colors = create_color_dict_from_mats(materials)

    zoned_plot.pixels = [5000, 5000]
    zoned_plot.width = [
        specs.outer_reflector_radius,
        specs.outer_reflector_radius,
    ]
    zoned_plot.show_overlaps = False
    zoned_plot.to_ipython_image(cwd="cluster_viz")

    plots = openmc.Plots([zoned_plot])
    # export to a separate dir to prevent collisions with other XML
    plots.export_to_xml(path="cluster_viz")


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
        "-vc",
        "--viz_clusters",
        dest="viz_clusters",
        action="store_true",
        help="Export XML for a simplified sixth core replacing TRISO and poison compacts with a material for each cluster",
    )
    ap.add_argument(
        "-p",
        "--inputs_path",
        dest="inputs_path",
        default=Path.cwd(),
        type=str,
        help="The path containing the XML and properties.h5 file. If not specified, it's in the current working directory",
    )
    args = ap.parse_args()

    units.convert_specs_to_openmc_units()
    path_to_clustering = Path(__file__).resolve().parent / "clusters.txt"
    fuel_clustering = np.loadtxt(path_to_clustering, dtype=int)
    path_to_particles = (
        Path(__file__).resolve().parent.parent.parent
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
        args.viz_clusters,
        args.inputs_path,
    )
