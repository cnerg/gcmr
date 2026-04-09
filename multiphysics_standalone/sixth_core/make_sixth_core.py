import openmc
import openmc.model
import numpy as np
import math
import common_input as specs
from argparse import ArgumentParser

from make_multiphysics_assembly import (
    make_assembly_cells,
    setup_gcmr_material_definitions,
    create_compact_universe,
    make_cylinder_universe_filled_with_particle_lattice,
    coolant_density,
)
import convert_specs_to_openmc_units as units
import assemblies


def control_drum_universe(
    absorber_start_angle, z_min, z_max, drum_name, drum_rotation=0
):
    """
    Builds a control drum universe with axis parallel to the z direction. The drum absorber sector starts at the specified angle and goes for specs.absorber_sector degrees.
    absorber_start_angle : the azimuthal angle measured from the x-axis to the plane which starts the absorber

    Parameters
    ----------
    z_min : OpenMC ZPlane for bottom of reactor with BC
    z_max : OpenMC ZPlane for top of reactor with BC
    drum_rotation : the angle to apply a rotational transformation to the drum, i.e. rotate the drum

    Returns
    -------
    openmc.Universe, the universe containing a control drum with infinite helium surrounding it
    """
    absorber_end_angle = absorber_start_angle + specs.absorber_sector
    # numpy trig functions take radians
    plane_min_absorber = openmc.Plane(
        a=-np.sin(absorber_start_angle * np.pi / 180),
        b=np.cos(absorber_start_angle * np.pi / 180),
        c=0,
    )  # given angle θ to start plane, equation is -sin(θ) x + cos(θ) z = 0
    plane_max_absorber = openmc.Plane(
        a=-np.sin(absorber_end_angle * np.pi / 180),
        b=np.cos(absorber_end_angle * np.pi / 180),
        c=0,
    )  # angle to end plane is absorber_sector more than θ, equation is -sin(θ+absorber_sector) x + cos(θ+absorber_sector) z = 0
    drum_internal_cyl = openmc.ZCylinder(r=specs.control_drum_radius)
    drum_absorber_outer_boundary = openmc.ZCylinder(
        r=specs.control_drum_radius + specs.absorber_thickness
    )

    reflector = openmc.Material(name=f"{drum_name}_drum_BeO")
    reflector.add_elements_from_formula("BeO")
    reflector.set_density("g/cm3", specs.BeO_density)
    reflector.add_s_alpha_beta("c_Be_in_BeO")
    reflector.add_s_alpha_beta("c_O_in_BeO")
    absorber = openmc.Material(name=f"{drum_name}_drum_B4C")
    absorber.add_elements_from_formula("B4C", enrichment=96, enrichment_target="B10")
    absorber.set_density("g/cm3", specs.B4C_density)
    drum_helium = openmc.Material(name=f"{drum_name}_drum_He")
    drum_helium.add_element("He", 1.0)
    drum_helium.set_density(
        "g/cm3", coolant_density(0.5 * (specs.inlet_T + specs.outlet_T))
    )

    drum_internal_cell = openmc.Cell(
        region=-drum_internal_cyl & +z_min & -z_max, fill=reflector
    )
    drum_absorber_ring = openmc.Cell(
        region=+z_min
        & -z_max
        & +drum_internal_cyl
        & -drum_absorber_outer_boundary
        & -plane_min_absorber
        & +plane_max_absorber,
        fill=absorber,
    )
    drum_reflector_ring = openmc.Cell(
        region=+z_min
        & -z_max
        & +drum_internal_cyl
        & -drum_absorber_outer_boundary
        & (+plane_min_absorber | -plane_max_absorber),
        fill=reflector,
    )
    drum_He = openmc.Cell(region=+drum_absorber_outer_boundary, fill=drum_helium)
    drum_univ = openmc.Universe(
        cells=[drum_internal_cell, drum_absorber_ring, drum_reflector_ring, drum_He]
    )
    drum_cell = openmc.Cell(fill=drum_univ)
    drum_cell.rotation = (
        0.0,
        0.0,
        drum_rotation,
    )  # rotate about z axis as drums will be filled into lattice which is rotated after construction
    return openmc.Universe(
        cells=[drum_cell]
    )  # return universe containing rotated drum cell


def assign_univs_in_sixth_core_ring_list(start_idx_ring_univ_list_tuples):
    """
    Assigns universes to positions which will appear in the sixth core model specified from a dictionary

    Parameters
    ----------
    start_idx_ring_univ_list_tuples : list of (idx, list(openmc.Universe), list(openmc.Universe)) tuples
                                    start_idx_ring_univ_list_tuples[0] corresponds to the first ring_list idx that appears  in the sixth core model
                                    start_idx_ring_univ_list_tuples[1] is a list of dummy universes of the correct length that will be modified
                                    start_idx_ring_univ_list_tuples[2] is the pattern of actual universes that appear in the sixth model

    Returns
    -------
    ring_list : list(list(openmc.Universe))
                the list of lists of universes which appear in the sixth core
    """
    ring_list = []
    for start_idx, ring, sixth_core_univ_list in start_idx_ring_univ_list_tuples:
        for loop_idx, univ in enumerate(sixth_core_univ_list):
            ring[start_idx + loop_idx] = univ
        ring_list.append(ring)
    ring_list.reverse()  # openmc requires the outermost ring to be specified first
    return ring_list


def sixth_core_mutliphysics_model(
    homogenize_core,
    drum_rotation,
    n_act_axial,
    n_refl_axial,
    n_particles,
    inactive_batches,
    active_batches,
):
    """
    Builds an openmc.Model object representing the sixth core GCMR

    Parameters
    ----------
    homogenize_core : bool, whether to build a homogenized sixth core or not
    drum_rotation : the angle [degrees] to synchronously rotate every control drum
    n_act_axial : number of axial layers used to build the assemblies
    n_refl_axial : number of reflector layers used to build the assemblies
    n_particles : number of particles per k-eigenvalue batch
    inactive_batches : number of inactive k-eigenvalue batches
    active_batches : number of active k-eigenvalue batches

    Returns
    -------
    openmc.Model object
    """
    model = openmc.Model()

    # collect assembly universes with z-orientation
    # axial region boundaries: | lower reflector | core | upper reflector |
    bottom_refl_low = 0
    graphite_low = specs.refl_height
    graphite_high = graphite_low + specs.active_height
    top_refl_high = graphite_high + specs.refl_height
    outer_cyl = openmc.ZCylinder(r=specs.outer_reflector_radius, boundary_type="vacuum")
    z_min = openmc.ZPlane(z0=0, boundary_type="vacuum")
    z_max = openmc.ZPlane(z0=top_refl_high, boundary_type="vacuum")
    material_dict, layer_def_dict = setup_gcmr_material_definitions()
    if homogenize_core:
        homog_fuel_cyl = openmc.ZCylinder(r=specs.fuel_compact_radius)
        fuel_universe = create_compact_universe(
            [
                (-homog_fuel_cyl, material_dict["homog_fuel"], None, None),
                (+homog_fuel_cyl, material_dict["Graphite"], None, None),
            ]
        )
        N_TRISOs = 0
        homog_poison_cyl = openmc.ZCylinder(r=specs.poison_compact_radius)
        poison_universe = create_compact_universe(
            [
                (-homog_poison_cyl, material_dict["homog_poison"], None, None),
                (+homog_poison_cyl, material_dict["Graphite"], None, None),
            ]
        )
        N_poisons = 0
    else:
        fuel_universe, N_TRISOs = make_cylinder_universe_filled_with_particle_lattice(
            specs.fuel_compact_radius,
            specs.active_height / n_act_axial,
            layer_def_dict["two_layer_triso"],
            specs.triso_pf,
            material_dict["Graphite"],
        )
        poison_universe, N_poisons = (
            make_cylinder_universe_filled_with_particle_lattice(
                specs.poison_compact_radius,
                specs.active_height / n_act_axial,
                layer_def_dict["poison"],
                specs.poison_pf,
                material_dict["Graphite"],
            )
        )
    np.savetxt(
        "packed_particles_per_layer.txt",
        [N_TRISOs, N_poisons],
        header="N_TRISOs,N_Poisons",
        fmt="%d",
        delimiter=",",
    )
    assembly_univ_dict = {}
    for assembly in assemblies.valid_assemblies:
        lower_refl_cell, core_cell, upper_refl_cell = make_assembly_cells(
            assembly,
            material_dict,
            "transmission",
            fuel_universe,
            poison_universe,
            n_act_axial,
            n_refl_axial,
            bottom_refl_low,
            graphite_low,
            graphite_high,
            top_refl_high,
            y_align=False,
        )
        assembly_univ_dict[assembly] = openmc.Universe(
            cells=[lower_refl_cell, core_cell, upper_refl_cell]
        )

    # build drum Universes in the drum-in configuration
    noon_drum = control_drum_universe(225, z_min, z_max, "noon", drum_rotation)
    one_drum = control_drum_universe(255, z_min, z_max, "one", drum_rotation)
    two_drum = control_drum_universe(285, z_min, z_max, "two", drum_rotation)

    # infinite reflector Universe
    reflector_univ = openmc.Universe(
        cells=[openmc.Cell(fill=material_dict["Reflector"])]
    )
    # make 2D hex lattice for core to allow for assembly discretization to be independent from other assemblies, drums, etc
    core_hex_lattice = openmc.HexLattice(name="core_lattice")
    core_hex_lattice.center = (0.0, 0.0)
    core_hex_lattice.orientation = "x"
    core_hex_lattice.pitch = (
        specs.lattice_flat_to_flat,
    )  # make axial pitch entire height of core
    core_hex_lattice.outer = reflector_univ

    # Initialize lists to correct size using the reflector universe as a placeholder
    dummy_rings = [[reflector_univ] * ring_num * 6 for ring_num in range(1, 8)]
    dummy_rings.insert(0, [reflector_univ])
    # fmt: off

    # (start_idx, dummy_ring_list, sixth_core_univ_list) tuples
    start_idx_ring_univ_list_tuples = [
        (0, dummy_rings[0], [assembly_univ_dict["inner_xp_gp"]]),
        (1, dummy_rings[1], [assembly_univ_dict["inner"]]),
        (1, dummy_rings[2], [assembly_univ_dict["inner_gp"], assembly_univ_dict["inner"], assembly_univ_dict["inner_xp"]]),
        (2, dummy_rings[3], [assembly_univ_dict["middle"]] * 3),
        (2, dummy_rings[4], ([assembly_univ_dict["middle_gp"], assembly_univ_dict["middle"]] + [assembly_univ_dict["outer"]] + [assembly_univ_dict["middle"],assembly_univ_dict["middle_xp"] ] )),
        (3, dummy_rings[5], ([assembly_univ_dict["outer"]] * 2 + [one_drum] + [assembly_univ_dict["outer"]] * 2)),
        (3, dummy_rings[6], ([two_drum] + [reflector_univ] * 5 + [noon_drum])),
        (4, dummy_rings[7], [reflector_univ] * 7),
    ]
    # fmt: on
    core_hex_lattice.universes = assign_univs_in_sixth_core_ring_list(
        start_idx_ring_univ_list_tuples
    )

    z_core_region = -outer_cyl & +z_min & -z_max
    rotated_core_region = z_core_region.rotate((-90.0, 0.0, 0.0))
    periodic_bounding_xplane = openmc.XPlane(x0=0, boundary_type="periodic")
    periodic_bounding_plane = openmc.Plane(
        a=-np.sqrt(3) / 3, b=0.0, c=1, boundary_type="periodic"
    )
    reactor_cell = openmc.Cell(
        region=rotated_core_region
        & +periodic_bounding_xplane
        & +periodic_bounding_plane,
        fill=core_hex_lattice,
    )
    reactor_cell.rotation = (
        -90.0,
        0.0,
        0.0,
    )  # rotate the actual hex lattice to be y-aligned
    geometry = openmc.Geometry([reactor_cell])
    geometry.merge_surfaces = True
    model.geometry = geometry

    # export materials from geometry
    mats_from_geom = openmc.Materials(list(geometry.get_all_materials().values()))
    model.materials = mats_from_geom

    mid_bbox = np.array(
        [
            specs.outer_reflector_radius * np.cos(30 * np.pi / 180) / 2,
            specs.refl_height + specs.active_height / 2,
            specs.outer_reflector_radius / 2,
        ]
    )
    half_bbox = np.array(
        [
            specs.outer_reflector_radius * np.cos(30 * np.pi / 180) / 2,
            specs.refl_height + specs.active_height / 2,
            specs.outer_reflector_radius / 2,
        ]
    )

    # rotation so flow axis is along y instead of z
    model.settings = create_sixth_core_gcmr_settings(
        n_particles, inactive_batches, active_batches, mid_bbox, half_bbox
    )

    fuel_univ_cells = list(fuel_universe.cells.values())
    lattice_containing_cell = fuel_univ_cells[
        0
    ]  # first cell in fuel univ contains TRISO lattice
    heating_tally_for_zoning = openmc.Tally(name="zoning_tally")
    heating_tally_for_zoning.scores = ["heating-local"]
    heating_tally_for_zoning.filters = [
        openmc.DistribcellFilter(cell=lattice_containing_cell)
    ]
    model.tallies = openmc.Tallies([heating_tally_for_zoning])
    return model


def create_sixth_core_gcmr_settings(
    n_particles, inactive_batches, active_batches, mid_bbox, half_bbox
):
    """
    Parameters
    ----------
    n_particles : number of particles per batch
    inactive_batches : number of inactive batches
    active_batches : number of active batches
    mid_bbox : middle of bounding box for initial neutron source distribution
    half_bbox : half of bounding box size

    Returns
    _______
    openmc.Settings object : conatins all the settings needed for the simulation
    """
    settings = openmc.Settings()
    # source definition
    system_LL = mid_bbox - half_bbox
    system_UR = mid_bbox + half_bbox
    source_dist = openmc.stats.Box(system_LL, system_UR)
    settings.source = openmc.IndependentSource(space=source_dist)
    settings.output = {"summary": False}
    # k-eigenvalue settings
    settings.particles = n_particles
    settings.inactive = inactive_batches
    settings.batches = active_batches + inactive_batches
    settings.temperature = {
        "default": 0.5 * (specs.inlet_T + specs.outlet_T),
        "method": "interpolation",
        "range": (290.0, 2501.0),
    }  # h5 library contains 293 - 2500 K
    return settings


def build_parser():

    parser = ArgumentParser()
    parser.add_argument(
        "-hc",
        "--homogenize",
        dest="homogenize_core",
        action="store_true",
        help="If specified, fully volume homogenize the TRISO particles in the OpenMC model",
    )
    parser.add_argument(
        "-r",
        "--drum_rotation",
        dest="drum_rotation",
        type=float,
        default=0.0,
        help="The drum rotation in degrees (from the drum in position): default 0.0",
    )
    parser.add_argument(
        "-nr",
        "--n_refl_axial",
        dest="n_refl_axial",
        type=int,
        default=3,
        help="Number of axial cell divisions for each reflector: default 2 per reflector",
    )
    parser.add_argument(
        "-na",
        "--n_act_axial",
        dest="n_act_axial",
        type=int,
        default=10,
        help="Number of axial cell divisions for fuel containing region: default 10",
    )
    parser.add_argument(
        "-p",
        "--n_particles",
        dest="n_particles",
        type=int,
        default=50000,
        help="Number of particles per batch: default 50000",
    )
    parser.add_argument(
        "-i",
        "--n_inactive",
        dest="n_inactive",
        type=int,
        default=50,
        help="Number of inactive batches: default 50",
    )
    parser.add_argument(
        "-a",
        "--n_active",
        dest="n_active",
        type=int,
        default=100,
        help="Number of active batches: default 100",
    )
    return parser.parse_args()


def main(
    homogenize_core,
    drum_rotation,
    n_act_axial,
    n_refl_axial,
    n_particles,
    inactive_batches,
    active_batches,
):
    units.convert_specs_to_openmc_units()
    model = sixth_core_mutliphysics_model(
        homogenize_core,
        drum_rotation,
        n_act_axial,
        n_refl_axial,
        n_particles,
        inactive_batches,
        active_batches,
    )
    model.export_to_xml()


if __name__ == "__main__":
    args = build_parser()
    if args.drum_rotation < 0 or args.drum_rotation > 180:
        raise ValueError(
            "You supplied a drum rotation outside the range [0,180], which is not allowed"
        )
    main(
        args.homogenize_core,
        args.drum_rotation,
        args.n_act_axial,
        args.n_refl_axial,
        args.n_particles,
        args.n_inactive,
        args.n_active,
    )
