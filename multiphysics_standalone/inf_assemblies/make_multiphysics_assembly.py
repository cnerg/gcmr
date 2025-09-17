import openmc
import openmc.model
import numpy as np
import math
import common_input as specs
from argparse import ArgumentParser
from pathlib import Path

import convert_specs_to_openmc_units as units


def make_assembly_cells(
    assembly,
    hex_prism_bc,
    n_act_axial,
    n_refl_axial,
    z_bottom_refl_low,
    z_graphite_low,
    z_graphite_high,
    z_top_refl_high,
    y_align=True,
):
    """
    Parameters
    ----------
    assembly : str, the name of the assembly to build
    hex_prism_bc : str, the boundary condition for the hexagonal prism bounding the assembly
    n_act_axial : int, number of axial layers in the core
    n_refl_axial: int, number of axial layers in the reflector
    z_bottom_refl_low : float, base coordinate of the reactor
    z_graphite_low: float, height of the lower reflector
    z_graphite_high: float, height of the core
    z_top_refl_high: float, height of hte upper reflector
    y_align=True: bool, whether to rotate the cells for y-flow

    Returns
    -------
    openmc.Cell, openmc.Cell, openmc.Cell : an openmc.Cell containing the lower, core, and upper lattices
    """
    # region boundaries: | lower reflector | core | upper reflector |
    # system bounding planes (need to duplicate interface planes to prevent
    # the same surface being assigned different IDS and create define valid geometry)
    zplane_min = openmc.ZPlane(z0=z_bottom_refl_low, boundary_type="vacuum")
    zplane_lower_refl_max = openmc.ZPlane(z0=z_graphite_low)
    zplane_core_min = openmc.ZPlane(z0=z_graphite_low)
    zplane_core_max = openmc.ZPlane(z0=z_graphite_high)
    zplane_upper_refl_min = openmc.ZPlane(z0=z_graphite_high)
    zplane_max = openmc.ZPlane(z0=z_top_refl_high, boundary_type="vacuum")

    # define cylinders for each compact
    fuel_cyl = openmc.ZCylinder(r=specs.fuel_compact_radius)
    poison_cyl = openmc.ZCylinder(r=specs.poison_compact_radius)
    coolant_cyl = openmc.ZCylinder(r=specs.coolant_compact_radius)
    moderator_cyl = openmc.ZCylinder(r=specs.moderator_compact_radius)
    coating_boundary = openmc.ZCylinder(
        r=specs.moderator_compact_radius + specs.Cr_thickness
    )
    envelope_boundary = openmc.ZCylinder(
        r=specs.moderator_compact_radius + specs.Cr_thickness + specs.FeCrAl_thickness
    )
    control_cyl = openmc.ZCylinder(r=specs.control_compact_radius)

    # create components for 3D lattice element bounds
    dz_core = specs.active_height / n_act_axial
    dz_refl = specs.refl_height / n_refl_axial

    # the bounds of this region need to correpond to the lattice element
    # the center of triso_region maps to the center of the lattice element
    core_lattice_elem_lower_bound = openmc.ZPlane(z0=-dz_core / 2)
    core_lattice_elem_upper_bound = openmc.ZPlane(z0=dz_core / 2)

    triso_region = (
        +core_lattice_elem_lower_bound & -core_lattice_elem_upper_bound & -fuel_cyl
    )

    poison_region = (
        +core_lattice_elem_lower_bound & -core_lattice_elem_upper_bound & -poison_cyl
    )

    #### MATERIALS ####
    material_dict = create_gcmr_materials()

    triso_layer_tuple_list = [
        (specs.kernel_radius, material_dict["Fuel"]),
        (specs.buffer_radius, material_dict["Buffer"]),
        (specs.PyC1_radius, material_dict["PyC"]),
        (specs.SiC_radius, material_dict["SiC"]),
        (specs.PyC2_radius, material_dict["PyC"]),
    ]
    # user two-layer TRISO model
    material_dict["non_fuel_layer"] = homogenize(triso_layer_tuple_list)

    # must add s(a,b) after mix_materials call in homogenize
    material_dict["Buffer"].add_s_alpha_beta("c_Graphite")
    material_dict["PyC"].add_s_alpha_beta("c_Graphite")
    material_dict["Graphite"].add_s_alpha_beta("c_Graphite")

    layer_def_dict = {}
    layer_def_dict["two_layer_triso"] = [
        (specs.kernel_radius, material_dict["Fuel"]),
        (specs.PyC2_radius, material_dict["non_fuel_layer"]),
    ]
    layer_def_dict["poison"] = [
        (specs.Gd2O3_poison_radius, material_dict["Poison"]),
        (specs.buffer_poison_radius, material_dict["Buffer"]),
        (specs.PyC_poison_radius, material_dict["PyC"]),
    ]

    triso_lattice, N_TRISOs = create_and_pack_spheres_into_lattice(
        layer_def_dict["two_layer_triso"],
        triso_region,
        specs.triso_pf,
        material_dict["Graphite"],
    )

    poison_lattice, N_poisons = create_and_pack_spheres_into_lattice(
        layer_def_dict["poison"],
        poison_region,
        specs.poison_pf,
        material_dict["Graphite"],
    )

    # create dictionaries to contain data common to each axial_region
    universe_list_dict = {}
    outer_univ_dict = {}
    hex_boundary_region_dict = {}
    for axial_region, mat, temp in [
        ("lower", material_dict["Reflector"], specs.inlet_T),
        ("core", material_dict["Graphite"], (specs.inlet_T + specs.outlet_T) / 2),
        ("upper", material_dict["Reflector"], specs.outlet_T),
    ]:
        outer_cell = openmc.Cell(fill=mat)
        outer_cell.temperature = temp
        outer_univ_dict[axial_region] = openmc.Universe(cells=(outer_cell,))

        hex_boundary_region_dict[axial_region] = openmc.model.HexagonalPrism(
            edge_length=specs.lattice_flat_to_flat / math.sqrt(3),
            orientation="y",
            boundary_type=hex_prism_bc,
        )

        # universe lists to append for each lattice layer
        universe_list_dict[axial_region] = []

    # lower reflector hexagonal lattice
    lower_reflector_lattice = openmc.HexLattice(name=f"{assembly}_lower_refl")
    lower_reflector_lattice.pitch = (
        specs.pin_lattice_pitch,
        dz_refl,
    )  # pin pitch within the lattice, dz_refl pitch between layers
    lower_reflector_lattice.center = (0.0, 0.0, z_graphite_low / 2)
    lower_reflector_lattice.outer = outer_univ_dict["lower"]

    # build lower reflector
    for refl_layer in range(n_refl_axial):
        z_mid = dz_core * (1 / 2 + refl_layer)
        # create a new coolant material for this layer/temperaure
        coolant = openmc.Material(name=f"coolant_{z_mid}")
        coolant.set_density("g/cm3", coolant_density(specs.inlet_T))
        coolant.add_element("He", 1.0)
        reflector_universe = create_compact_universe(
            [
                (-coolant_cyl, material_dict["Reflector"], specs.inlet_T),
                (+coolant_cyl, material_dict["Reflector"], specs.inlet_T),
            ]
        )
        coolant_universe = create_compact_universe(
            [
                (-coolant_cyl, coolant, specs.inlet_T),
                (+coolant_cyl, material_dict["Reflector"], specs.inlet_T),
            ]
        )
        lr_univ_dict = {"coolant": coolant_universe, "reflector": reflector_universe}
        universe_list_dict["lower"].append(
            build_reflector_ring_lists(assembly, "lower", lr_univ_dict)
        )

    lower_reflector_lattice.universes = universe_list_dict["lower"]

    core_lattice = openmc.HexLattice(name=f"{assembly}_assembly")
    core_lattice.pitch = (
        specs.pin_lattice_pitch,
        dz_core,
    )  # pin pitch within the lattice, dz_core pitch between layers
    core_lattice.center = (0.0, 0.0, z_top_refl_high / 2)
    core_lattice.outer = outer_univ_dict["core"]

    # build active core
    for core_layer in range(n_act_axial):
        z_mid = z_graphite_low + dz_core * (1 / 2 + core_layer)

        # create a new coolant material for this layer/temperaure
        coolant = openmc.Material(name=f"coolant_{z_mid}")
        T_coolant_mid = coolant_temp(
            specs.inlet_T, specs.outlet_T, specs.active_height, z_mid - z_graphite_low
        )
        coolant.set_density("g/cm3", coolant_density(T_coolant_mid))
        coolant.add_element("He", 1.0)

        # fill control rod chamber with helium at average of inlet and outlet temp
        control_rod_He = openmc.Material(name="control_rod_He")
        T_control = 0.5 * (specs.inlet_T + specs.outlet_T)
        control_rod_He.set_density("g/cm3", coolant_density(T_control))
        control_rod_He.add_element("He", 1.0)
        # fmt:off
        control_rod_universe = create_compact_universe(
            [
                (-control_cyl, control_rod_He, T_control),
                (+control_cyl, material_dict["Graphite"], T_coolant_mid),
            ]
        )
        fuel_universe = create_compact_universe(
            [
                (-fuel_cyl, triso_lattice, T_coolant_mid),
                (+fuel_cyl, material_dict["Graphite"], T_coolant_mid),
            ]
        )
        poison_universe = create_compact_universe(
            [
                (-poison_cyl, poison_lattice, T_coolant_mid),
                (+poison_cyl, material_dict["Graphite"], T_coolant_mid),
            ]
        )
        moderator_universe = create_compact_universe(
            [
                (-moderator_cyl, material_dict["Moderator"], T_coolant_mid),
                (+moderator_cyl & -coating_boundary, material_dict["Chromium"], T_coolant_mid),
                (+coating_boundary & -envelope_boundary, material_dict["Envelope"], T_coolant_mid),
                (+envelope_boundary, material_dict["Graphite"], T_coolant_mid),
            ]
        )
        coolant_universe = create_compact_universe(
            [
                (-coolant_cyl, coolant, T_coolant_mid),
                (+coolant_cyl, material_dict["Graphite"], T_coolant_mid),
            ]
        )
        graphite_universe = create_compact_universe(
            [
                (-fuel_cyl, material_dict["Graphite"], T_coolant_mid),
                (+fuel_cyl, material_dict["Graphite"], T_coolant_mid),
            ]
        )
        core_univ_dict = {
            "control_rod_He": control_rod_universe,
            "coolant": coolant_universe,
            "fuel": fuel_universe,
            "poison": poison_universe,
            "moderator": moderator_universe,
            "graphite": graphite_universe,
        }

        universe_list_dict["core"].append(build_core_ring_lists(assembly, core_univ_dict))
        # fmt:on

    core_lattice.universes = universe_list_dict["core"]

    # upper reflector lattice
    upper_reflector_lattice = openmc.HexLattice(name=f"{assembly}_upper_refl")
    upper_reflector_lattice.pitch = (
        specs.pin_lattice_pitch,
        dz_refl,
    )  # pin pitch within the lattice, dz_refl pitch between layers
    upper_reflector_lattice.center = (0.0, 0.0, (z_graphite_high + z_top_refl_high) / 2)
    upper_reflector_lattice.outer = outer_univ_dict["upper"]

    # build upper reflector
    for refl_layer in range(n_refl_axial):
        z_mid = z_graphite_high + dz_refl * (1 / 2 + refl_layer)
        # create a new coolant material for this layer/temperaure
        coolant = openmc.Material(name=f"coolant_{z_mid}")
        coolant.set_density("g/cm3", coolant_density(specs.inlet_T))
        coolant.add_element("He", 1.0)
        reflector_universe = create_compact_universe(
            [
                (-coolant_cyl, material_dict["Reflector"], specs.outlet_T),
                (+coolant_cyl, material_dict["Reflector"], specs.outlet_T),
            ]
        )

        coolant_universe = create_compact_universe(
            [
                (-coolant_cyl, coolant, specs.outlet_T),
                (+coolant_cyl, material_dict["Reflector"], specs.outlet_T),
            ]
        )
        upper_control_rod_universe = create_compact_universe(
            [
                (-control_cyl, material_dict["control_rod"], specs.outlet_T),
                (+control_cyl, material_dict["Reflector"], specs.outlet_T),
            ]
        )
        ur_univ_dict = {
            "coolant": coolant_universe,
            "reflector": reflector_universe,
            "control_rod": upper_control_rod_universe,
        }
        universe_list_dict["upper"].append(
            build_reflector_ring_lists(assembly, "upper", ur_univ_dict)
        )

    upper_reflector_lattice.universes = universe_list_dict["upper"]

    if y_align:
        # rotate regions and cells to align geometry to the y-axis
        lower_refl_region = (
            -hex_boundary_region_dict["lower"] & +zplane_min & -zplane_lower_refl_max
        )
        rotated_region = lower_refl_region.rotate((-90.0, 0.0, 0.0), inplace=True)
        lower_refl_cell = openmc.Cell(
            region=rotated_region,
            fill=lower_reflector_lattice,
        )
        lower_refl_cell.rotation = (-90.0, 0.0, 0.0)
        core_region = (
            -hex_boundary_region_dict["core"] & +zplane_core_min & -zplane_core_max
        )
        rotated_region = core_region.rotate((-90.0, 0.0, 0.0), inplace=True)
        core_cell = openmc.Cell(
            region=rotated_region,
            fill=core_lattice,
        )
        core_cell.rotation = (-90.0, 0.0, 0.0)
        upper_refl_region = (
            -hex_boundary_region_dict["upper"] & +zplane_upper_refl_min & -zplane_max
        )
        rotated_region = upper_refl_region.rotate((-90.0, 0.0, 0.0), inplace=True)
        upper_refl_cell = openmc.Cell(
            region=rotated_region,
            fill=upper_reflector_lattice,
        )
        upper_refl_cell.rotation = (-90.0, 0.0, 0.0)
    else:
        lower_refl_cell = openmc.Cell(
            region=-hex_boundary_region_dict["lower"]
            & +zplane_min
            & -zplane_lower_refl_max,
            fill=lower_reflector_lattice,
        )
        core_cell = openmc.Cell(
            region=-hex_boundary_region_dict["core"]
            & +zplane_core_min
            & -zplane_core_max,
            fill=core_lattice,
        )
        upper_refl_cell = openmc.Cell(
            region=-hex_boundary_region_dict["upper"]
            & +zplane_upper_refl_min
            & -zplane_max,
            fill=upper_reflector_lattice,
        )

    return lower_refl_cell, core_cell, upper_refl_cell


def assembly_multiphysics_model(
    assembly,
    n_refl_axial,
    n_act_axial,
    n_particles,
    inactive_batches,
    active_batches,
):
    """ """
    model = openmc.Model()

    lower_refl_cell, core_cell, upper_refl_cell = make_assembly_cells(
        assembly,
        "reflective",
        n_act_axial,
        n_refl_axial,
        0.0,
        specs.refl_height,
        specs.refl_height + specs.active_height,
        2 * specs.refl_height + specs.active_height,
    )
    geometry = openmc.Geometry([lower_refl_cell, core_cell, upper_refl_cell])
    model.geometry = geometry

    # export materials from geometry
    mats_from_geom = list(geometry.get_all_materials().values())
    model.materials = mats_from_geom

    # rotation so flow axis is along y instead of z
    mid_bbox = np.array([0, specs.refl_height + specs.active_height / 2, 0])
    half_bbox = np.array(
        [
            specs.lattice_flat_to_flat / 2,
            specs.active_height / 2,
            specs.lattice_flat_to_flat / math.sqrt(3),
        ]
    )
    model.settings = create_gcmr_settings(
        n_particles, inactive_batches, active_batches, mid_bbox, half_bbox
    )
    return model


def create_and_pack_spheres_into_lattice(
    layer_tuple_list, pack_region, packing_fraction, background_mat
):
    """
    This function creates a lattice of packed spheres which can be used in geometry building. It returns the lattice and the number of spheres in it.

    Parameters
    ----------
    layer_tuple_list : a list of (rad,mat) tuples where rad is outer radius of and mat is the material within that layer
    pack_region : the openmc.Region object to pack the spheres into
    packing_fraction : the volumetric fraction the spheres should occupy in the region
    background_mat : the material found outside the spheres in the region

    Returns
    -------
    lattice : an openmc.RectLattice containing the spherical particle universes at the randomly generated positions
    N_spheres : the number spheres in the lattice

    """
    if any(len(tup) != 2 for tup in layer_tuple_list):
        print(f"tuple list: {layer_tuple_list}")
        raise TypeError(
            "At least one tuple in the tuple list does not contain two items: (rad, mat)"
        )

    radii = [tup[0] for tup in layer_tuple_list]
    if any([radii[idx + 1] <= radii[idx] for idx in range(len(radii) - 1)]):
        print(f"radii: {radii}")
        raise ValueError(
            "At least one radius in the tuple list does not proceed in monotonically increasing order"
        )

    sphere_list = [
        openmc.Sphere(r=r) for r in radii
    ]  # only make a sphere for each internal radius

    spherical_cell_list = []

    # center of spherical particle
    spherical_cell_list.append(
        openmc.Cell(fill=layer_tuple_list[0][1], region=-sphere_list[0])
    )

    # loop through all internal layers
    for layer_idx, tup in enumerate(layer_tuple_list[1:-1], start=1):
        spherical_cell_list.append(
            openmc.Cell(
                fill=tup[1],
                region=+sphere_list[layer_idx - 1] & -sphere_list[layer_idx],
            )
        )

        # add last material outside second to last sphere
    if len(layer_tuple_list) > 1:
        spherical_cell_list.append(
            openmc.Cell(fill=layer_tuple_list[-1][1], region=+sphere_list[-2])
        )

    concentric_sphere_univ = openmc.Universe(cells=spherical_cell_list)
    centers = openmc.model.pack_spheres(
        radius=radii[-1], region=pack_region, pf=packing_fraction, seed=124848351
    )
    spheres = [
        openmc.model.TRISO(radii[-1], concentric_sphere_univ, center)
        for center in centers
    ]
    N_spheres = len(spheres)

    LL_region, UR_region = pack_region.bounding_box
    shape = (3, 3, 3)
    pitch = (UR_region - LL_region) / shape
    lattice = openmc.model.create_triso_lattice(
        spheres, LL_region, pitch, shape, background_mat
    )
    return lattice, N_spheres


def multiphysics_ring_list(univ_clone_tuple_list, ring):
    """
    This function accepts a list of tuples where the first entry is an openmc.Universe object and the second is a boolean whether or not to clone this universe before adding it to the list for a given ring.
    Parameters
    ----------
    univ_clone_tuple_list : list of (openmc.Universe, clone) tuples
    ring: integer specifying which ring a list is being created for

    Returns
    -------
    list of openmc.Universe objects
    """
    if not isinstance(ring, int) or ring < 1:
        raise ValueError("The ring number must be an integer one or greater.")

    # rings increase length in intervals of 6
    num_univs = ring * 6
    ring_list = []

    if len(univ_clone_tuple_list) != num_univs:
        raise ValueError(
            f"The number of universes supplied for the given ring number (ring {ring}) is incorrect. It should be {num_univs} however {len(univ_clone_tuple_list)} were supplied"
        )

    for univ, clone in univ_clone_tuple_list:
        if clone:
            ring_list.append(univ.clone())
        else:
            ring_list.append(univ)

    return ring_list


def create_compact_universe(tuple_list=[]):
    """
    Creates a universe for a given tuples list of (region, fill, temp) tuples. The regions, ordered from inner most to outer most, represent the spaces between surfaces containing each other and are paired with the material and temperature of that region.

    For example, consider the surfaces S0, S1, ..., SN in which S1 contians S0, S2 contains S1, and so on. Define the region R0 as the space inside S0, R1 as the space between S0 and S1, R2 as the space between S2 and S1 and so on with corresponding fills F0, F1, F2, ... at temperatures T0, T1, T2, ... .

    This funciton would return a universe created from a list of cells with the following tuples of properties (R0,F0,T0), (R1,F1,T1), (R2,F2,T2), and so on


    Parameters
    ----------
    tuple_list : list of (region, fill, temp) tuples

    Returns
    -------
    openmc.Universe object
    """
    if len(tuple_list) == 0 or any(len(tup) != 3 for tup in tuple_list):
        print(f"supplied a list of {tuple_list}")
        raise TypeError("At least one tuple in the tuple list has the incorrect size")

    cells = []

    for region, fill, temp in tuple_list:
        Cell = openmc.Cell(region=region, fill=fill)
        Cell.temperature = temp
        cells.append(Cell)
    return openmc.Universe(cells=cells)


def build_reflector_ring_lists(assembly, lower_upper, univ_dict):
    """
    Assembles a list of ring lists corresponding to the assembly for the upper or lower
    reflector. If an unexpected universe is passed, the function throws a ValueError.

    Parameters
    ----------
    assembly : str
        the assembly ring list to build
    lower_upper : str
        whether to build the lower or upper reflector list
    univ_dict : dictionary (key: str -> value: openmc.Universe)
        a dictionary of valid universes included in the ring lists keyed by universe type

    Returns
    ----------
    list of lists of openmc.Universe(s)
        the length of each list in the list depends on the corresponding ring
    """
    if assembly not in [
        "central",
        "inner",
        "inner_xp",
        "inner_gp",
        "middle",
        "middle_xp",
        "middle_gp",
        "outer",
    ]:
        raise ValueError(f"The specified assembly {assembly} is not a valid choice")
    if lower_upper not in ["lower", "upper"]:
        raise ValueError(f"Provided {lower_upper} and it was not lower or upper")
    valid_univ_keys = ["coolant", "reflector"]
    if lower_upper == "upper":
        valid_univ_keys.append("control_rod")
        control_rod_universe = univ_dict["control_rod"]
    if any(key not in valid_univ_keys for key in univ_dict.keys()):
        raise ValueError(
            f"An invalid key was passed in the universe dictionary. The acceptable keys are {valid_univ_keys}. \n The passed keys are: {univ_dict.keys()}"
        )

    # grab universes from dictionary
    coolant_universe = univ_dict["coolant"]
    reflector_universe = univ_dict["reflector"]

    # fmt: off
    central_ring = [control_rod_universe if lower_upper == "upper" else reflector_universe] if assembly == "middle" else [coolant_universe]
    ring_1 = multiphysics_ring_list([(reflector_universe, False)] * 6, ring=1)
    ring_2 = multiphysics_ring_list([(reflector_universe, False), (coolant_universe, True)] * 6, ring=2)
    ring_3 = multiphysics_ring_list([(coolant_universe, True), (reflector_universe, False), (reflector_universe, False)] * 6, ring=3)
    ring_4 = multiphysics_ring_list([(reflector_universe, False), (reflector_universe, False), (coolant_universe, True), (reflector_universe, False)] * 6, ring=4)
    ring_5 = multiphysics_ring_list([(reflector_universe, False), (coolant_universe, True), (reflector_universe, False), (reflector_universe, False), (coolant_universe, True)] * 6, ring=5)
    BeO_ring = multiphysics_ring_list([(reflector_universe, False)] * 36, ring=6)
    # fmt: on

    return [BeO_ring, ring_5, ring_4, ring_3, ring_2, ring_1, central_ring]


def build_core_ring_lists(assembly, univ_dict):
    """
    Assembles a list of ring lists corresponding to the assembly core.
    If an unexpected universe is passed, the function throws a ValueError.

    Parameters
    ----------
    assembly : str
        the assembly ring list to build
    univ_dict : dictionary (key: str -> value: openmc.Universe)
        a dictionary of valid universes included in the ring lists keyed by universe type

    Returns
    ----------
    list of lists of openmc.Universe(s)
        the length of each list in the list depends on the corresponding ring
    """
    if assembly not in [
        "central",
        "inner",
        "inner_xp",
        "inner_gp",
        "middle",
        "middle_xp",
        "middle_gp",
        "outer",
    ]:
        raise ValueError(f"The specified assembly {assembly} is not a valid choice")
    valid_univ_keys = [
        "control_rod_He",
        "coolant",
        "fuel",
        "poison",
        "moderator",
        "graphite",
    ]
    if any(key not in valid_univ_keys for key in univ_dict.keys()):
        raise ValueError(
            f"An invalid key was passed in the universe dictionary. The acceptable"
            f"keys are {valid_univ_keys}. \n The passed keys are: {univ_dict.keys()}"
        )
    # grab universes from dictionary
    control_rod_He_universe = univ_dict["control_rod_He"]
    coolant_universe = univ_dict["coolant"]
    fuel_universe = univ_dict["fuel"]
    poison_universe = univ_dict["poison"]
    moderator_universe = univ_dict["moderator"]
    graphite_universe = univ_dict["graphite"]
    # fmt: off
    # grab the correct central / corner based on assembly
    central_ring = [control_rod_He_universe] if assembly in ["middle","middle_xp","middle_gp"] else [coolant_universe] 
    ring_5_corner = poison_universe if assembly in ["inner","inner_xp","inner_gp"] else fuel_universe
    # ring lists
    ring_1 = multiphysics_ring_list([(fuel_universe, False)] * 6, ring=1)
    ring_2 = multiphysics_ring_list([(poison_universe, False), (coolant_universe, True)] * 6, ring=2)
    ring_3 = multiphysics_ring_list([(coolant_universe, True), (fuel_universe, False), (fuel_universe, False)] * 6, ring=3)
    ring_4 = multiphysics_ring_list([(moderator_universe, False), (fuel_universe, False), (coolant_universe, True), (fuel_universe, False)] * 6, ring=4)
    ring_5 = multiphysics_ring_list([(ring_5_corner, False), (coolant_universe, True), (fuel_universe, False), (fuel_universe, False), (coolant_universe,True)] * 6, ring=5)
    graphite_ring = multiphysics_ring_list([(graphite_universe, False)] * 36, ring=6)
    # fmt: on
    univ_list = [graphite_ring, ring_5, ring_4, ring_3, ring_2, ring_1, central_ring]

    # xp
    xp_replacer_indices = [
        [],
        [4, 5],
        [],
        [10, 11, 13, 14, 16, 17],
        [13, 15, 17, 19, 21, 23],
        [17, 18, 20, 22, 23, 25, 27, 28],
    ]
    xp_replacer_indices.reverse()
    # gp
    gp_replacer_indices = [
        [],
        [0, 1],
        [],
        [1, 2, 4, 5, 16, 17],
        [1, 3, 5, 7, 21, 23],
        [0, 2, 3, 5, 7, 8, 27, 28],
    ]
    gp_replacer_indices.reverse()

    print(f"xp {xp_replacer_indices}")
    print(f"gp {gp_replacer_indices}")

    # replace universes across from x-plane
    if assembly[-2:] == "xp":
        univ_list = replace_fuel_in_univ_list(
            univ_list, xp_replacer_indices, graphite_universe
        )
    # replace universes across general plane
    if assembly[-2:] == "gp":
        univ_list = replace_fuel_in_univ_list(
            univ_list, gp_replacer_indices, graphite_universe
        )
    # replace unvierses across both planes by calling both replacement functions
    if assembly == "central":
        univ_list = replace_fuel_in_univ_list(
            univ_list, xp_replacer_indices, graphite_universe
        )
        univ_list = replace_fuel_in_univ_list(
            univ_list, gp_replacer_indices, graphite_universe
        )

    return univ_list


def replace_fuel_in_univ_list(univ_list, replacer_indices, replacement_univ):
    """
    Replaces univereses with replacement_univ in the univ_list given a list of
    universe lists (for a hexagonal lattice), indices to replace in each list
    and a replacement universe.
    """
    if type(replacement_univ) is not type(openmc.Universe()):
        raise TypeError(
            f"You've attempted to pass {replacement_univ} which is not of type openmc.Universe. Please pass a universe instead."
        )
    for ring_idx, ring in enumerate(univ_list):
        for remove_idx in replacer_indices[ring_idx]:
            ring[remove_idx] = replacement_univ

    return univ_list


def coolant_temp(t_in, t_out, l, z):
    """
    Computes the coolant temperature based on an expected sine power distribution
    for a specified temperature rise. This gives a reasonable estimate of an
    initial coolant temperature distribution.  Derived from heat balance on fluid:
    m_dot cp dT = A*q'''(z) dz
    Integrating both sides from the inlet at z=0 to an arbitrary point z combined
    with integrating both sides over the whole domain (0 to H) allows the formula
    to be written in terms of only the change in temperarture over the whole channel
    and the channel length

    Parameters
    ----------

    t_in : float
        Inlet temperature of the channel
    t_out : float
        Outlet temperature of the channel
    l : float
        Length of the channel
    z : float or 1-D numpy.array
        Axial position where the temperature will be computed

    Returns
    -------
        float or 1-D numpy array of float depending on z
    """
    dT = t_out - t_in
    t = t_in + (dT / 2) * (1 - np.cos(math.pi * z / l))
    return t


def coolant_density(t):
    """
    Computes the helium density (g/cm3) from temperature assuming a fixed operating pressure.
    The correlation below comes from MOOSE's HeliumFluidProperties::rho_from_p_T function.

    Parameters
    ----------

    t : float
      Fluid temperature

    Returns
    _______
      float or 1-D numpy array of float depending on t
    """

    p_in_bar = specs.outlet_P * 1.0e-5
    return 48.14 * p_in_bar / (t + 0.4446 * p_in_bar / math.pow(t, 0.2)) / 1000


def create_gcmr_materials():
    material_dict = {}

    reflector = openmc.Material(name="Reflector")
    reflector.set_density("g/cm3", specs.BeO_density)
    reflector.add_element("Be", 1.0)
    reflector.add_element("O", 1.0)
    reflector.add_s_alpha_beta("c_Be_in_BeO")
    reflector.add_s_alpha_beta("c_O_in_BeO")
    material_dict["Reflector"] = reflector

    fuel = openmc.Material(name="Fuel")
    fuel.set_density("g/cm3", specs.kernel_density)
    fuel.add_nuclide("U235", 6.8794e-02)
    fuel.add_nuclide("U238", 2.7604e-01)
    fuel.add_element("C", 1.3793e-01)
    fuel.add_nuclide("O16", 5.1724e-01)
    material_dict["Fuel"] = fuel

    buffer = openmc.Material(name="Buffer")
    buffer.set_density("g/cm3", specs.buffer_density)
    buffer.add_element("C", 1.0)
    material_dict["Buffer"] = buffer

    PyC = openmc.Material(name="PyC")
    PyC.set_density("g/cm3", specs.PyC_density)
    PyC.add_element("C", 1.0)
    material_dict["PyC"] = PyC

    SiC = openmc.Material(name="SiC")
    SiC.set_density("g/cm3", specs.SiC_density)
    SiC.add_element("C", 0.5)
    SiC.add_element("Si", 0.5)
    material_dict["SiC"] = SiC

    graphite = openmc.Material(name="Graphite")
    graphite.set_density("g/cm3", specs.graphite_density)
    graphite.add_element("C", 1.0)
    material_dict["Graphite"] = graphite

    moderator = openmc.Material(name="Moderator")
    moderator.set_density("g/cm3", specs.YH2_density)
    moderator.add_element("H", 1.8)  # report uses YH1.8
    moderator.add_element("Y", 1.0)
    moderator.add_s_alpha_beta("c_Y_in_YH2")
    moderator.add_s_alpha_beta("c_H_in_YH2")
    material_dict["Moderator"] = moderator

    chromium = openmc.Material(name="Chromium")
    chromium.add_element("Cr", 1.0)
    chromium.set_density("g/cm3", specs.Cr_density)
    material_dict["Chromium"] = chromium

    # FeCrAl envelope - (properties at 900K)
    envelope = openmc.Material(name="Envelope")
    envelope.set_density("g/cm3", specs.FeCrAl_density)
    envelope.add_nuclide("Cr50", 8.6800e-03)
    envelope.add_nuclide("Cr52", 1.6762e-01)
    envelope.add_nuclide("Cr53", 1.8980e-02)
    envelope.add_nuclide("Cr54", 4.7200e-03)
    envelope.add_nuclide("Fe54", 4.3790e-02)
    envelope.add_nuclide("Fe56", 6.9249e-01)
    envelope.add_nuclide("Fe57", 1.6610e-02)
    envelope.add_nuclide("Fe58", 2.1140e-03)
    envelope.add_nuclide("Al27", 4.5000e-02)
    material_dict["Envelope"] = envelope

    # Gd2O3 Poison - burnable absorber
    poison = openmc.Material(name="Poison")
    poison.set_density("g/cm3", specs.Gd2O3_density)
    poison.add_elements_from_formula("Gd2O3")
    poison.depletable = True  # set depletable so Gd2O3 can burnup
    material_dict["Poison"] = poison

    # B4C - for control rod
    control_rod = openmc.Material(name="control_rod")
    control_rod.set_density("g/cm3", specs.B4C_density)
    control_rod.add_elements_from_formula("B4C")
    control_rod.depletable = True  # set depletable so boron can burnup
    material_dict["control_rod"] = control_rod

    return material_dict


def homogenize(layer_tuple_list, include_fuel=False, background_mat=None):
    """
    This function creates a material homogenized in the way according to the function arguments.
    It is designed to work for any of the three homogenization strategies provided as a command line argument

    Parameters
    ----------
    layer_tuple_list : a list of (rad,mat) tuples. rad is outer radius of the layer and mat is the material within that layer
    include_fuel : bool, optional.
        whether to include the fuel in the homogenization
    background_mat : openmc.Material, optional.
        material that the spherical particles are packed into in the explicit case. if specified, it's included in the homogenization

    Returns
    _______
    openmc.Material : homogenized material
    """

    radii = [0.0] + [
        tup[0] for tup in layer_tuple_list
    ]  # add zero to unify fraction formula
    mats = [tup[1] for tup in layer_tuple_list]

    # compute the volume fraction of each material
    layer_frac = (
        np.power(radii[1:], 3) - np.power(radii[:-1], 3)
    ) / specs.PyC2_radius**3
    v_frac_fuel = (
        layer_frac[0] * specs.triso_pf
    )  # fraction of space fuel kernel occupies
    v_frac_non_fuel = 1 - v_frac_fuel  # fraction of volume outside the fuel

    if include_fuel:
        name = "homog_fuel"
        # for full_volume homogenization, require background material be set
        if background_mat is None:
            raise ValueError(
                "You've tried to fully homogenize without specifying a background material, which is not supported."
            )
        v_frac_in_homog_mat = (
            layer_frac * specs.triso_pf
        )  # multiply TRISO volume fraction by pf and normalize to total volume to find proportion in new homog mat
        mats.append(background_mat)
        v_frac_in_homog_mat = np.append(
            v_frac_in_homog_mat, 1 - specs.triso_pf
        )  # append fraction background material is to volume fracs, should by 1 now
    else:
        del mats[0]  # remove fuel from mats
        v_frac_in_homog_mat = (
            layer_frac[1:] * specs.triso_pf / v_frac_non_fuel
        )  # remove fuel from layer_frac
        if background_mat is not None:
            # homogenizing all non-triso layers and the background mat
            name = "outside_fuel"
            mats.append(background_mat)
            v_frac_in_homog_mat = np.append(
                v_frac_in_homog_mat, (1 - specs.triso_pf) / v_frac_non_fuel
            )
        else:
            # homogenizing all non triso layers to create a two-layer triso
            name = "non_fuel_layer"
            # no fuel and no background means homog only non-fuel TRISO layers
            v_frac_in_homog_mat = v_frac_in_homog_mat / sum(
                v_frac_in_homog_mat
            )  # normalize

    if np.any(v_frac_in_homog_mat[v_frac_in_homog_mat > 1]) or np.any(
        v_frac_in_homog_mat[v_frac_in_homog_mat < 0]
    ):
        print(f"list of material fractions: {v_frac_in_homog_mat}")
        raise ValueError(
            "One or more material fractions computed was not between 0 and 1"
        )

    homog_mat = openmc.Material.mix_materials(
        mats, percent_type="vo", fracs=v_frac_in_homog_mat, name=name
    )
    homog_mat.add_s_alpha_beta("c_Graphite")
    return homog_mat


def create_gcmr_settings(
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
    # chose isotropic distribution within active core bbox
    system_LL = mid_bbox - half_bbox
    system_UR = mid_bbox + half_bbox
    source_dist = openmc.stats.Box(system_LL, system_UR)
    source = openmc.IndependentSource(space=source_dist)
    settings.output = {"summary": False}
    settings.source = source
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
    valid_assemblies = [
        "central",
        "inner",
        "inner_xp",
        "inner_gp",
        "middle",
        "middle_xp",
        "middle_gp",
        "outer",
        "outer_xp",
        "outer_gp",
    ]

    parser = ArgumentParser()
    current_assembly = Path.cwd().stem
    if current_assembly not in valid_assemblies:
        current_assembly = None
    parser.add_argument(
        "--assembly",
        dest="assembly",
        choices=valid_assemblies,
        default=current_assembly,
        help="Assembly type to build",
    )
    parser.add_argument(
        "-nr",
        "--n_refl_axial",
        dest="n_refl_axial",
        type=int,
        default=2,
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


def main(assembly, n_refl_axial, n_act_axial, n_particles, n_inactive, n_active):
    # convert length unit parameters to cm
    units.convert_specs_to_openmc_units()
    # create model object
    model = assembly_multiphysics_model(
        assembly,
        n_refl_axial,
        n_act_axial,
        n_particles,
        n_inactive,
        n_active,
    )
    model.export_to_xml()


if __name__ == "__main__":
    args = build_parser()

    main(
        args.assembly,
        args.n_refl_axial,
        args.n_act_axial,
        args.n_particles,
        args.n_inactive,
        args.n_active,
    )
