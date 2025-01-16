import openmc
import openmc.model
import numpy as np
import math
import common_input as specs
from argparse import ArgumentParser


def infinite_asembly(
    n_refl_axial, n_act_axial, n_particles, inactive_batches, active_batches
):
    #### SYSTEM PARAMETERS ####
    cm_per_m = 100
    inlet_temp = specs.inlet_T  # K
    outlet_temp = specs.outlet_T  # K
    triso_radii = [
        specs.kernel_radius * cm_per_m,
        specs.buffer_radius * cm_per_m,
        specs.PyC1_radius * cm_per_m,
        specs.SiC_radius * cm_per_m,
    ]  # cm
    poison_radii = [specs.poison_kernel_radius * cm_per_m, specs.buffer_poison_radius * cm_per_m]
    # compact radii
    r_triso_compact = specs.fuel_compact_radius * cm_per_m  # cm
    r_moderator = specs.moderator_compact_radius * cm_per_m  # cm
    d_coating = specs.Cr_thickness * cm_per_m  # cm
    d_envelope = specs.FeCrAl_thickness * cm_per_m  # cm
    r_poison_compact = specs.poison_compact_radius * cm_per_m  # cm
    r_coolant = specs.coolant_compact_radius * cm_per_m  # cm
    r_control = specs.control_compact_radius * cm_per_m  # cm
    # axial lengths
    pin_lattice_pitch = specs.pin_lattice_pitch * cm_per_m
    H_act = specs.active_height * cm_per_m
    H_refl = specs.refl_height * cm_per_m

    model = openmc.Model()

    #### MATERIALS ####
    # Beryllium Oxide Reflector
    reflector = openmc.Material(name="reflector")
    reflector.set_density("g/cm3", 3.01)
    reflector.add_element("Be", 1.0)
    reflector.add_element("O", 1.0)
    reflector.add_s_alpha_beta("c_Be_in_BeO")
    reflector.add_s_alpha_beta("c_O_in_BeO")

    # create coolant for inlet and outlet temperatures (and densities)
    inlet_coolant = openmc.Material(name="inlet_coolant")
    inlet_coolant.set_density("g/cm3", coolant_density(inlet_temp))
    inlet_coolant.add_element("He", 1.0)

    outlet_coolant = openmc.Material(name="outlet_coolant")
    outlet_coolant.set_density("g/cm3", coolant_density(outlet_temp))
    outlet_coolant.add_element("He", 1.0)

    # Fuel
    fuel = openmc.Material(name="Fuel")
    fuel.set_density("g/cm3", 10.744)
    fuel.add_nuclide("U235", 6.8794e-02)
    fuel.add_nuclide("U238", 2.7604e-01)
    fuel.add_element("C", 1.3793e-01)
    fuel.add_nuclide("O16", 5.1724e-01)

    # Buffer
    buff = openmc.Material(name="Buffer")
    buff.set_density("g/cm3", 1.04)
    buff.add_element("C", 1.0)
    buff.add_s_alpha_beta("c_Graphite")

    # Pyrolitic Carbon high dense
    PyC1 = openmc.Material(name="PyC1")
    PyC1.set_density("g/cm3", 1.882)
    PyC1.add_element("C", 1.0)
    PyC1.add_s_alpha_beta("c_Graphite")

    # Pyrolitic Carbon low dense
    PyC2 = openmc.Material(name="PyC2")
    PyC2.set_density("g/cm3", 1.882)
    PyC2.add_element("C", 1.0)
    PyC2.add_s_alpha_beta("c_Graphite")

    # Silicon Carbide
    SiC = openmc.Material(name="SiC")
    SiC.set_density("g/cm3", 3.171)
    SiC.add_element("C", 0.5)
    SiC.add_element("Si", 0.5)

    # Graphite in Compacts
    graphite = openmc.Material(name="Graphite")
    graphite.set_density("g/cm3", 1.1995)
    graphite.add_element("C", 1.0)
    graphite.add_s_alpha_beta("c_Graphite")

    # Moderator compact has YH2, Cr, FeCrAl concentric cylinders
    moderator = openmc.Material(name="moderator")
    moderator.set_density("g/cm3", 4.085)
    moderator.add_element("H", 2.0)
    moderator.add_element("Y", 1.0)
    moderator.add_s_alpha_beta("c_Y_in_YH2")
    moderator.add_s_alpha_beta("c_H_in_YH2")

    chromium = openmc.Material(name="chromium")
    chromium.add_element("Cr", 1.0)
    chromium.set_density("g/cm3", 7.19)

    # FeCrAl envelope - (properties at 900K)
    envelope = openmc.Material(name="envelope")
    envelope.set_density("g/cm3", 7.055)
    envelope.add_nuclide("Cr50", 8.6800e-03)
    envelope.add_nuclide("Cr52", 1.6762e-01)
    envelope.add_nuclide("Cr53", 1.8980e-02)
    envelope.add_nuclide("Cr54", 4.7200e-03)
    envelope.add_nuclide("Fe54", 4.3790e-02)
    envelope.add_nuclide("Fe56", 6.9249e-01)
    envelope.add_nuclide("Fe57", 1.6610e-02)
    envelope.add_nuclide("Fe58", 2.1140e-03)
    envelope.add_nuclide("Al27", 4.5000e-02)

    # B4C Poison - for control rod and burnable poison absorber particles
    poison = openmc.Material(name="poison_particle")
    poison.set_density("g/cm3", 2.47)
    poison.add_element("B", 4.0)
    poison.add_element("C", 1.0)
    poison.depletable = True  # set depletable so boron can burnup

    #### GEOMETRY ####
    # region boundaries: | lower reflector | core | upper reflector |
    z_bottom_refl_low = 0  # cm
    z_graphite_low = H_refl  # 20 cm
    z_graphite_high = H_refl + H_act  # 180 cm
    z_top_refl_high = z_graphite_high + H_refl  # 200 cm

    # heights
    z_lower_refl_heights = np.linspace(
        z_bottom_refl_low, z_graphite_low, n_refl_axial + 1
    )
    z_active_heights = np.linspace(z_graphite_low, z_graphite_high, n_act_axial + 1)
    z_upper_refl_heights = np.linspace(
        z_graphite_high, z_top_refl_high, n_refl_axial + 1
    )

    # system bounding planes (need to duplicate interface planes to prevent the same surface being assigned different IDS and create define valid geometry)
    zplane_min = openmc.ZPlane(z0=z_bottom_refl_low, boundary_type="vacuum")
    zplane_lower_refl_max = openmc.ZPlane(z0=z_graphite_low)
    zplane_core_min = openmc.ZPlane(z0=z_graphite_low)
    zplane_core_max = openmc.ZPlane(z0=z_graphite_high)
    zplane_upper_refl_min = openmc.ZPlane(z0=z_graphite_high)
    zplane_max = openmc.ZPlane(z0=z_top_refl_high, boundary_type="vacuum")

    # define cylinders for each compact
    fuel_cyl = openmc.ZCylinder(r=r_triso_compact)
    poison_cyl = openmc.ZCylinder(r=r_poison_compact)
    coolant_cyl = openmc.ZCylinder(r=r_coolant)
    moderator_cyl = openmc.ZCylinder(r=r_moderator)
    coating_boudnary = openmc.ZCylinder(r=r_moderator + d_coating)
    envelope_boundary = openmc.ZCylinder(r=r_moderator + d_coating + d_envelope)
    control_cyl = openmc.ZCylinder(r=r_control)

    # create components for 3D lattice element bounds
    dz_core = H_act / n_act_axial
    dz_refl = H_refl / n_refl_axial

    # the bounds of this region need to correpond to the lattice element
    # the center of triso_region maps to the center of the lattice element
    core_lattice_elem_lower_bound = openmc.ZPlane(z0=-dz_core / 2)
    core_lattice_elem_upper_bound = openmc.ZPlane(z0=dz_core / 2)

    # create poison particle universe
    poison_spheres = [openmc.Sphere(r=r) for r in poison_radii]
    poison_cells = [
        openmc.Cell(fill=poison, region=-poison_spheres[0]),
        openmc.Cell(fill=buff, region=+poison_spheres[0] & -poison_spheres[1]),
        openmc.Cell(fill=PyC1, region=+poison_spheres[1]),
    ]
    poison_univ = openmc.Universe(cells=poison_cells)

    # create TRISO particle universe
    triso_spheres = [openmc.Sphere(r=r) for r in triso_radii]
    triso_cells = [
        openmc.Cell(fill=fuel, region=-triso_spheres[0]),
        openmc.Cell(fill=buff, region=+triso_spheres[0] & -triso_spheres[1]),
        openmc.Cell(fill=PyC1, region=+triso_spheres[1] & -triso_spheres[2]),
        openmc.Cell(fill=SiC, region=+triso_spheres[2] & -triso_spheres[3]),
        openmc.Cell(fill=PyC2, region=+triso_spheres[3]),
    ]
    triso_univ = openmc.Universe(cells=triso_cells)

    # pack particles into the below regions
    triso_region = (
        +core_lattice_elem_lower_bound & -core_lattice_elem_upper_bound & -fuel_cyl
    )
    poison_region = (
        +core_lattice_elem_lower_bound & -core_lattice_elem_upper_bound & -poison_cyl
    )

    triso_centers = openmc.model.pack_spheres(
        radius=specs.PyC2_radius * cm_per_m,
        region=triso_region,
        pf=specs.triso_pf,
        seed=124848351,
    )
    trisos = [
        openmc.model.TRISO(specs.PyC2_radius * cm_per_m, triso_univ, center)
        for center in triso_centers
    ]

    # put TRISO in lattice to accelerate transport
    LL_triso, UR_triso = triso_region.bounding_box  # LL = lower left, UR = upper right
    shape = (3, 3, 3)  # 3 in each dimension for simplistic way
    triso_pitch = (UR_triso - LL_triso) / shape
    triso_lattice = openmc.model.create_triso_lattice(
        trisos, LL_triso, triso_pitch, shape, graphite
    )
    poison_centers = openmc.model.pack_spheres(
        radius=specs.PyC_poison_radius * cm_per_m,
        region=poison_region,
        pf=specs.poison_pf,
        seed=124848351,
    )
    poisons = [
        openmc.model.TRISO(specs.PyC_poison_radius * cm_per_m, poison_univ, center)
        for center in poison_centers
    ]

    # put TRISO in lattice to accelerate transport
    LL_poison, UR_poison = (
        poison_region.bounding_box
    )  # LL = lower left, UR = upper right
    shape = (3, 3, 3)  # 3 in each dimension for simplistic way
    poison_pitch = (UR_poison - LL_poison) / shape
    poison_lattice = openmc.model.create_triso_lattice(
        poisons, LL_poison, poison_pitch, shape, graphite
    )

    # create the hexagonal prismatic region to bound each lattice
    lr_hex_boundary_region = openmc.model.HexagonalPrism(
        edge_length=5 * pin_lattice_pitch, orientation="y", boundary_type="periodic"
    )
    core_hex_boundary_region = openmc.model.HexagonalPrism(
        edge_length=5 * pin_lattice_pitch, orientation="y", boundary_type="periodic"
    )
    ur_hex_boundary_region = openmc.model.HexagonalPrism(
        edge_length=5 * pin_lattice_pitch, orientation="y", boundary_type="periodic"
    )

    # universe lists to append for each lattice layer
    lower_refl_universes = []
    core_universes = []
    upper_refl_universes = []

    # make outer BeO universe to give to lattice
    lower_all_BeO_cell = openmc.Cell(fill=reflector)
    lower_all_BeO_cell.temperature = inlet_temp
    lower_outer_BeO_universe = openmc.Universe(cells=(lower_all_BeO_cell,))
    upper_all_BeO_cell = openmc.Cell(fill=reflector)
    upper_all_BeO_cell.temperature = outlet_temp
    upper_outer_BeO_universe = openmc.Universe(cells=(upper_all_BeO_cell,))

    # lower reflector hexagonal lattice
    lower_reflector_lattice = openmc.HexLattice()
    lower_reflector_lattice.pitch = (
        pin_lattice_pitch,
        dz_refl,
    )  # pin pitch within the lattice, dz_refl pitch between layers
    lower_reflector_lattice.center = (0.0, 0.0, z_graphite_low / 2)
    lower_reflector_lattice.outer = lower_outer_BeO_universe

    # build lower reflector
    for ref_layer in range(n_refl_axial):
        reflector_compact = openmc.Cell(region=-coolant_cyl, fill=reflector)
        reflector_compact.temperature = inlet_temp
        outside_reflector_compact = openmc.Cell(region=+coolant_cyl, fill=reflector)
        outside_reflector_compact.temperature = inlet_temp
        reflector_universe = openmc.Universe(
            cells=[reflector_compact, outside_reflector_compact]
        )

        coolant_cell = openmc.Cell(region=-coolant_cyl, fill=inlet_coolant)
        coolant_cell.temperature = inlet_temp
        outside_coolant_reflector = openmc.Cell(region=+coolant_cyl, fill=reflector)
        outside_coolant_reflector.temperature = inlet_temp
        coolant_universe = openmc.Universe(
            cells=[coolant_cell, outside_coolant_reflector]
        )
        # fmt: off
        central_ring = [ reflector_universe ]
        ring_1 = [ reflector_universe ] * 6
        ring_2 = [ reflector_universe, coolant_universe ] * 6
        ring_3 = [ coolant_universe, reflector_universe, reflector_universe ] * 6
        ring_4 = [ reflector_universe,    reflector_universe, coolant_universe, reflector_universe ] * 6
        ring_5 = [ reflector_universe, coolant_universe, reflector_universe, reflector_universe, coolant_universe ] * 6
        # fmt: on

        # append the list of universes for each layer so the final lattice unvierse list of lists is properly populated
        lower_refl_universes.append(
            [
                ring_5,
                ring_4,
                ring_3,
                ring_2,
                ring_1,
                central_ring,
            ]
        )

    lower_reflector_lattice.universes = lower_refl_universes
    lower_refl_cell = openmc.Cell(
        region=-lr_hex_boundary_region & +zplane_min & -zplane_lower_refl_max,
        fill=lower_reflector_lattice,
    )
    # lists to store material IDs from compacts
    whole_fuel_cells = []
    half_fuel_cells = []
    third_fuel_cells = []
    burnable_abs_cells = []

    # make outer graphite universe to give to lattice
    all_graphite_cell = openmc.Cell(fill=graphite)
    all_graphite_cell.temperature = (
        inlet_temp + outlet_temp
    ) / 2  # TODO what temperature to put here?
    outer_graphite_universe = openmc.Universe(cells=(all_graphite_cell,))

    core_lattice = openmc.HexLattice()
    core_lattice.pitch = (
        pin_lattice_pitch,
        dz_core,
    )  # pin pitch within the lattice, dz_core pitch between layers
    core_lattice.center = (0.0, 0.0, z_top_refl_high / 2)
    core_lattice.outer = outer_graphite_universe

    # build active core
    for core_layer in range(n_act_axial):
        # grab Z midpoint and bounding planes for this axial section
        z_mid = 0.5 * (z_active_heights[core_layer] + z_active_heights[core_layer + 1])

        # coolant at thsi layer
        coolant = openmc.Material(name=f"coolant_{z_mid}")
        T_coolant_mid = coolant_temp(
            inlet_temp, outlet_temp, H_act, z_mid - z_graphite_low
        )
        coolant.set_density("g/cm3", coolant_density(T_coolant_mid))
        coolant.add_element("He", 1.0)

        # fill control rod chamber with helium at average of inlet and outlet temp
        control_rod_He = openmc.Material(name="control_rod_He")
        T_control = 0.5 * (inlet_temp + outlet_temp)  # TODO revisit this choice
        control_rod_He.set_density("g/cm3", coolant_density(T_control))
        control_rod_He.add_element("He", 1.0)

        # create fuel universe with randomly generated TRISO in graphite
        fuel_compact = openmc.Cell(region=-fuel_cyl, fill=triso_lattice)
        fuel_compact.temperature = T_coolant_mid
        outside_fuel_graphite = openmc.Cell(region=+fuel_cyl, fill=graphite)
        outside_fuel_graphite.temperature = T_coolant_mid
        fuel_universe = openmc.Universe(cells=[fuel_compact, outside_fuel_graphite])

        # create poison universe with randomly generated poison particles in graphite
        poison_compact = openmc.Cell(region=poison_region, fill=poison_lattice)
        poison_compact.temperature = T_coolant_mid
        outside_poison_graphite = openmc.Cell(region=+poison_cyl, fill=graphite)
        outside_poison_graphite.temperature = T_coolant_mid
        poison_universe = openmc.Universe(
            cells=[poison_compact, outside_poison_graphite]
        )

        moderator_compact = openmc.Cell(region=-moderator_cyl, fill=moderator)
        moderator_compact.temperature = T_coolant_mid
        coating_compact = openmc.Cell(
            region=+moderator_cyl & -coating_boudnary, fill=chromium
        )
        coating_compact.temperature = T_coolant_mid
        envelope_compact = openmc.Cell(
            region=+coating_boudnary & -envelope_boundary, fill=envelope
        )
        envelope_compact.temperature = T_coolant_mid
        outside_envelope_graphite = openmc.Cell(
            region=+envelope_boundary, fill=graphite
        )
        outside_envelope_graphite.temperature = T_coolant_mid
        moderator_universe = openmc.Universe(
            cells=[
                moderator_compact,
                envelope_compact,
                coating_compact,
                outside_envelope_graphite,
            ]
        )

        # define coolant universe
        coolant_cell = openmc.Cell(region=-coolant_cyl, fill=coolant)
        coolant_cell.temperature = T_coolant_mid
        outside_coolant_graphite = openmc.Cell(region=+coolant_cyl, fill=graphite)
        outside_coolant_graphite.temperature = T_coolant_mid
        coolant_universe = openmc.Universe(
            cells=[coolant_cell, outside_coolant_graphite]
        )

        # define control rod universe
        control_rod_cell = openmc.Cell(region=-control_cyl, fill=control_rod_He)
        control_rod_cell.temperature = T_control
        outside_control_graphite = openmc.Cell(region=+control_cyl, fill=graphite)
        outside_control_graphite.temperature = T_coolant_mid
        control_rod_universe = openmc.Universe(
            cells=[control_rod_cell, outside_control_graphite]
        )

        # below is the set of lists composing the rings of the hexagonal lattice
        # exploit three-way symmetry with the .clone() to make a clone for each unique position in the rings
        # divide the number of fuel compacts per ring by 3 to get the unique number of fuel compacts
        # e.g. ring 1 has 6 compacts, so 2 unique compacts. ring 4 has 18 compacts, so 6 unique compacts
        # fmt: off
        central_ring  = [ control_rod_universe ]
        f_1  = fuel_universe
        f_2  = fuel_universe.clone(clone_materials=True, clone_regions=False)
        whole_fuel_cells.append(f_1.get_all_materials().keys())
        whole_fuel_cells.append(f_2.get_all_materials().keys())
        active_ring_1 = [ f_1, f_2,
                          f_1, f_2,
                          f_1, f_2]
        f_3  = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_4  = fuel_universe.clone(clone_materials=True, clone_regions=False)
        # assign volume to fuel comapcts
        whole_fuel_cells.append(f_3.get_all_materials().keys())
        whole_fuel_cells.append(f_4.get_all_materials().keys())
        active_ring_2 = [ f_3, coolant_universe, f_4, coolant_universe,
                          f_3, coolant_universe, f_4, coolant_universe,
                          f_3, coolant_universe, f_4, coolant_universe
                        ]
        f_5  = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_6  = fuel_universe.clone(clone_materials=True, clone_regions=False)
        # assign volume to fuel comapcts
        whole_fuel_cells.append(f_5.get_all_materials().keys())
        whole_fuel_cells.append(f_6.get_all_materials().keys())
        burnable_abs_cells.append(poison_universe.get_all_materials().keys())
        active_ring_3 = [ coolant_universe, f_5, poison_universe, coolant_universe, f_6, moderator_universe,
                          coolant_universe, f_5, poison_universe, coolant_universe, f_6, moderator_universe,
                          coolant_universe, f_5, poison_universe, coolant_universe, f_6, moderator_universe
                        ]
        f_7  = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_8  = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_9  = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_10 = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_11 = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_12 = fuel_universe.clone(clone_materials=True, clone_regions=False)
        # assign volume to fuel comapcts
        whole_fuel_cells.append(f_7.get_all_materials().keys())
        whole_fuel_cells.append(f_8.get_all_materials().keys())
        whole_fuel_cells.append(f_9.get_all_materials().keys())
        whole_fuel_cells.append(f_10.get_all_materials().keys())
        whole_fuel_cells.append(f_11.get_all_materials().keys())
        whole_fuel_cells.append(f_12.get_all_materials().keys())
        active_ring_4 = [ f_7, f_8, coolant_universe, f_9, f_10, f_11, coolant_universe, f_12,
                          f_7, f_8, coolant_universe, f_9, f_10, f_11, coolant_universe, f_12,
                          f_7, f_8, coolant_universe, f_9, f_10, f_11, coolant_universe, f_12
                        ]
        f_13 = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_14 = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_15 = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_16 = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_17 = fuel_universe.clone(clone_materials=True, clone_regions=False)
        f_18 = fuel_universe.clone(clone_materials=True, clone_regions=False)
        # assign volume to fuel comapcts
        third_fuel_cells.append(f_13.get_all_materials().keys())  # f_13 is on the points of the outer rim, so 1/3
        half_fuel_cells.append(f_14.get_all_materials().keys()) # f_14 is on the edge of the outer rim, so 1/2
        half_fuel_cells.append(f_15.get_all_materials().keys()) # f_15 is on the edge of the outer rim, so 1/2
        third_fuel_cells.append(f_16.get_all_materials().keys())  # f_16 is on the points of the outer rim, so 1/3
        half_fuel_cells.append(f_17.get_all_materials().keys()) # f_17 is on the edge of the outer rim, so 1/2
        half_fuel_cells.append(f_18.get_all_materials().keys()) # f_18 is on the edge of the outer rim, so 1/2
        active_ring_5 = [ f_13, coolant_universe, f_14, f_15, coolant_universe, f_16, coolant_universe, f_17, f_18, coolant_universe,
                          f_13, coolant_universe, f_14, f_15, coolant_universe, f_16, coolant_universe, f_17, f_18, coolant_universe,
                          f_13, coolant_universe, f_14, f_15, coolant_universe, f_16, coolant_universe, f_17, f_18, coolant_universe
                        ]
        # fmt: on
        core_universes.append(
            [
                active_ring_5,
                active_ring_4,
                active_ring_3,
                active_ring_2,
                active_ring_1,
                central_ring,
            ]
        )

    core_lattice.universes = core_universes

    core_cell = openmc.Cell(
        region=-core_hex_boundary_region & +zplane_core_min & -zplane_core_max,
        fill=core_lattice,
    )
    # upper reflector lattice
    upper_reflector_lattice = openmc.HexLattice()
    upper_reflector_lattice.pitch = (
        pin_lattice_pitch,
        dz_refl,
    )  # pin pitch within the lattice, dz_refl pitch between layers
    upper_reflector_lattice.center = (0.0, 0.0, (z_graphite_high + z_top_refl_high) / 2)
    upper_reflector_lattice.outer = upper_outer_BeO_universe

    # build upper reflector
    for refl_layer in range(n_refl_axial):
        reflector_compact = openmc.Cell(
            region=-coolant_cyl,
            fill=reflector,
        )
        reflector_compact.temperature = outlet_temp
        outside_reflector_compact = openmc.Cell(
            region=+coolant_cyl,
            fill=reflector,
        )
        outside_reflector_compact.temperature = outlet_temp
        reflector_universe = openmc.Universe(
            cells=[reflector_compact, outside_reflector_compact]
        )

        # define coolant universe
        coolant_cell = openmc.Cell(
            region=-coolant_cyl,
            fill=outlet_coolant,
        )
        coolant_cell.temperature = outlet_temp
        outside_upper_coolant_reflector = openmc.Cell(
            region=+coolant_cyl,
            fill=reflector,
        )
        outside_upper_coolant_reflector.temperature = outlet_temp
        upper_coolant_universe = openmc.Universe(
            cells=[coolant_cell, outside_upper_coolant_reflector]
        )

        # define control rod universe for the part that comes through the upper reflector
        control_rod_cell = openmc.Cell(region=-control_cyl, fill=poison)
        control_rod_cell.temperature = outlet_temp
        outside_control_beo = openmc.Cell(region=+control_cyl, fill=reflector)
        outside_control_beo.temperature = outlet_temp
        upper_control_rod_universe = openmc.Universe(
            cells=[control_rod_cell, outside_control_beo]
        )
        # fmt: off
        ring_5 = [ reflector_universe, upper_coolant_universe, reflector_universe, reflector_universe, upper_coolant_universe] * 6
        ring_4 = [ reflector_universe, reflector_universe, upper_coolant_universe,reflector_universe ] * 6
        ring_3 = [ upper_coolant_universe, reflector_universe, reflector_universe] * 6
        ring_2 = [reflector_universe, upper_coolant_universe] * 6
        ring_1 = [reflector_universe] * 6
        central_ring = [upper_control_rod_universe]
        # fmt: on

        upper_refl_universes.append(
            [
                ring_5,
                ring_4,
                ring_3,
                ring_2,
                ring_1,
                central_ring,
            ]
        )

    upper_reflector_lattice.universes = upper_refl_universes
    upper_refl_cell = openmc.Cell(
        region=-ur_hex_boundary_region & +zplane_upper_refl_min & -zplane_max,
        fill=upper_reflector_lattice,
    )

    geometry = openmc.Geometry([lower_refl_cell, core_cell, upper_refl_cell])
    model.geometry = geometry
    # export materials from geometry
    mats_from_geom = list(geometry.get_all_materials().values())
    mats_to_export = []

    # compute the volume of delpetable materials in a compact per layer
    N_TRISOs = len(trisos)  # number of TRISOs in a fuel compact per layer
    N_poisons = len(poisons)  # number of poison particles in a fuel compact per layer
    print(f"There are {N_TRISOs} TRISO particles per compact per axial layer")
    print(f"There are {N_poisons} poison particles per compact per axial layer")
    v_fuel_in_full_compact = (
        4 / 3 * math.pi * math.pow(specs.kernel_radius * cm_per_m, 3) * N_TRISOs * 3
    )  # exploiting 3-way symmetry means each clone needs 3x volume
    v_poison_in_compact = (
        4 / 3 * math.pi * math.pow(specs.poison_kernel_radius * cm_per_m, 3) * N_poisons * 3
    )  # There are three poison compacts per layer

    geom_IDs = list(geometry.get_all_materials().keys())
    poison_IDs = sum([list(mat_dict) for mat_dict in burnable_abs_cells], [])
    whole_mat_IDs = sum([list(mat_dict) for mat_dict in whole_fuel_cells], [])
    half_mat_IDs = sum([list(mat_dict) for mat_dict in half_fuel_cells], [])
    third_mat_IDs = sum([list(mat_dict) for mat_dict in third_fuel_cells], [])

    # iterate through all materials
    # if depletable, look in each of the lists and assign 1, 1/2, or 1/3 volume depending on which list
    for mat in mats_from_geom:
        if mat.depletable:
            if mat.id in whole_mat_IDs:
                mat.volume = v_fuel_in_full_compact
                mats_to_export.append(mat)
            elif mat.id in half_mat_IDs:
                mat.volume = v_fuel_in_full_compact / 2
                mats_to_export.append(mat)
            elif mat.id in third_mat_IDs:
                mat.volume = v_fuel_in_full_compact / 3
                mats_to_export.append(mat)
            elif mat.id in poison_IDs:
                mat.volume = v_poison_in_compact
                mats_to_export.append(mat)
            else:
                mat.volume = math.pi * math.pow(r_control, 2) * dz_refl
                mats_to_export.append(mat)
        else:
            mats_to_export.append(mat)

    # create materials object with correct volume information
    materials = openmc.Materials(mats_to_export)
    model.materials = materials
    # set simulation settings
    settings = openmc.Settings()
    # source definition. fission source given bounding box of graphite active region
    system_LL = (
        -5 * pin_lattice_pitch * np.sqrt(3) / 2,
        -5 * pin_lattice_pitch,
        z_graphite_low,
    )
    system_UR = (
        5 * pin_lattice_pitch * np.sqrt(3) / 2,
        5 * pin_lattice_pitch,
        z_graphite_high,
    )
    source_dist = openmc.stats.Box(system_LL, system_UR)
    source = openmc.IndependentSource(space=source_dist)
    settings.output = {"summary": False}
    settings.source = source
    # k-eigenvalue settings
    settings.particles = n_particles
    settings.inactive = inactive_batches
    settings.batches = active_batches
    settings.temperature = {
        "default": 0.5 * (inlet_temp + outlet_temp),
        "method": "interpolation",
        "range": (290.0, 2501.0),
    }  # h5 library contains 293 - 2500 K
    model.settings = settings

    return model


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


def main():

    ap = ArgumentParser()
    ap.add_argument(
        "-n_refl",
        dest="n_refl_axial",
        type=int,
        default=2,
        help="Number of axial cell divisions for each reflector: default 2 per reflector",
    )
    ap.add_argument(
        "-n_act",
        dest="n_act_axial",
        type=int,
        default=8,
        help="Number of axial cell divisions for fuel containing region: default 8",
    )
    ap.add_argument(
        "-p",
        dest="n_particles",
        type=int,
        default=5000,
        help="Number of active cycles: default 100",
    )
    ap.add_argument(
        "-i",
        dest="n_inactive",
        type=int,
        default=50,
        help="Number of inactive batches: default 50",
    )
    ap.add_argument(
        "-a",
        dest="n_active",
        type=int,
        default=100,
        help="Number of active batches: default 100",
    )

    args = ap.parse_args()

    # create model object
    model = infinite_asembly(
        args.n_refl_axial,
        args.n_act_axial,
        args.n_particles,
        args.n_inactive,
        args.n_active,
    )
    model.export_to_xml()


if __name__ == "__main__":
    main()
