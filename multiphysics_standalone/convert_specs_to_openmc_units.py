import common_input as specs

def convert_specs_to_openmc_units():
    """convert variables from SI MOOSE world to g and cm for OpenMC"""
    cm_per_m = 100
    g_per_kg = 1000

    # the final units are commented after each line
    specs.kernel_radius *= cm_per_m  # cm
    specs.buffer_radius *= cm_per_m  # cm
    specs.PyC1_radius *= cm_per_m  # cm
    specs.SiC_radius *= cm_per_m  # cm
    specs.PyC2_radius *= cm_per_m  # cm
    specs.Gd2O3_poison_radius *= cm_per_m  # cm
    specs.buffer_poison_radius *= cm_per_m  # cm
    specs.PyC_poison_radius *= cm_per_m  # cm
    specs.fuel_compact_radius *= cm_per_m  # cm
    specs.moderator_compact_radius *= cm_per_m  # cm
    specs.Cr_thickness *= cm_per_m  # cm
    specs.FeCrAl_thickness *= cm_per_m  # cm
    specs.poison_compact_radius *= cm_per_m  # cm
    specs.coolant_compact_radius *= cm_per_m  # cm
    specs.control_compact_radius *= cm_per_m  # cm
    specs.pin_lattice_pitch *= cm_per_m  # cm
    specs.lattice_flat_to_flat *= cm_per_m
    specs.active_height *= cm_per_m  # cm
    specs.refl_height *= cm_per_m  # cm
    specs.control_drum_radius *= cm_per_m # cm
    specs.absorber_thickness *= cm_per_m # cm
    specs.outer_reflector_radius *= cm_per_m # cm
    specs.BeO_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.kernel_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.buffer_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.PyC_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.SiC_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.graphite_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.YH2_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.Cr_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.FeCrAl_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.Gd2O3_density *= g_per_kg / cm_per_m**3  # g/cm^3
    specs.B4C_density *= g_per_kg / cm_per_m**3  # g/cm^3
