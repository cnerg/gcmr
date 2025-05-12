import argparse
from collections import defaultdict


def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", action="store_true")  # write main-app version
    parser.add_argument("-s", action="store_true")  # write sub-app version
    parser.add_argument("-a", dest="assembly", choices=["inner", "middle", "outer"])
    return parser.parse_args()


def build_mesh_file(
    n_fuel_compacts, control_lines, multiapp_lines, transfer_lines, ss_detect
):
    solid_template_filename = "solid_template.i"

    with open(solid_template_filename) as solid_template:
        solid_template_lines = "".join(solid_template.readlines())

    solid_lines = solid_template_lines.replace("%%N_FUEL_COMPACTS%%", n_fuel_compacts)
    solid_lines = solid_lines.replace("%%CONTROL%%", control_lines)
    solid_lines = solid_lines.replace("%%MULTIAPP%%", multiapp_lines)
    solid_lines = solid_lines.replace("%%TRANSFERS%%", transfer_lines)
    solid_lines = solid_lines.replace("%%SS_DETECT%%", ss_detect)
    return solid_lines


def main(assembly, main_app, sub_app):

    n_fuel_compacts = {"inner": "42", "middle": "48", "outer": "48"}
    control_lines = {
        "inner": "",
        "outer": "",
        "middle": """[control_hole_He]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_He_stagnant}'
    block = 'rod_He'
  []
  [control_hole_He_dens]
    type = Density
    block = 'rod_He'
    density = '${control_He_density}'
  []
  [control_rod]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_B4C}'
    block = 'B4C'
  []
  [control_rod_dens]
    type = Density
    block = 'B4C'
    density = '${B4C_density}'
  []""",
    }

    multiapp = {
        "sub": "",
        "main": """[MultiApps]
  [thm]
    type = TransientMultiApp
    app_type = CardinalApp
    input_files = 'thm.i'
    execute_on = 'timestep_begin' 
    max_procs_per_app = 1
    bounding_box_padding = '0.01 0.0 0.01'
    positions_file = coolant_channel_positions.txt
    output_in_position = true
  []
[]
""",
    }

    transfers = {
        "sub": "",
        "main": """[Transfers]
  [T_wall_avg_to_THM]
    type = MultiAppGeneralFieldUserObjectTransfer
    to_multi_app = thm
    source_user_object = T_wall_avg
    variable = T_wall
    error_on_miss = true
    search_value_conflicts = false
  []

  [T_inf_from_THM]
    type = MultiAppGeneralFieldNearestLocationTransfer
    source_variable = T
    variable = T_inf
    from_multi_app = thm
    to_boundaries = 'fluid_solid_interface'
    error_on_miss = true
    search_value_conflicts = false
  []
  [HTC_from_THM]
    type = MultiAppGeneralFieldNearestLocationTransfer
    source_variable = Hw
    variable = HTC
    from_multi_app = thm
    to_boundaries = 'fluid_solid_interface'
    error_on_miss = true
    search_value_conflicts = false
  []
[]""",
    }

    ss_detect = {
        "main": "  steady_state_detection = true\n  steady_state_tolerance = 5e-5",
        "sub": "",
    }

    if main_app:
        solid_main_lines = build_mesh_file(
            n_fuel_compacts[assembly],
            control_lines[assembly],
            multiapp["main"],
            transfers["main"],
            ss_detect["main"],
        )
        with open("MOOSE_THM/solid_main.i", "w") as solid_main_file:
            solid_main_file.write(solid_main_lines)

    if sub_app:
        solid_sub_lines = build_mesh_file(
            n_fuel_compacts[assembly],
            control_lines[assembly],
            multiapp["sub"],
            transfers["sub"],
            ss_detect["sub"],
        )
        with open("solid.i", "w") as solid_file:
            solid_file.write(solid_sub_lines)


if __name__ == "__main__":
    args = build_parser()

    main(args.assembly, args.m, args.s)
