import argparse
from collections import defaultdict
from string import Template

class MooseTemplate(Template):
    delimiter = '@'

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

    with open(solid_template_filename) as solid_template_file:
        solid_template = MooseTemplate(solid_template_file.read())

    return solid_template.substitute(
        N_FUEL_COMPACTS = n_fuel_compacts,
        CONTROL = control_lines,
        MULTIAPP = multiapp_lines,
        TRANSFERS = transfer_lines,
        SS_DETECT = ss_detect
      )

def main(assembly, main_app, sub_app):

    n_fuel_compacts = {"inner": "42", "middle": "48", "outer": "48"}
    control_lines = {
        "inner": "",
        "outer": "",
        "middle": """[solid_He]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_He_stagnant}'
    block = 'rod_He'
  []
  [solid_He_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${control_He_density}'
    block = 'rod_He'
  []
  [control_rod]
    type = HeatConductionMaterial
    temp = T
    thermal_conductivity = '${k_B4C}'
    block = 'B4C'
  []
  [control_rod_dens]
    type = ParsedMaterial
    property_name = 'density'
    expression = '${B4C_density}'
    block = 'B4C'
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
    bbox_factor = 1.2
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
