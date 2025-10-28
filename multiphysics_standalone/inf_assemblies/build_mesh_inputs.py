import argparse
from collections import defaultdict
from string import Template

class MooseTemplate(Template):
    delimiter = '@'

def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("-f", action="store_true")
    parser.add_argument("-s", action="store_true")
    parser.add_argument("-a", dest="assembly", choices=["inner", "middle", "outer"])
    return parser.parse_args()


def build_mesh_files(
    assembly,
    solid_or_fluid,
    coolant_compact_defs,
    pattern,
    lr_subdomain_swaps,
    ur_subdomain_swaps,
    rename,
    block_deletions,
    mesh_finalization,
    post_processor,
):
    main_template_filename = "mesh_template.i"
    pattern_template_filename = "pattern_template.i"

    with open(pattern_template_filename) as pattern_template_file:
        pattern_template_file.readline()
        pattern_template = MooseTemplate(pattern_template_file.read())

    pattern_def = pattern_template.substitute(
        COOLANT_COMPACT_DEFS = coolant_compact_defs,
        ASSEMBLY_NAME = assembly,
        PATTERN = pattern
    )

    with open(main_template_filename) as main_template_file:
        main_template_file.readline()
        main_template = MooseTemplate(main_template_file.read())

    main_mesh = main_template.substitute(
        SOLID_OR_FLUID = solid_or_fluid,
        ASSEMBLY_NAME = assembly,
        LR_SUBDOMAIN_SWAPS = lr_subdomain_swaps,
        UR_SUBDOMAIN_SWAPS = ur_subdomain_swaps,
        RENAME = rename,
        DELETE_BLOCKS = block_deletions,
        MESH_FINALIZATION = mesh_finalization,
        POSTPROCESSOR = post_processor
        )
    return pattern_def, main_mesh


def main(assembly, build_fluid, build_solid):

    # nested dictionary to define the solid and fluid blocks in each mesh
    # the first key represents which assembly model is being built (inner, middle or outer)
    block_deletions = {
        "inner": {"solid": "101", "fluid": "1 2 3 4 5 6 8"},
        "middle": {"solid": "101", "fluid": "1 2 3 4 5 6 7 8 9"},
        "outer": {"solid": "101", "fluid": "1 2 3 4 5 6 8"},
    }

    coolant_compact_defs = {
        "fluid": """
    ring_radii = '${coolant_compact_radius}'
    ring_intervals = '1'
    ring_block_ids = '101'
    ring_block_names = 'coolant' """,
        "solid": """
    ring_radii = '${coolant_compact_radius} ${fparse 1.25*coolant_compact_radius}'
    ring_intervals = '1 4'
    ring_block_ids = '101 1'
    ring_block_names = 'coolant graphite'
    interface_boundary_id_shift = 100
    create_inward_interface_boundaries = true""",
    }

    patterns = {
        "inner": """pattern =   '2 1 0 0 1 2;
                1 3 0 1 0 3 1;
               0 0 1 0 0 1 0 0;
              0 1 0 2 1 2 0 1 0;
             1 0 0 1 0 0 1 0 0 1;
            2 3 1 2 0 1 0 2 1 3 2;
             1 0 0 1 0 0 1 0 0 1;
              0 1 0 2 1 2 0 1 0;
               0 0 1 0 0 1 0 0;
                1 3 0 1 0 3 1;
                 2 1 0 0 1 2'""",
        "middle": """pattern =   '0 1 0 0 1 0;
                1 3 0 1 0 3 1;
               0 0 1 0 0 1 0 0;
              0 1 0 2 1 2 0 1 0;
             1 0 0 1 0 0 1 0 0 1;
            0 3 1 2 0 4 0 2 1 3 0;
             1 0 0 1 0 0 1 0 0 1;
              0 1 0 2 1 2 0 1 0;
               0 0 1 0 0 1 0 0;
                1 3 0 1 0 3 1;
                 0 1 0 0 1 0'""",
        "outer": """pattern =   '0 1 0 0 1 0;
                1 3 0 1 0 3 1;
               0 0 1 0 0 1 0 0;
              0 1 0 2 1 2 0 1 0;
             1 0 0 1 0 0 1 0 0 1;
            0 3 1 2 0 1 0 2 1 3 0;
             1 0 0 1 0 0 1 0 0 1;
              0 1 0 2 1 2 0 1 0;
               0 0 1 0 0 1 0 0;
                1 3 0 1 0 3 1;
                 0 1 0 0 1 0'""",
    }

    lr_subdomain_swaps = {
        "inner": "1 8 2 8 3 8 4 8 5 8 6 8",
        "middle": "1 8 2 8 3 8 4 8 5 8 6 8 7 8",
        "outer": "1 8 2 8 3 8 4 8 5 8 6 8",
    }

    ur_subdomain_swaps = {
        "inner": "1 8 2 8 3 8 4 8 5 8 6 8",
        "middle": "1 8 2 8 3 8 4 8 5 8 6 8 7 9",
        "outer": "1 8 2 8 3 8 4 8 5 8 6 8",
    }

    rename_blocks = {
        "inner": "old_block = '8'\n    new_block = 'BeO'",
        "middle": "old_block = '8 9'\n    new_block = 'BeO B4C'",
        "outer": "old_block = '8'\n    new_block = 'BeO'",
    }
    mesh_finalization = {
        "fluid": """
    show_info = true # useful for printing mesh / subdomain ID information 
  []
""",
        "solid": """
  []
  [rename_coolant_sideset]
    type = RenameBoundaryGenerator
    input = 'delete'
    old_boundary = 102 # 102 is what's left after deleting block 101
    new_boundary = 'fluid_solid_interface'
    show_info = true # useful for printing mesh / subdomain ID information 
  []""",
    }

    post_processor_lines = {
        "fluid": "",
        "solid": """
[Postprocessors]
  [area_walls]
    type = AreaPostprocessor
    boundary = 'fluid_solid_interface'
  []
[]
""",
    }

    build_list = []
    if build_fluid:
        build_list.append("fluid")
    if build_solid:
        build_list.append("solid")

    for build in build_list:
        pattern, mesh_lines = build_mesh_files(
            assembly,
            build,
            coolant_compact_defs[build],
            patterns[assembly],
            lr_subdomain_swaps[assembly],
            ur_subdomain_swaps[assembly],
            rename_blocks[assembly],
            block_deletions[assembly][build],
            mesh_finalization[build],
            post_processor_lines[build],
        )
        with open(f"{assembly}/{assembly}_{build}_pattern.i", "w") as pattern_file:
            pattern_file.write("### THIS FILE WAS AUTOMATICALLY GENERATED BY setup_simulation.py ###\n")
            pattern_file.write(pattern)
        with open(f"{assembly}/{build}_mesh.i", "w") as mesh_file:
            mesh_file.write("### THIS FILE WAS AUTOMATICALLY GENERATED BY setup_simulation.py ###\n")
            mesh_file.write(mesh_lines)


if __name__ == "__main__":
    args = build_parser()
    main(args.assembly, args.f, args.s)
