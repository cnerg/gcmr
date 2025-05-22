import argparse
from collections import defaultdict


def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("-f", action="store_true")
    parser.add_argument("-s", action="store_true")
    parser.add_argument("-a", dest="assembly", choices=["inner", "middle", "outer"])
    return parser.parse_args()


def build_mesh_files(
    assembly,
    SOLID_OR_FLUID,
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

    with open(pattern_template_filename) as pattern_template:
        pattern_template_lines = "".join(pattern_template.readlines())

    pattern_def = pattern_template_lines.replace(
        "%%COOLANT_COMPACT_DEFS%%", coolant_compact_defs
    )
    pattern_def = pattern_def.replace("%%ASSEMBLY_NAME%%", assembly)
    pattern_def = pattern_def.replace("%%PATTERN%%", pattern)
    print

    with open(main_template_filename) as main_template:
        main_template_lines = "".join(main_template.readlines())

    main_mesh = main_template_lines.replace("%%SOLID_OR_FLUID%%", SOLID_OR_FLUID)
    main_mesh = main_mesh.replace("%%ASSEMBLY_NAME%%", assembly)
    main_mesh = main_mesh.replace("%%LR_SUBDOMAIN_SWAPS%%", lr_subdomain_swaps)
    main_mesh = main_mesh.replace("%%UR_SUBDOMAIN_SWAPS%%", ur_subdomain_swaps)
    main_mesh = main_mesh.replace("%%RENAME%%", rename)
    main_mesh = main_mesh.replace("%%DELETE_BLOCKS%%", block_deletions)
    main_mesh = main_mesh.replace("%%MESH_FINALIZATION%%", mesh_finalization)
    main_mesh = main_mesh.replace("%%POSTPROCESSOR%%", post_processor)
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

    if build_fluid:
        pattern, mesh_lines = build_mesh_files(
            assembly,
            "fluid",
            coolant_compact_defs["fluid"],
            patterns[assembly],
            lr_subdomain_swaps[assembly],
            ur_subdomain_swaps[assembly],
            rename_blocks[assembly],
            block_deletions[assembly]["fluid"],
            mesh_finalization["fluid"],
            post_processor_lines["fluid"],
        )
        with open(f"{assembly}_fluid_pattern.i", "w") as pattern_file:
            pattern_file.write(pattern)
        with open("fluid_mesh.i", "w") as mesh_file:
            mesh_file.write(mesh_lines)

    if build_solid:
        # the solid mesh has one extra mesh generator block
        pattern, mesh_lines = build_mesh_files(
            assembly,
            "solid",
            coolant_compact_defs["solid"],
            patterns[assembly],
            lr_subdomain_swaps[assembly],
            ur_subdomain_swaps[assembly],
            rename_blocks[assembly],
            block_deletions[assembly]["solid"],
            mesh_finalization["solid"],
            post_processor_lines["solid"],
        )
        with open(f"{assembly}_solid_pattern.i", "w") as pattern_file:
            pattern_file.write(pattern)
        with open("solid_mesh.i", "w") as mesh_file:
            mesh_file.write(mesh_lines)


if __name__ == "__main__":
    args = build_parser()

    main(args.assembly, args.f, args.s)
