import argparse
from collections import defaultdict


def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("-f", action="store_true")
    parser.add_argument("-s", action="store_true")
    parser.add_argument("-a", dest="assembly", choices=["inner", "middle", "outer"])
    return parser.parse_args()


def build_mesh_file(
    remove_blocks,
    coolant_compact,
    pattern,
    lr_subdomain_swaps,
    ur_subdomain_swaps,
    rename,
    final_MG_lines,
    post_processor,
):
    """ """
    main_template_filename = "mesh_template.i"

    with open(main_template_filename) as main_template:
        main_template_lines = "".join(main_template.readlines())

    main_mesh = main_template_lines.replace("%%REMOVE_BLOCKS%%", remove_blocks)
    main_mesh = main_mesh.replace("%%COOLANT_COMPACT%%", coolant_compact)
    main_mesh = main_mesh.replace("%%PATTERN%%", pattern)
    main_mesh = main_mesh.replace("%%LR_SUBDOMAIN_SWAPS%%", lr_subdomain_swaps)
    main_mesh = main_mesh.replace("%%UR_SUBDOMAIN_SWAPS%%", ur_subdomain_swaps)
    main_mesh = main_mesh.replace("%%RENAME%%", rename)
    main_mesh = main_mesh.replace("%%FINAL_LINES%%", final_MG_lines)
    main_mesh = main_mesh.replace("%%POSTPROCESSOR%%", post_processor)
    return main_mesh


def main(assembly, build_fluid, build_solid):

    # nested dictionary to define the solid and fluid blocks in each mesh
    # the first key represents which assembly model is being built (inner, middle or outer)
    blocks = {
        "inner": {"fluid": "101", "solid": "1 2 3 4 5 6 8"},
        "middle": {"fluid": "101", "solid": "1 2 3 4 5 6 7 8 9"},
        "outer": {"fluid": "101", "solid": "1 2 3 4 5 6 8"},
    }

    coolant_compact = {
        "fluid": """
  [coolant_compact]
    type = PolygonConcentricCircleMeshGenerator
    num_sides = '6'
    polygon_size = '${fparse pin_lattice_pitch/2}'
    ring_radii = '${coolant_compact_radius}'
    ring_intervals = '1'
    num_sectors_per_side = '6 6 6 6 6 6'
    ring_block_ids = '101'
    ring_block_names = 'coolant'
    background_block_ids = '1'
    background_block_names = 'graphite'
    background_intervals = '3'
  []""",
        "solid": """
  [coolant_compact] # create region with higher radii density near interface
    type = PolygonConcentricCircleMeshGenerator
    num_sides = '6'
    polygon_size = '${fparse pin_lattice_pitch/2}'
    ring_radii = '${coolant_compact_radius} ${fparse 1.25*coolant_compact_radius}'
    ring_intervals = '1 4'
    num_sectors_per_side = '6 6 6 6 6 6'
    ring_block_ids = '101 1'
    ring_block_names = 'coolant graphite'
    background_block_ids = '1'
    background_block_names = 'graphite'
    interface_boundary_id_shift = 100
    create_inward_interface_boundaries = true
    background_intervals = '3'
  []""",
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
    final_MG_lines = {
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
        mesh_lines = build_mesh_file(
            blocks[assembly]["solid"],
            coolant_compact["fluid"],
            patterns[assembly],
            lr_subdomain_swaps[assembly],
            ur_subdomain_swaps[assembly],
            rename_blocks[assembly],
            final_MG_lines["fluid"],
            post_processor_lines["fluid"],
        )
        with open("fluid_mesh.i", "w") as mesh_file:
            mesh_file.write(mesh_lines)

    if build_solid:
        # the solid mesh has one extra mesh generator block
        mesh_lines = build_mesh_file(
            blocks[assembly]["fluid"],
            coolant_compact["solid"],
            patterns[assembly],
            lr_subdomain_swaps[assembly],
            ur_subdomain_swaps[assembly],
            rename_blocks[assembly],
            final_MG_lines["solid"],
            post_processor_lines["solid"],
        )
        with open("solid_mesh.i", "w") as mesh_file:
            mesh_file.write(mesh_lines)


if __name__ == "__main__":
    args = build_parser()

    main(args.assembly, args.f, args.s)
