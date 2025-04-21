import argparse
from collections import defaultdict


def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("-f", action="store_true")
    parser.add_argument("-s", action="store_true")
    parser.add_argument("-a", dest="assembly", choices=["inner", "middle", "outer"])
    return parser.parse_args()


def build_mesh_file(
    remove_blocks, pattern, lr_subdomain_swaps, ur_subdomain_swaps, rename, final_lines
):
    """ """
    main_template_filename = "mesh_template.i"

    with open(main_template_filename) as main_template:
        main_template_lines = "".join(main_template.readlines())

    main_mesh = main_template_lines.replace("%%REMOVE_BLOCKS%%", remove_blocks)
    main_mesh = main_mesh.replace("%%PATTERN%%", pattern)
    main_mesh = main_mesh.replace("%%LR_SUBDOMAIN_SWAPS%%", lr_subdomain_swaps)
    main_mesh = main_mesh.replace("%%UR_SUBDOMAIN_SWAPS%%", ur_subdomain_swaps)
    main_mesh = main_mesh.replace("%%RENAME%%", rename)
    main_mesh = main_mesh.replace("%%FINAL_LINES%%", final_lines)
    return main_mesh


def main():
    args = build_parser()

    # nested dictionary to define the solid and fluid blocks in each mesh
    # the first key represents which assembly model is being built (inner, middle or outer)
    blocks = {
        "inner": defaultdict(dict),
        "middle": defaultdict(dict),
        "outer": defaultdict(dict),
    }
    blocks["inner"]["solid"] = "1 2 3 4 5 6 8"
    blocks["inner"]["fluid"] = "101"

    blocks["middle"]["solid"] = "1 2 3 4 5 6 7 8 9"
    blocks["middle"]["fluid"] = "101"

    blocks["outer"]["solid"] = "1 2 3 4 5 6 8"
    blocks["outer"]["fluid"] = "101"

    patterns = {}
    patterns[
        "inner"
    ] = """pattern =   '2 1 0 0 1 2;
                1 3 0 1 0 3 1;
               0 0 1 0 0 1 0 0;
              0 1 0 2 1 2 0 1 0;
             1 0 0 1 0 0 1 0 0 1;
            2 3 1 2 0 1 0 2 1 3 2;
             1 0 0 1 0 0 1 0 0 1;
              0 1 0 2 1 2 0 1 0;
               0 0 1 0 0 1 0 0;
                1 3 0 1 0 3 1;
                 2 1 0 0 1 2'"""
    patterns[
        "middle"
    ] = """pattern =   '0 1 0 0 1 0;
                1 3 0 1 0 3 1;
               0 0 1 0 0 1 0 0;
              0 1 0 2 1 2 0 1 0;
             1 0 0 1 0 0 1 0 0 1;
            0 3 1 2 0 4 0 2 1 3 0;
             1 0 0 1 0 0 1 0 0 1;
              0 1 0 2 1 2 0 1 0;
               0 0 1 0 0 1 0 0;
                1 3 0 1 0 3 1;
                 0 1 0 0 1 0'"""
    patterns[
        "outer"
    ] = """pattern =   '0 1 0 0 1 0;
                1 3 0 1 0 3 1;
               0 0 1 0 0 1 0 0;
              0 1 0 2 1 2 0 1 0;
             1 0 0 1 0 0 1 0 0 1;
            0 3 1 2 0 1 0 2 1 3 0;
             1 0 0 1 0 0 1 0 0 1;
              0 1 0 2 1 2 0 1 0;
               0 0 1 0 0 1 0 0;
                1 3 0 1 0 3 1;
                 0 1 0 0 1 0'"""

    lr_subdomain_swaps = {}
    lr_subdomain_swaps["inner"] = "1 8 2 8 3 8 4 8 5 8 6 8"
    lr_subdomain_swaps["middle"] = "1 8 2 8 3 8 4 8 5 8 6 8 7 8"
    lr_subdomain_swaps["outer"] = "1 8 2 8 3 8 4 8 5 8 6 8"

    ur_subdomain_swaps = {}
    ur_subdomain_swaps["inner"] = "1 8 2 8 3 8 4 8 5 8 6 8"
    ur_subdomain_swaps["middle"] = "1 8 2 8 3 8 4 8 5 8 6 8 7 9"
    ur_subdomain_swaps["outer"] = "1 8 2 8 3 8 4 8 5 8 6 8"

    rename_blocks = {}
    rename_blocks[
        "inner"
    ] = """old_block = '8'
    new_block = 'BeO'"""
    rename_blocks[
        "middle"
    ] = """old_block = '8 9'
    new_block = 'BeO B4C'"""
    rename_blocks[
        "outer"
    ] = """old_block = '8'
    new_block = 'BeO'"""
    final_lines = {}
    final_lines[
        "solid"
    ] = """
  [rename_coolant_sideset]
    type = RenameBoundaryGenerator
    input = 'delete'
    old_boundary = 102 # 102 is what's left after deleting block 101
    new_boundary = 'fluid_solid_interface'
    show_info = true # useful for prining mesh / subdomain ID information 
  []"""
    final_lines["fluid"] = ""

    if args.f:
        mesh_lines = build_mesh_file(
            blocks[args.assembly]["solid"],
            patterns[args.assembly],
            lr_subdomain_swaps[args.assembly],
            ur_subdomain_swaps[args.assembly],
            rename_blocks[args.assembly],
            final_lines["fluid"],
        )
        with open("fluid_mesh.i", "w") as mesh_file:
            mesh_file.write(mesh_lines)

    if args.s:
        # the solid mesh has one extra mesh generator block
        mesh_lines = build_mesh_file(
            blocks[args.assembly]["fluid"],
            patterns[args.assembly],
            lr_subdomain_swaps[args.assembly],
            ur_subdomain_swaps[args.assembly],
            rename_blocks[args.assembly],
            final_lines["solid"],
        )
        with open("solid_mesh.i", "w") as mesh_file:
            mesh_file.write(mesh_lines)


if __name__ == "__main__":
    main()
