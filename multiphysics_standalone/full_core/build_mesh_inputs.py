import argparse


def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("-f", action="store_true")
    parser.add_argument("-s", action="store_true")

    return parser.parse_args()


def build_mesh_file(remove_blocks):
    main_template_filename = "full_core_mesh_template.i"
    drum_template_filename = "control_drum_template.i"

    drum_data = (
        {"sides_to_adapt": [3, 4], "start_angle": 225},
        {"sides_to_adapt": [2, 3, 4], "start_angle": 195},
        {"sides_to_adapt": [2, 3], "start_angle": 165},
        {"sides_to_adapt": [1, 2, 3], "start_angle": 135},
        {"sides_to_adapt": [1, 2], "start_angle": 105},
        {"sides_to_adapt": [0, 1, 2], "start_angle": 75},
        {"sides_to_adapt": [0, 1], "start_angle": 45},
        {"sides_to_adapt": [5, 0, 1], "start_angle": 15},
        {"sides_to_adapt": [5, 0], "start_angle": 345},
        {"sides_to_adapt": [4, 5, 0], "start_angle": 315},
        {"sides_to_adapt": [4, 5], "start_angle": 285},
        {"sides_to_adapt": [3, 4, 5], "start_angle": 255},
    )

    with open(drum_template_filename) as drum_template:
        drum_template_lines = "".join(drum_template.readlines())

    drum_lines = ""
    for drum_num, drum_info in enumerate(drum_data):
        num_sides = len(drum_info["sides_to_adapt"])
        meshes_to_adapt_to = " ".join(["outer_assembly"] * num_sides)
        sides_to_adapt = " ".join(str(x) for x in drum_info["sides_to_adapt"])
        start_angle = str(drum_info["start_angle"])

        this_drum = drum_template_lines.replace("%%DRUM_NUM%%", str(drum_num))
        this_drum = this_drum.replace("%%MESHES_TO_ADAPT_TO%%", meshes_to_adapt_to)
        this_drum = this_drum.replace("%%SIDES_TO_ADAPT%%", sides_to_adapt)
        this_drum = this_drum.replace("%%START_ANGLE%%", start_angle)

        drum_lines += this_drum

    with open(main_template_filename) as main_template:
        main_template_lines = "".join(main_template.readlines())

    main_mesh = main_template_lines.replace("%%CONTROL_DRUMS%%", drum_lines)
    main_mesh = main_mesh.replace("%%REMOVE_BLOCKS%%", remove_blocks)

    return main_mesh


def main():
    args = build_parser()

    blocks = {}
    blocks["solid"] = "1 2 3 4 5 6 7 8 9 107 108"
    blocks["fluid"] = "101"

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
        mesh_lines = build_mesh_file(blocks["solid"])
        mesh_lines = mesh_lines.replace("%%FINAL_LINES%%", final_lines["fluid"])
        with open("fluid_mesh.i", "w") as mesh_file:
            mesh_file.write(mesh_lines)

    if args.s:
        # the solid mesh has one extra mesh generator block
        mesh_lines = build_mesh_file(blocks["fluid"])
        mesh_lines = mesh_lines.replace("%%FINAL_LINES%%", final_lines["solid"])
        with open("solid_mesh.i", "w") as mesh_file:
            mesh_file.write(mesh_lines)


if __name__ == "__main__":
    main()
