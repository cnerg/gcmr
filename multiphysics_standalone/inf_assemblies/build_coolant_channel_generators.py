import argparse
from collections import defaultdict
from string import Template

class MooseTemplate(Template):
    delimiter = '@'

def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("-a", dest="assembly", choices=["inner", "middle", "outer"])
    return parser.parse_args()


def build_mesh_file(include_blocks):
    main_template_filename = "coolant_channel_generator_template.i"
    with open(main_template_filename) as main_template_file:
        main_template = MooseTemplate(main_template_file.read())

    return main_template.substitute(INCLUDE = include_blocks)


def main(assembly):
    include_blocks = {"inner": "4 1", "middle": "1", "outer": "4 1"}

    mesh_lines = build_mesh_file(include_blocks[assembly])
    with open("coolant_channel_generator.i", "w") as mesh_file:
        mesh_file.write(mesh_lines)


if __name__ == "__main__":
    args = build_parser()

    main(args.assembly)
