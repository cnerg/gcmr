import argparse
from collections import defaultdict

import build_mesh_inputs
import build_solid
import build_coolant_channel_generators

def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument("-f", "--fluid_mesh", action="store_true")
    parser.add_argument("-s", "--solid_mesh", action="store_true")
    parser.add_argument("--main_app", action="store_true" )
    parser.add_argument("--sub_app", action="store_true" )
    parser.add_argument("-a", "--assembly", dest="assembly", choices=["inner", "middle", "outer"])
    return parser.parse_args()


if __name__ == "__main__":
    args = build_parser()

    build_mesh_inputs.main(args.assembly, args.fluid_mesh, args.solid_mesh)
    build_solid.main(args.assembly, args.main_app, args.sub_app)
    build_coolant_channel_generators.main(args.assembly)

