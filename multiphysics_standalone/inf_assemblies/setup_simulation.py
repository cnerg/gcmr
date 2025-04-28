import argparse
from pathlib import Path

import build_mesh_inputs
import build_solid
import build_coolant_channel_generators

valid_assemblies = ["inner", "middle", "outer"]

def build_parser():
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("-f", "--fluid_mesh", 
                        default=True, action="store_true",
                        help="Build mesh for fluids")
    parser.add_argument("-s", "--solid_mesh", 
                        default=True, action="store_true",
                        help="Build mesh for solids")
    parser.add_argument("--main_app", action="store_true",
                        help="Build for us in Main App" )
    parser.add_argument("--sub_app", action="store_true",
                        help="Build for use in Sub-app")
    current_assembly = Path.cwd().stem
    if current_assembly not in valid_assemblies:
        current_assembly = None
    parser.add_argument("-a", "--assembly", dest="assembly", 
                        choices=valid_assemblies, 
                        default=current_assembly, 
                        help="Assembly type to build")
    return parser.parse_args()


if __name__ == "__main__":
    args = build_parser()

    build_mesh_inputs.main(args.assembly, args.fluid_mesh, args.solid_mesh)
    build_solid.main(args.assembly, args.main_app, args.sub_app)
    build_coolant_channel_generators.main(args.assembly)

