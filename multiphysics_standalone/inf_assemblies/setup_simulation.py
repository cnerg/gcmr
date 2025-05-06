import argparse
from pathlib import Path

import build_mesh_inputs
import build_solid
import build_openmc
import build_coolant_channel_generators
import make_multiphysics_assembly

valid_assemblies = ["inner", "middle", "outer"]


def build_parser():
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "-f",
        "--fluid_mesh",
        default=False,
        action="store_true",
        help="Build fluid mesh input file",
    )
    parser.add_argument(
        "-s",
        "--solid_mesh",
        default=False,
        action="store_true",
        help="Build solid mesh input file",
    )
    parser.add_argument(
        "--main_app",
        default=False,
        action="store_true",
        help="Build Main App version of solid input file in MOOSE THM directory",
    )
    parser.add_argument(
        "--sub_app",
        default=False,
        action="store_true",
        help="Build Sub-app version of solid input file",
    )
    current_assembly = Path.cwd().stem
    if current_assembly not in valid_assemblies:
        current_assembly = None
    parser.add_argument(
        "-a",
        "--assembly",
        dest="assembly",
        choices=valid_assemblies,
        default=current_assembly,
        help="Assembly type to build",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = build_parser()

    build_mesh_inputs.main(args.assembly, args.fluid_mesh, args.solid_mesh)
    build_solid.main(args.assembly, args.main_app, args.sub_app)
    build_openmc.main(args.assembly, args.n_in)
    build_coolant_channel_generators.main(args.assembly)
    make_multiphysics_assembly.main()
