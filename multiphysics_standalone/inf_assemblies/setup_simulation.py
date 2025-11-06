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
        dest="fluid_mesh",
        help="Build fluid mesh input file",
    )
    parser.add_argument(
        "-s",
        "--solid_mesh",
        default=False,
        action="store_true",
        dest="solid_mesh",
        help="Build solid mesh input file",
    )
    parser.add_argument(
        "--main_app",
        default=False,
        action="store_true",
        dest="main_app",
        help="Build Main App version of solid input file in MOOSE THM directory",
    )
    parser.add_argument(
        "--sub_app",
        default=False,
        action="store_true",
        dest="sub_app",
        help="Build Sub-app version of solid input file",
    )
    current_assembly = Path.cwd().stem
    if current_assembly not in valid_assemblies:
        current_assembly = None
    parser.add_argument(
        "--assembly",
        dest="assembly",
        choices=valid_assemblies,
        default=current_assembly,
        help="Assembly type to build",
    )
    parser.add_argument(
        "-nr",
        "--n_refl_axial",
        dest="n_refl_axial",
        type=int,
        default=3,
        help="Number of axial cell divisions for each reflector: default 2 per reflector",
    )
    parser.add_argument(
        "-na",
        "--n_act_axial",
        dest="n_act_axial",
        type=int,
        default=10,
        help="Number of axial cell divisions for fuel containing region: default 10",
    )
    parser.add_argument(
        "-p",
        "--n_particles",
        dest="n_particles",
        type=int,
        default=50000,
        help="Number of particles per batch: default 50000",
    )
    parser.add_argument(
        "-i",
        "--n_inactive",
        dest="n_inactive",
        type=int,
        default=50,
        help="Number of inactive batches: default 50",
    )
    parser.add_argument(
        "-a",
        "--n_active",
        dest="n_active",
        type=int,
        default=100,
        help="Number of active batches: default 100",
    )
    return parser.parse_args()


def main():
    args = build_parser()

    build_mesh_inputs.main(args.assembly, args.fluid_mesh, args.solid_mesh)
    build_solid.main(args.assembly, args.main_app, args.sub_app)
    build_openmc.main(
        args.assembly,
        args.n_particles,
        args.n_inactive,
        args.n_active,
    )
    build_coolant_channel_generators.main(args.assembly)
    make_multiphysics_assembly.main(
        args.assembly,
        args.n_refl_axial,
        args.n_act_axial,
        args.n_particles,
        args.n_inactive,
        args.n_active,
    )


if __name__ == "__main__":
    main()
