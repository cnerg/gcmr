import argparse
from pathlib import Path
from string import Template

class MooseTemplate(Template):
    delimiter = '%'

valid_assemblies = ["inner", "middle", "outer"]


def build_parser():
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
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


def build_mesh_file(
    n_fuel_compacts,
    solid_blocks,
    fluid_blocks,
    control_comment,
    n_particles,
    n_inactive,
    n_active,
):
    openmc_template_filename = "openmc_template.i"

    with open(openmc_template_filename) as openmc_template_file:
        openmc_template = MooseTemplate(openmc_template_file.read())

    return openmc_template.substitute(
        N_FUEL_COMPACTS = n_fuel_compacts,
        SOLID_BLOCKS = solid_blocks,
        FLUID_BLOCKS = fluid_blocks,
        CONTROL_COMMENT = control_comment,
        N_PARTICLES = str(n_particles),
        N_INACTIVE = str(n_inactive),
        N_TOTAL_BATCHES = str(n_inactive + n_active)
    )

def main(assembly, n_particles, n_inactive, n_active):

    n_fuel_compacts = {"inner": "42", "middle": "48", "outer": "48"}
    blocks = {
        "inner": {"fluid": "101", "solid": "1 2 3 4 5 6 8"},
        "middle": {"fluid": "101", "solid": "1 2 3 4 5 6 7 8 9"},
        "outer": {"fluid": "101", "solid": "1 2 3 4 5 6 8"},
    }
    control_comment = {"inner": "", "middle": "control_hole_he (7), ", "outer": ""}
    openmc_lines = build_mesh_file(
        n_fuel_compacts[assembly],
        blocks[assembly]["solid"],
        blocks[assembly]["fluid"],
        control_comment[assembly],
        n_particles,
        n_inactive,
        n_active,
    )

    with open("openmc.i", "w") as openmc_file:
        openmc_file.write(openmc_lines)
    return


if __name__ == "__main__":
    args = build_parser()

    main(
        args.assembly,
        args.n_particles,
        args.n_inactive,
        args.n_active,
    )
