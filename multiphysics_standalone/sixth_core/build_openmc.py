import argparse
from string import Template


class MooseTemplate(Template):
    delimiter = "@"


def build_parser():
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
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
    solid_blocks,
    fluid_blocks,
    n_particles,
    n_inactive,
    n_active,
):
    openmc_template_filename = "openmc_template.i"

    with open(openmc_template_filename) as openmc_template_file:
        openmc_template = MooseTemplate(openmc_template_file.read())

    return openmc_template.substitute(
        SOLID_BLOCKS=solid_blocks,
        FLUID_BLOCKS=fluid_blocks,
        N_PARTICLES=str(n_particles),
        N_INACTIVE=str(n_inactive),
        N_TOTAL_BATCHES=str(n_inactive + n_active),
    )


def main(n_particles, n_inactive, n_active):

    blocks = {
        "fluid": "101 601",
        "solid": "1 2 502 3 503 4 504 5 6 7 507 8 508 9 509 107 108",
    }
    openmc_lines = build_mesh_file(
        blocks["solid"],
        blocks["fluid"],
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
        args.n_particles,
        args.n_inactive,
        args.n_active,
    )
