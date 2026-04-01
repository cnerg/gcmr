import openmc, openmc.deplete
from compare_results import compute_burnups, populate_depletable_fuel_IDs_list,compute_initial_mass_isotope
from argparse import ArgumentParser
import numpy as np
import matplotlib.pyplot as plt
import common_input as specs
import convert_specs_to_openmc_units as units


def main(results_path):
    # plotting convenience
    plt.rcParams["font.family"] = "serif"
    plt.rcParams["font.serif"] = "Ubuntu"
    plt.rcParams["xtick.labelsize"] = 8
    plt.rcParams["ytick.labelsize"] = 8
    plt.rcParams["lines.markersize"] = 4

    ###############################################################################
    # DRUM EIGENVALUE DATA
    ###############################################################################
    drum_angles = [0,30,60,90,120,150,180]
    burnups, _ = compute_burnups(f"{results_path}/{drum_angles[0]}", specs.full_core_power/6)
    angle_to_eigs_dict = populate_eigs_dict(drum_angles, results_path)
    plot_eigenvalue_over_drum_angles(burnups, angle_to_eigs_dict)

    ###############################################################################
    # ISOTOPE PLOTS
    ###############################################################################
    reactor_physics_isotopes = ["U235", "U238", "Pu239", "Pu240", "Pu241"]
    poisons = ["Gd157", "Gd155", "Xe135"]
    nuclide_list = list(set(reactor_physics_isotopes + poisons))


def plot_eigenvalue_over_drum_angles(burnups, angle_to_eigs_dict):
    angles = angle_to_eigs_dict.keys()
    for angle in angles:
        data =  angle_to_eigs_dict[angle]
        k, sig_k = data[:,0], data[:, 1]
        plt.errorbar(burnups, k, fmt=".", yerr=sig_k, elinewidth=1, capsize=2, capthick=1, label=angle)
    plt.xlabel("Burnup [GWd/tonne-U]")
    plt.ylabel("keff")
    plt.xticks(np.linspace(0,62,32))
    plt.yticks(np.linspace(0.925,1.05,11))
    plt.title("Depleting Each Drum Angle with MP Properties [Reflective BC]")
    plt.grid()
    plt.legend(ncols=2)
    plt.xlabel("Burnup [GWd/tonne-U]")
    plt.savefig("pass_1_reflective.png")

def populate_eigs_dict(drum_angles, results_path):
    angle_to_eigs_dict = {}
    for angle in drum_angles:
        results = openmc.deplete.Results(
            filename=f"{results_path}/{angle}/depletion_results.h5"
        )
        _, data = results.get_keff(time_units="d")
        angle_to_eigs_dict[angle] = data
    return angle_to_eigs_dict


def parse_args():
    ap = ArgumentParser()
    ap.add_argument(
        "-rp",
        "--results_path",
        dest="results_path",
        type=str,
        help="the path to the depletion_results.h5 file",
    )
    return ap.parse_args()

if __name__ == "__main__":
    args = parse_args()
    units.convert_specs_to_openmc_units()
    main(args.results_path)
