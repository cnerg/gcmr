import openmc, openmc.deplete
from compare_results import compute_burnups
from argparse import ArgumentParser
import numpy as np
import matplotlib.pyplot as plt
import common_input as specs
import convert_specs_to_openmc_units as units
from typing import Literal


def main(results_path, drum_angles):
    # plotting convenience
    plt.rcParams["font.family"] = "serif"
    plt.rcParams["font.serif"] = "Ubuntu"
    plt.rcParams["xtick.labelsize"] = 8
    plt.rcParams["ytick.labelsize"] = 8
    plt.rcParams["lines.markersize"] = 4

    ###############################################################################
    # DRUM EIGENVALUE DATA
    ###############################################################################

    burnups, _ = compute_burnups(
        f"{results_path}/{drum_angles[0]}", specs.full_core_power / 6
    )
    angle_to_eigs_dict = populate_eigs_dict(drum_angles, results_path)
    plot_eigenvalue_over_drum_angles(burnups, angle_to_eigs_dict)

    ###############################################################################
    # ISOTOPE PLOTS
    ###############################################################################
    reactor_physics_isotopes = ["U235", "U238", "Pu239", "Pu240", "Pu241"]
    poisons = ["Gd157", "Gd155", "Xe135"]
    nuclide_list = list(set(reactor_physics_isotopes + poisons))

    for nuc in nuclide_list:
        plot_total_atoms(nuc, results_path, drum_angles)
    # zoomed in poison plots
    ylims = [[3e23, 1.3e24], [1e23, 1.3e24], [1e22, 9e23]]
    slices = [(0, 20), (0, 25), (20, 40)]
    for nuc in ["Gd157", "Gd155"]:
        for ylim, slice in zip(ylims, slices):
            plot_total_atoms(
                nuc,
                results_path,
                drum_angles,
                yscale="log",
                ylim=ylim,
                slice_tuple=slice,
            )


def plot_eigenvalue_over_drum_angles(burnups, angle_to_eigs_dict):
    """
    Function to plot k vs BU over a range of control drum angles

    Parameters
    __________
    burnups : list of float, burnup points with data
    angle_to_eigs_dict : dict, int -> ndarray containing k,sig_k values
    """
    for angle, data in angle_to_eigs_dict.items():
        data = angle_to_eigs_dict[angle]
        k, sig_k = data[:, 0], data[:, 1]
        plt.errorbar(
            burnups,
            k,
            fmt=".",
            yerr=sig_k,
            elinewidth=1,
            capsize=2,
            capthick=1,
            label=angle,
        )
    plt.xlabel("Burnup [GWd/tonne-U]")
    plt.ylabel("keff")
    plt.xticks(np.linspace(0, 62, 32))
    plt.yticks(np.linspace(0.925, 1.05, 11))
    plt.title("Depleting Each Drum Angle with MP Properties")
    plt.grid()
    plt.legend(ncols=2)
    plt.xlabel("Burnup [GWd/tonne-U]")
    plt.savefig("pass_1.png")
    plt.clf()


def populate_eigs_dict(drum_angles, results_path):
    """
    Populates a dictionary of depletion data over a range of control drum angles

    Parameters
    __________
    drum_angles : list of int, angles over which there is data
    results_path : str, path to directory that houses each angles' data

    Returns
    _______
    angle_to_eigs_dict : dict, int -> ndarray containing k,sig_k values
    """
    angle_to_eigs_dict = {}
    for angle in drum_angles:
        results = openmc.deplete.Results(
            filename=f"{results_path}/{angle}/depletion_results.h5"
        )
        _, data = results.get_keff(time_units="d")
        angle_to_eigs_dict[angle] = data
    return angle_to_eigs_dict


def populate_depletable_ID_lists(materials):
    """
    find's all the depletable fuel and poison IDs for a given openmc.Material object
    Parameters
    _________
    materials : openmc.Materials object from which to collect depletable material IDs

    Returns
    _______
    depletable_fuel_mat_ids : list of str, the list of IDs corresponding to each fuel material in the problem
    depletable_fuel_mat_ids : list of str, the list of IDs corresponding to each poison material in the problem
    """
    if type(materials) is not type(openmc.Materials()):
        raise TypeError(
            f"You have not passed in an openmc.Material object and instead have passed in a {type(materials)}"
        )

    depletable_fuel_mat_ids = []
    depletable_poison_mat_ids = []
    for mat in materials:
        if mat.depletable:
            if "Fuel" in mat.name:
                depletable_fuel_mat_ids.append(str(mat.id))
            elif "Poison" in mat.name:
                depletable_poison_mat_ids.append(str(mat.id))
            else:
                print(
                    f"WARNING: you have a depletable material in your materials.xml {mat} that is neither fuel nor poison."
                )
    return depletable_fuel_mat_ids, depletable_poison_mat_ids


def plot_total_atoms(
    nuc,
    results_path,
    drum_angles,
    yscale="linear",
    ylim=None,
    slice_tuple=None,
    one_plot=True,
):
    """
    This function computes the total atoms of a nuclide in the system at each step in
    the simulation and plots the results.

    Parameters
    __________
    nuc : the nuclide to sum and plot at each step
    results_path : str, path to directory that houses each angles' data
    drum_angles : list of int, angles over which there is data
    one_plot : bool, default True, whether to plot the results from each drum angle on one plot or not
    """
    burnups, _ = compute_burnups(
        f"{results_path}/{drum_angles[0]}", specs.full_core_power / 6
    )
    if slice_tuple is None:
        res_slice = slice(None)
        fig_name_base = f"{nuc}_vs_bu.png"
    else:
        start = slice_tuple[0]
        stop = slice_tuple[1]
        res_slice = slice(start, stop)
        fig_name_base = f"{nuc}_vs_bu_slice_idx_{start}_to_{stop}.png"

    if one_plot:
        fig_name = "all_angles_" + fig_name_base
        for angle in drum_angles:
            nuc_history = retrieve_total_atoms(results_path, angle, nuc)
            plt.plot(burnups[res_slice], nuc_history[res_slice], label=str(angle))
        plt.title(f"All Angles {nuc} vs Burnup")
        plt.yscale(yscale)
        if ylim is not None:
            plt.ylim(ylim)
        plt.ylabel(f"{nuc} [atoms]")
        plt.xlabel("Burnup [GWday/tonne-U]")
        plt.minorticks_on()
        plt.grid(which="both")
        plt.legend(ncols=3)
        plt.savefig(fig_name)
        plt.clf()
    else:
        for angle in drum_angles:
            fig_name = f"{angle}_rotation_" + fig_name_base
            nuc_history = retrieve_total_atoms(results_path, angle, nuc)
            plt.plot(burnups[res_slice], nuc_history[res_slice])
            plt.title(f"{angle} {nuc} vs Burnup")
            plt.yscale(yscale)
            if ylim is not None:
                plt.ylim(ylim)
            plt.ylabel(f"{nuc} [atoms]")
            plt.xlabel("Burnup [GWday/tonne-U]")
            plt.minorticks_on()
            plt.grid(which="both")
            plt.savefig(fig_name)
            plt.clf()

    return


def retrieve_total_atoms(
    results_path,
    angle,
    nuc,
    count="both",
    timestep_units="d",
):
    """
    This function sums the total atoms of a nuclide over every depletable material in the system
    at each burnup step.

    Parameters
    __________
    results_path : str, path to directory that houses each angles' data
    angle : str or int, the angle case to query dat from
    nuc : str, nuclide to sum
    count : one of ["fuel", "poison", "both"], default "both". type of material over which to sum
    timestep_units : str, optional, default "d". the string for the timestep unit for OpenMC to use

    Returns
    ________
    total_atoms : list of float, the list of total atoms at each time step with the user specified settings
    """
    results = openmc.deplete.Results(
        filename=f"{results_path}/{angle}/depletion_results.h5"
    )
    materials = openmc.Materials.from_xml(
        f"{results_path}/{angle}/depl_results/materials.xml"
    )

    depletable_fuel_mat_ids, depletable_poison_mat_ids = populate_depletable_ID_lists(
        materials
    )
    if count == "both":
        id_list = depletable_fuel_mat_ids + depletable_poison_mat_ids
    elif count == "fuel":
        id_list = depletable_fuel_mat_ids
    elif count == "poison":
        id_list = depletable_poison_mat_ids
    else:
        raise ValueError(f'{count} must be "fuel", "poison", or "both".')

    times = results.get_times(time_units="d")
    total_atoms = np.zeros(len(times))
    for idx, mat in enumerate(id_list):
        _, atoms = results.get_atoms(
            mat=mat,
            nuc=nuc,
            nuc_units="atoms",
            time_units=timestep_units,
        )
        total_atoms += atoms
    return total_atoms


def parse_args():
    ap = ArgumentParser()
    ap.add_argument(
        "-rp",
        "--results_path",
        dest="results_path",
        type=str,
        help="the path to the depletion_results.h5 file",
    )
    ap.add_argument(
        "-a",
        "--angles",
        dest="angles",
        nargs="+",
        default=[0, 30, 60, 90, 120, 150, 180],
        help="The drum angles to include in the data processing. Default: [0, 30, 60, 90, 120, 150, 180]",
    )
    return ap.parse_args()


if __name__ == "__main__":
    args = parse_args()
    units.convert_specs_to_openmc_units()
    main(args.results_path, args.angles)
