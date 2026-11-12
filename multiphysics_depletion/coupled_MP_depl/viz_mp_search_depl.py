import openmc, openmc.deplete
from argparse import ArgumentParser
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import common_input as specs
import convert_specs_to_openmc_units as units

# gcmr script imports
import viz_drum_depletion
from compare_results import compute_initial_mass_isotope


def main(path, two_stage_schedule_path, two_stage_path, original_xml):
    """
    Given a path to simulation and a relative path to the original XML, plot the mp search + depl results

    Parameters
    ----------
    path : str, path to the simulation inputs
    two_stage_schedule_path : str, path to schedule.csv for the two tage method
    two_stage_path : str, path to the two_stage results, angle and theta_crit_depl directories.
    original_xml : str, location of original XML input relative to `path`
    """
    # plotting convenience
    plt.rcParams["font.family"] = "serif"
    plt.rcParams["font.serif"] = "Ubuntu"
    plt.rcParams["xtick.labelsize"] = 8
    plt.rcParams["ytick.labelsize"] = 8
    plt.rcParams["lines.markersize"] = 4

    ###############################################################################
    # DRUM AND EIGENVALUE RESULTS
    ###############################################################################

    time_steps = [0.5, 0.5, 2, 2, 5, 10, 15] + [30] * 7 + [60] * 37

    # go through all directories and get the critical drum angle and end of mp search eigenvalue
    cardinal_mp_search_results_dict = get_critical_search_results(time_steps)

    # go to depletion_results.h5 and get end of step eigenvalue data
    burnups, depleted_keff, results, materials = get_openmc_model_and_depletion_data(
        path, original_xml
    )

    plot_search_and_deplete(burnups, cardinal_mp_search_results_dict, depleted_keff)
    plot_search_and_deplete(
        burnups, cardinal_mp_search_results_dict, depleted_keff, N_sigma=3
    )

    # compare two stage and mp_search critical angle predictions
    _, _, two_stage_EOS_burnups, _, two_stage_critical_angles = np.loadtxt(
        two_stage_schedule_path, skiprows=1, delimiter=",", unpack=True
    )
    # add 0 to beginning since it's omitted in CSV
    two_stage_burnups = np.insert(two_stage_EOS_burnups, 0, 0)
    compare_crit_angles(
        two_stage_burnups,
        two_stage_critical_angles,
        burnups,
        [float(val[0]) for val in cardinal_mp_search_results_dict.values()],
    )

    ###############################################################################
    # ISOTOPE PLOTS
    ###############################################################################
    reactor_physics_isotopes = ["U235", "U238", "Pu239", "Pu240", "Pu241"]
    poisons = ["Gd157", "Gd155", "Xe135", "Sm149"]
    nuclide_list = list(set(reactor_physics_isotopes + poisons))

    for nuc in nuclide_list:
        plot_total_atoms(nuc, results, materials, burnups)
        compare_total_atoms(
            nuc, (burnups, results, materials), two_stage_path, two_stage_burnups
        )


def compare_total_atoms(nuc, MPCS_tuple, two_stage_path, two_stage_bu):
    """
    Plot isotopic totals as a function of burnup for two stage and MPCS on one plot,
    both as totals and a ratio.

    Parameters
    ----------
    nuc : str, the nuclide to compare
    MPCS_tuple : tuple of MPCS data needed for plotting
    two_stage_path : str, path to the two_stage results, angle and theta_crit_depl directories
    two_stage_bu : np.array, burnup points over which there is data
    """

    # break tuple into individual variables for clarity and reuse
    MPCS_bu = MPCS_tuple[0]
    MPCS_results = MPCS_tuple[1]
    MPCS_mats = MPCS_tuple[2]

    MPCS_total_atoms = retrieve_total_atoms(nuc, MPCS_results, MPCS_mats)
    two_stage_total_atoms = viz_drum_depletion.retrieve_total_atoms(
        two_stage_path, "theta_crit_depl", nuc
    )
    plt.plot(
        two_stage_bu, two_stage_total_atoms, "o", color="#EE7733", label="Two Stage"
    )
    plt.plot(MPCS_bu, MPCS_total_atoms, "o", color="#0077BB", label="MPCS")
    plt.xlim([0, 62])
    plt.xticks(np.linspace(0, 62, 32))
    plt.xlabel("Burnup [GWday/tonne-U]")
    plt.yscale("log")
    plt.ylabel(f"{nuc} [atoms]")
    plt.legend()
    plt.grid(linewidth=0.7)
    plt.savefig(f"{nuc}_vs_bu_comparison.png", dpi=400)
    plt.clf()

    ratio = []
    for bu_idx in range(len(MPCS_bu)):
        if MPCS_total_atoms[bu_idx] == 0:
            if bu_idx == 0:
                ratio.append(1.0)
            else:
                print(
                    "WARNING: The MPCS total atoms was zero for a step that was not the first step"
                )
        else:
            ratio.append(two_stage_total_atoms[bu_idx] / MPCS_total_atoms[bu_idx])

    plt.plot(MPCS_bu, ratio, "o", color="#EE3377")
    plt.ylim([0.85, 1.15])
    plt.xlim([0, 62])
    plt.xticks(np.linspace(0, 62, 32))
    plt.xlabel("Burnup [GWday/tonne-U]")
    plt.ylabel(f"{nuc} Ratio Total Atoms Two Stage to MPCS")
    plt.grid(linewidth=0.7)
    plt.tight_layout()
    plt.savefig(f"{nuc}_vs_bu_ratio_two_stage_to_MPCS.png", dpi=400)
    plt.clf()

    return


def compare_crit_angles(
    two_stage_burnups, two_stage_critical_angles, MPCS_burnups, MPCS_crit_angles
):
    """
    Plot two stage angles and MPCS angles on one plot.

    Parameters
    ----------
    two_stage_burnups : np.array, burnups for the two stage method
    two_stage_critical_angles : np.array, critical angles for each burnup in two_stage_burnups
    MPCS_burnups : burnups for the multiphysics search points
    MPCS_crit_angles : list of multiphysics criticality search angles for each burnup in MPCS_burnups

    """
    plt.stairs(
        two_stage_critical_angles,
        two_stage_burnups,
        color="#EE7733",
        linewidth=1,
        baseline=None,
        label="Two Stage",
    )
    plt.stairs(
        MPCS_crit_angles,
        MPCS_burnups,
        color="#0077BB",
        linewidth=2,
        baseline=None,
        label="MPCS",
    )
    plt.xlim([0, 62])
    plt.ylim([0, 180])
    plt.xticks(np.linspace(0, 62, 32))
    plt.yticks(np.linspace(0, 180, 7))
    plt.xlabel("Burnup [GWday/tonne-U]")
    plt.ylabel("Control Drum Angle [degrees]")
    plt.title(r"$\theta_{crit}$ Predictions for Low and High Fidelity Models")
    plt.legend()
    plt.grid(linewidth=0.7)
    plt.savefig("crit_angle_comparison.png", dpi=400)
    plt.clf()


def get_critical_search_results(time_steps):
    """
    Assumes there are step_N_dt_T directories each containing an mp_crit_tol_2.csv.
    Grabs the final timestep critical drum angle and corresponding keff.

    Parameters
    ----------
    time_steps : list of int, the list of dt for each burnup step

    Returns : dict, results of each search at each step. dir_name str -> (critical_angle, (k,sig_k)) tuple
    -------
    """
    cardinal_mp_search_results_dict = {}  # outputs dir name -> theta,k data
    for step_num, dt in enumerate(time_steps):
        dir_name = f"step_{step_num}_dt_{dt}"
        _, critical_value, _, k, _, k_std_dev, _, _, _, _, rel_norm_ratio, _ = (
            np.loadtxt(
                f"{dir_name}/mp_crit_tol_2.csv",
                skiprows=1,
                delimiter=",",
                unpack=True,
                dtype=float,
            )
        )
        # add only the final, converged values
        cardinal_mp_search_results_dict[dir_name] = (
            critical_value[-1],
            (k[-1], k_std_dev[-1]),
        )
    return cardinal_mp_search_results_dict


def get_openmc_model_and_depletion_data(path, original_xml):
    """
    Extracts the end of depletion step eigenvalue from the OpenMC depletion_results.h5

    Parameters
    ---------
    path : openmc.deplete.Results object from which to query nuclide data
    original_xml : str, path relative to path containing the original XML inputs

    Returns
    -------
    burnups: numpy array of computed burnups
    keff : numpy array of computed eigenvalues. the first entry corresopnds to BOL and every other entry represents the end of depletion step value
    results : openmc.deplete.Results object for further processing
    materials : openmc.Materials object for further processing
    """
    results = openmc.deplete.Results(f"{path}/depl_outputs/depletion_results.h5")
    materials = openmc.Materials.from_xml(f"{path}/{original_xml}/materials.xml")

    times, keff = results.get_keff(time_units="d")
    burnups = compute_burnups(results, materials, times, specs.full_core_power / 6)
    return burnups, keff, results, materials


def plot_total_atoms(
    nuc, results, materials, burnups, count="both", yscale="linear", ylim=None
):
    """
    Given a specific nuclide, sum the atoms of it in the system at every burnup step.

    Parameters
    ----------
    nuc : str, nuclide to plot
    results : openmc.deplete.Results object containing data for each step
    materials : openmc.Materials object containing all the materials in the problem
    burnups : numpy array, burnup at each simulation point
    count : str, default "both". which depletable materials to include when totaling. other options are fuel and poison.
    yscale : str, default "linear"
    ylim : str, default None
    """
    total_atoms = retrieve_total_atoms(nuc, results, materials, count)
    plt.plot(burnups, total_atoms, "-o")
    plt.title(f"{nuc} Total Atoms")
    plt.ylabel(f"{nuc} [atoms]")
    if ylim is not None:
        plt.ylim(ylim)
    plt.yscale(yscale)
    plt.xlabel("Burnup [GWday/tonne-U]")
    plt.minorticks_on()
    plt.grid(which="both")
    plt.savefig(f"{nuc}_vs_bu.png", dpi=400)
    plt.clf()


def retrieve_total_atoms(
    nuc,
    results,
    materials,
    count="both",
    timestep_units="d",
):
    """
    Total the atoms in the entire system for a specific nuclide.

    Parameters
    ---------
    nuc : str, nuclide to total
    results : openmc.deplete.Results object containing data for each step
    materials : openmc.Materials object containing all the materials in the problem
    count : str, default "both". which depletable materials to include when totaling. other options are fuel and poison.
    timestep_units: str, default "d"
    Returns
    -------
    """
    depletable_fuel_mat_ids, depletable_poison_mat_ids = (
        viz_drum_depletion.populate_depletable_ID_lists(materials)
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


def create_lc(ordered_points, colors, linestyles):
    """
    Given a list of points, group them into pairs to draw lines between each pair

    Parameters
    ---------
    ordered_points : list of tuples of points to connect, assumed that the first two points are connected, the second two are connected, and so on
    colors : str, color to use in each line
    linestyles: str, the type of line to use in the figure

    Returns
    -------
    matplotlib.collections.Linecollection for specified parameters
    """
    # take the ordered poitns and zip them into groups of two so that LineCollection draws a line between the two points in each tuple
    list_of_segment_pairs = list(zip(ordered_points[1::2], ordered_points[::2]))
    return LineCollection(
        list_of_segment_pairs,
        colors=colors,
        linestyles=linestyles,
        linewidths=1,
        zorder=2,
    )


def plot_search_and_deplete(
    burnups,
    cardinal_mp_search_results_dict,
    depleted_keff,
    N_sigma=2,
    add_numbering=False,
):
    """
    Plot the BOS eigenvalues and drum data from Cardinal on the same plot
    as the EOS eigenvalues from OpenMC depletion.

    Parameters
    ---------
    burnups : numpy array, burnup at each simulation point
    cardinal_mp_search_results_dict : dict, contains each steps critical drum angle and evaluated keff
    depleted_keff : ndarray of k,sig_k data from OpenMC depletion
    N_sigma : the number of sigma to use in errorbars
    """

    # crit angles are applied for entire burnup step
    crit_angles = [float(val[0]) for val in cardinal_mp_search_results_dict.values()]
    # keff data from the multiphysics search is only for the beginning of step k
    mp_search_keff_data = np.array(
        [val[1] for val in cardinal_mp_search_results_dict.values()]
    )

    fig, (ax1, ax2) = plt.subplots(2, 1)
    # use BOL k from depletion, there will be no mp_search k,theta at the final burnup
    ax1.errorbar(
        burnups[:-1],
        mp_search_keff_data[:, 0],
        marker="o",
        linestyle="None",
        markerfacecolor="None",
        yerr=N_sigma * mp_search_keff_data[:, 1],
        elinewidth=1,
        capsize=2,
        capthick=1,
        label="BOS",
    )
    # we use the BOL k from the mp search, so skip that entry from the depletion_results.h5 data
    ax1.errorbar(
        burnups[1:],
        depleted_keff[1:, 0],
        marker="s",
        linestyle="None",
        yerr=N_sigma * depleted_keff[1:, 1],
        elinewidth=1,
        capsize=2,
        capthick=1,
        label="EOS",
    )
    if add_numbering is True:
        for step, (bu, mps_k) in enumerate(
            zip(burnups[:-1], mp_search_keff_data[:, 0])
        ):
            ax1.annotate(
                step,
                xy=(bu, mps_k),
                textcoords="offset points",
                xytext=(0, 22),
                ha="center",
                va="bottom",
                fontsize=6,
            )

    for bu_idx, (bu, mps_k, dep_k, crit_angle) in enumerate(
        zip(burnups[1:], mp_search_keff_data[:, 0], depleted_keff[1:, 0], crit_angles)
    ):
        print(
            f"step {bu_idx:2} (angle={crit_angle:0.5f} with k={mps_k:0.5f}) ends at bu={bu:9.5f} with depleted k={dep_k:0.5f}"
        )

    ax1.axhline(y=1.0, color="black")
    ax1.set_yticks(np.linspace(0.996, 1.004, 9))
    ax1.set_ylabel("keff")
    ax2.stairs(
        crit_angles,
        burnups,
        color="green",
        linewidth=1,
        baseline=None,
        label=r"$\theta_{crit}$",
    )
    ax2.set_axisbelow(True)

    # group BOS keff and EOS keff with their burnups
    BOS_tup_list = list(zip(burnups[:-1], mp_search_keff_data[:, 0]))
    EOS_tup_list = list(zip(burnups[1:], depleted_keff[1:, 0]))
    depl_diag_point_pair_list = []
    # loop over the tuple lists and add pairs of points to be connected
    depl_diag_point_pair_list.append(BOS_tup_list[0])
    for bos_tup, eos_tup in zip(BOS_tup_list[1:], EOS_tup_list[:-1]):
        depl_diag_point_pair_list.extend([eos_tup, bos_tup])
    depl_diag_point_pair_list.append(EOS_tup_list[-1])
    ax1.add_collection(
        create_lc(depl_diag_point_pair_list, colors="gray", linestyles="solid")
    )

    ax2.set_xlabel("Burnup [GWday/tonne-U]")
    ax2.set_ylabel("Control Drum Angle [degrees]")
    ax2.set_yticks(np.linspace(0, 180, 7))
    for ax in [ax1, ax2]:
        ax.set_xticks(np.linspace(0, 62, 32))
        ax.legend()
        ax.grid()
    plt.suptitle(
        f"Multiphysics Criticality Search + Depletion ({N_sigma}"
        + r"$\sigma$ error bars)"
    )
    fig.tight_layout()
    plt.savefig(f"sawtooth_{N_sigma}sigma.png", dpi=400)
    plt.clf()


def compute_burnups(results, materials, times, power):
    """
    Converts timesteps into burnups [GWd/tonne-U] given results + materials + time steps

    Parameters
    ---------
    results : openmc.deplete.Results object from which to query nuclide data
    materials : openmc.Materials object corresponding to the model, used to find all fuel materials in the problem
    times : the total time simulated at each burn step in units of [d]
    power: the simulation power used for each step (assumes constant power simulation)

    Returns
    -------
    burnups: numpy array of computed burnups
    """
    # list to store OpenMC fuel material IDs ordered by material index
    depletable_fuel_mat_ids, _ = viz_drum_depletion.populate_depletable_ID_lists(
        materials
    )  # does not require poison IDs for initial fuel loading

    # compute burnup at each time step
    amu_to_kg = 1.6605390666e-27  # kg per amu
    GW_per_W = 1e-9
    amu = {235: 235.0439299, 238: 238.05078826}  # amu of U235,  amu of U238
    # dictionary of kg per atom for fuel isotopes
    kg_per_atom = {mass: amu * amu_to_kg for mass, amu in amu.items()}

    initial_mass_U = compute_initial_mass_isotope(
        results, depletable_fuel_mat_ids, "U235", kg_per_atom[235]
    )
    initial_mass_U += compute_initial_mass_isotope(
        results, depletable_fuel_mat_ids, "U238", kg_per_atom[238]
    )
    burnups = times * power / initial_mass_U * GW_per_W
    return burnups


def parse_args():
    ap = ArgumentParser()
    ap.add_argument(
        "-p",
        "--path",
        dest="path",
        type=str,
        help="The path to the MPCS simulation inputs, which contains multiphysics and depletion results in sub-directories",
    )
    ap.add_argument(
        "-tssp",
        "--two_stage_schedule_path",
        dest="two_stage_schedule_path",
        type=str,
        default="/home/lgross/cnerg/gcmr/multiphysics_depletion/BOL_mp_depl/schedule.csv",
        help="The path to the schedule.csv file",
    )
    ap.add_argument(
        "-tsp",
        "--two_stage_path",
        dest="two_stage_path",
        type=str,
        help="The path to the two_stage results, angle and theta_crit_depl directories.",
    )
    ap.add_argument(
        "-oxml",
        "--original_xml",
        dest="original_xml",
        type=str,
        default="original_xml",
        help="The path relative to path containing the original XML inputs needed to start the multiphysics criticality search + depletion simulation.",
    )
    return ap.parse_args()


if __name__ == "__main__":
    args = parse_args()
    units.convert_specs_to_openmc_units()
    main(
        args.path, args.two_stage_schedule_path, args.two_stage_path, args.original_xml
    )
