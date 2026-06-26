import openmc
import openmc.deplete
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from argparse import ArgumentParser
import warnings

warnings.filterwarnings("ignore")


def compute_initial_mass_isotope(results, depletable_fuel_mat_ids, nuc, kg_per_atom):
    """
    computes the initial mass of an isotope in tonnes
    Parameters
    __________
    results : openmc.deplete.Results object to use
    depletable_fuel_mat_ids : list of openmc material IDs for each fuel material
    nuc : nuclide string
    kg_per_atom : mass of one atom of the nuclide specified in kg

    Returns
    _______
    total mass in tonnne of the isotope specified by nuc
    """
    total_atoms = 0.0
    kg_per_tonne = 1000  # amount of kg in one metric tonne
    # sum all mass at first time step of U235
    for idx, mat in enumerate(depletable_fuel_mat_ids):
        _, atoms = results.get_atoms(
            mat=mat,
            nuc=nuc,
            nuc_units="atoms",
            time_units="d",
        )
        # get initial mass in tonne of U235 for each material containig U235 in the reactor
        total_atoms += atoms[0]
    return total_atoms * kg_per_atom / kg_per_tonne


def compute_burnups(results_path, power):
    """
    computes the burnups [GWd/tonne-U] for a given simulation time steps
    Parameters
    __________
    results_path: path to the directory holding the depletion_results.h5 and the materials.xml
    power: the simulation power used for each step (assumes constant power simulation)

    Returns
    _______
    burnups: numpy array of burnups
    len(depletable_fuel_mat_ids): the number of depletable fuel material IDs in the system (int)
    """
    results = openmc.deplete.Results(filename=f"{results_path}/depletion_results.h5")
    materials = openmc.Materials.from_xml(f"{results_path}/materials.xml")
    times = results.get_times(
        time_units="d"
    )  # physical time (starts at t=0), use days for GWd/tonne-U
    # list to store OpenMC fuel material IDs ordered by material index
    depletable_fuel_mat_ids = populate_depletable_fuel_IDs_list(materials)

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
    return burnups, len(depletable_fuel_mat_ids)


def compare_eigenvalues(
    base_path, rep_0, rep_1, power, compute_pcm_diff=True, report_average=False
):
    """
    compares two simulation of eigenvalues either by the reactivity difference in pcm or a ratio between the two

    Parameters
    __________
    base_path: path to the directory containing both simulations
    rep_0: the name of the directory for simulation 0
    rep_1: the name of the directory for simulation 1
    power: the power for the desired comparison
    compute_pcm diff: True if the difference is desired and False if the ratio is instead desired, default True
    report_average: printing utility, which is False by default

    Returns
    _______
    eigenvalue comparison: numpy array, either in delta rho or as a ratio
    uncertainty in eigenvalue: numpy array, uncertainty in above
    average value: float that is the average of the comparison
    average uncertainty: float that is the uncertainy in the average value
    """
    reps = [rep_0, rep_1]
    fraction_to_pcm = 100000
    k = [0, 0]
    sig_k_rel = [0, 0]
    rho = [0, 0]
    for case_idx, rep in enumerate(reps):
        results = openmc.deplete.Results(
            filename=f"{base_path}/{rep}/{power}/depletion_results.h5"
        )
        _, eigs = results.get_keff(time_units="d")
        k[case_idx], sig_k_rel[case_idx] = eigs[:, 0], np.divide(eigs[:, 1], eigs[:, 0])
        rho[case_idx] = 1 - 1 / k[case_idx]
    if compute_pcm_diff:
        pcm_diff = rho[0] - rho[1]  # delta rho
        uncertainty = np.sqrt(
            sig_k_rel[0] * sig_k_rel[0] + sig_k_rel[1] * sig_k_rel[1]
        )  # sqrt ( sig_k0^2/k0^2 + sig_k1^2/k1^2 ) = sqrt (sig_k0_rel^2 + sig_k1_rel^2)
        mean_delta_rho = fraction_to_pcm * np.average(pcm_diff)
        uncertainty_in_mean_delta_rho = (
            fraction_to_pcm * np.linalg.norm(uncertainty) / len(pcm_diff)
        )
        if report_average:
            print(
                f"For the comparison of {rep_0} and {rep_1} at {power}% power, "
                f"the average reactivity difference is {mean_delta_rho} +/- "
                f"{2*uncertainty_in_mean_delta_rho} pcm (2 sigma)"
            )
        return (
            pcm_diff * fraction_to_pcm,
            uncertainty * fraction_to_pcm,
            mean_delta_rho,
            uncertainty_in_mean_delta_rho,
        )  # return in units of pcm
    else:
        # if compute_pcm_diff is false, compute the ratio and the corresponding uncertainty in the ratio
        ratio = k[0] / k[1]
        uncertainty = ratio * np.sqrt(
            (sig_k_rel[0] * sig_k_rel[0] + sig_k_rel[1] * sig_k_rel[1])
        )  # r sqrt( (sig_k0_rel^2 + sig_k1_rel^2) )
        mean_ratio = np.average(ratio)
        uncertainty_in_mean_ratio = np.linalg.norm(uncertainty) / len(ratio)
        if report_average:
            print(
                f"For the comparison of {rep_0} and {rep_1} at {power}% power, "
                f"the average eigenvalue ratio is {mean_ratio} +/- "
                f"{2*uncertainty_in_mean_ratio} (2 sigma)"
            )
        return (
            ratio,
            uncertainty,
            mean_ratio,
            uncertainty_in_mean_ratio,
        )


def retrieve_total_atoms(nuc, base_path, rep, power, timestep_units="d"):
    """
    sums the total number of atoms of a nuclide in a given simulation
    Parameters
    _________
    nuc: nuclide, str
    base_path: path to the directory containing fuel_representation directories
    rep: fuel representation of interest, str
    power: simulation power, str
    timestep_units: the units of the timesteps to be passed to openmc, str, default "d"

    Returns
    _______
    total_atoms: the total atoms in the reactor for a nuclide/fuel rep/power combination
    """
    results = openmc.deplete.Results(
        filename=f"{base_path}/{rep}/{power}/depletion_results.h5"
    )
    materials = openmc.Materials.from_xml(f"{base_path}/{rep}/{power}/materials.xml")
    times = results.get_times(time_units="d")
    # list to store OpenMC fuel material IDs ordered by material index
    depletable_fuel_mat_ids = populate_depletable_fuel_IDs_list(materials)
    total_atoms = np.zeros(len(times))
    for idx, mat in enumerate(depletable_fuel_mat_ids):
        _, atoms = results.get_atoms(
            mat=mat,
            nuc=nuc,
            nuc_units="atoms",
            time_units=timestep_units,
        )
        total_atoms += atoms
    return total_atoms


def plot_total_atoms_isotope_comparison(
    nuc, burnups, base_path, rep_0, rep_1, power, fig_base, timestep_units="d"
):
    """
    plots the total atoms in the reactor for two fuel representations as a function of burnup

    Parameters
    _________
    nuc: nuclide, str
    burnups: the burnups corresponding to each step in the depletion simulation
    base_path: path to the directory containing fuel_representation directories
    rep0: first fuel representation of interest, str
    rep0: second fuel representation of interest, str
    power: simulation power, str
    fig_base: figure file name base to save, appends png, str
    timestep_units: the units of the timesteps to be passed to openmc, str, default "d"
    """
    rep_0_total_atoms = retrieve_total_atoms(
        nuc, base_path, rep_0, power, timestep_units
    )
    rep_1_total_atoms = retrieve_total_atoms(
        nuc, base_path, rep_1, power, timestep_units
    )
    plt.plot(burnups, rep_0_total_atoms, label=rep_0)
    plt.plot(burnups, rep_1_total_atoms, label=rep_1)
    plt.grid("both")
    plt.legend()
    plt.xticks(np.linspace(0, 48, 25))
    plt.autoscale(axis="y")
    plt.xlabel("Burnup [GWd/tonne-U]")
    plt.ylabel(f"{nuc} atoms")
    plt.title(f"Comparison of {nuc} Atoms at {power}% Power")
    plt.savefig(f"{fig_base}.png")
    plt.clf()


def plot_total_atoms_isotope_ratio_comparison(
    nuc, burnups, base_path, rep_0, rep_1, power, fig_base, timestep_units="d"
):
    """
    plots the ratio of total atoms in the reactor for two fuel representations as a function of burnup for a given power

    Parameters
    _________
    nuc: nuclide, str
    burnups: the burnups corresponding to each step in the depletion simulation
    base_path: path to the directory containing fuel_representation directories
    rep0: first fuel representation of interest, str
    rep0: second fuel representation of interest, str
    power: simulation power, str
    fig_base: figure file name base to save, appends png, str
    timestep_units: the units of the timesteps to be passed to openmc, str, default "d"
    """
    rep_0_total_atoms = retrieve_total_atoms(
        nuc, base_path, rep_0, power, timestep_units
    )
    rep_1_total_atoms = retrieve_total_atoms(
        nuc, base_path, rep_1, power, timestep_units
    )
    ratio = np.divide(rep_0_total_atoms, rep_1_total_atoms)[1:]
    plt.plot(burnups[1:], ratio, "go")
    plt.grid()
    plt.xticks(np.linspace(0, 48, 25))
    plt.yticks(np.linspace(0.8, 1.1, 4))
    plt.xlabel("Burnup [GWd/tonne-U]")
    plt.ylabel(f"Ratio of {nuc} atoms")
    plt.title(f"Comparison of {nuc} Atoms ( {rep_0} to {rep_1}) at {power}% Power")
    plt.savefig(f"{fig_base}.png")
    plt.clf()


def plot_total_atoms_isotope_ratio_comparison_all_powers(
    nuc,
    burnups,
    base_path,
    rep_0,
    rep_1,
    powers,
    yticks,
    fig_base,
    timestep_units="d",
):
    """
    plots the ratio of total atoms in the reactor for two fuel representations as a function of burnup for the powers passed on one plot

    Parameters
    _________
    nuc: nuclide, str
    burnups: the burnups corresponding to each step in the depletion simulation
    base_path: path to the directory containing fuel_representation directories
    rep0: first fuel representation of interest, str
    rep0: second fuel representation of interest, str
    powers: list of simulation powers, iterable of str
    fig_base: figure file name base to save, appends png, str
    timestep_units: the units of the timesteps to be passed to openmc, str, default "d"
    """
    for power in powers:
        rep_0_total_atoms = retrieve_total_atoms(
            nuc, base_path, rep_0, power, timestep_units
        )
        rep_1_total_atoms = retrieve_total_atoms(
            nuc, base_path, rep_1, power, timestep_units
        )
        ratio = np.divide(rep_0_total_atoms, rep_1_total_atoms)[1:]
        plt.plot(burnups[1:], ratio, "o", label=power)
    plt.grid()
    plt.xticks(np.linspace(0, 48, 25))
    plt.yticks(yticks)
    plt.legend(ncols=3)
    plt.xlabel("Burnup [GWd/tonne-U]")
    plt.ylabel(f"Ratio of {nuc} atoms")
    plt.title(f"Comparison of {nuc} Atoms ({rep_0} to {rep_1})")
    plt.savefig(f"{fig_base}.png")
    plt.clf()


def populate_depletable_fuel_IDs_list(materials):
    """
    find's all the depletable fuel IDs for a given material object
    Parameters
    _________
    materials : openmc.Materials object

    Returns
    _______
    list of material IDs for fuel
    """
    depletable_fuel_mat_ids = []  # list to store OpenMC material IDs
    for mat in materials:
        if mat.depletable and mat.name != "poison particle":
            depletable_fuel_mat_ids.append(str(mat.id))
    return depletable_fuel_mat_ids


def plot_eigenvalue_comparison(x, y, xticks, yticks, yerr, title, label):
    """
    plots using matplotlib.pyplot.errorbar to compare the delta rho between
    """
    plt.errorbar(
        x, y, fmt=".", yerr=yerr, elinewidth=1, capsize=2, capthick=1, label=label
    )
    plt.xticks(xticks)
    plt.yticks(yticks)
    plt.title(title)
    plt.grid()
    plt.legend()
    plt.xlabel("Burnup [GWd/tonne-U]")
    plt.ylabel(r"$\Delta \rho$ [pcm]")
    plt.tight_layout()


def write_average_data_csv(save_file, average_data):
    """
    utility function to save data in a structured array using numpy's csv writing capability
    Parameters
    _________
    save_file: the filename to save
    average_data: a structured array to be saved. expects the data to be as follows
        case_a (str), case_b (str), power (str), average delta_rho (float), uncertainty in average delta_rho
    """
    header_titles = average_data.dtype.names
    np.savetxt(
        save_file,
        average_data,
        header=",".join(header_titles),
        delimiter=",",
        fmt="%s,%s,%d,%.6e,%.6e",
    )


def main(base_path, full_power, idx, save_averages=None):
    # plotting convenience
    plt.rcParams["font.family"] = "serif"
    plt.rcParams["font.serif"] = "Ubuntu"
    plt.rcParams["xtick.labelsize"] = 8
    plt.rcParams["ytick.labelsize"] = 8
    plt.rcParams["lines.markersize"] = 4

    powers = ["100", "50", "10"]

    ###############################################################################
    # RUNTIME COMPARISONS
    ###############################################################################
    runtime_dict = {
        "explicit": {"100": 442.3, "50": 453.9, "10": 443.6},
        "full_homog": {"100": 34.6, "50": 35.1, "10": 35.3},
        "two_layer": {"100": 434.8, "50": 442.2, "10": 431.5},
        "kernel_only": {"100": 442.0, "50": 431.7, "10": 433.4},
    }  # times in hours
    runtime_df = pd.DataFrame.from_dict(runtime_dict, orient="index")
    ax = runtime_df.plot.bar(rot=0, width=0.95)
    for p in ax.patches:
        ax.annotate(
            f"{p.get_height()}",
            (p.get_x() + 0.5 * p.get_width(), p.get_height()),
            ha="center",
            va="center",
            xytext=(0, 5),
            textcoords=" offset points",
        )
    plt.ylabel("Simulation Runtime [h]")
    plt.legend(ncols=3, bbox_to_anchor=(1.0, 1.1))
    plt.tight_layout()
    plt.savefig("runtime.png")
    plt.clf()

    # compute full power burnups from explicit case, but all 3 cases should give the same
    burnups, _ = compute_burnups(f"{base_path}/explicit/100", full_power)

    ###############################################################################
    # EIGENVALUE COMPARISONS
    ###############################################################################
    cases_list = [
        ("explicit", "full_homog"),
        ("explicit", "kernel_only"),
        ("explicit", "two_layer"),
        ("kernel_only", "two_layer"),
    ]

    titles = {
        "explicit": "Explicit",
        "kernel_only": "Kernel Only",
        "two_layer": "Two Layer",
        "full_homog": "Homogenized",
    }

    average_data = np.zeros(
        len(cases_list) * 3,
        dtype=[
            ("case_a", "U16"),
            ("case_b", "U16"),
            ("power", "f4"),
            ("delta_rho", "f4"),
            ("sigma_delta_rho", "f4"),
        ],
    )
    ad_idx = 0
    for case_a, case_b in cases_list:
        yticks = np.linspace(1200, 2400, 13)
        if "full_homog" not in (case_a, case_b):
            yticks = np.linspace(-300, 300, 7)
        title_str = f"{titles[case_a]} $-$ {titles[case_b]}"
        file_base = f"{case_a}_minus_{case_b}"
        for power in powers:
            diff, uncertainty, mean_diff, mean_uncertainty = compare_eigenvalues(
                base_path, case_a, case_b, power
            )
            # note we plot the 2-sigma uncertainties but save the 1-sigma values
            plot_eigenvalue_comparison(
                burnups,
                diff,
                xticks=np.linspace(0, 48, 25),
                yticks=yticks,
                yerr=2 * uncertainty,
                title=r"Reactivity Difference (" + title_str + r") vs Burnup",
                label=f"{power}% power (" + r"2$\sigma$" + ")",
            )
            average_data[ad_idx]["case_a"] = case_a
            average_data[ad_idx]["case_b"] = case_b
            average_data[ad_idx]["power"] = power
            average_data[ad_idx]["delta_rho"] = mean_diff
            average_data[ad_idx]["sigma_delta_rho"] = mean_uncertainty
            ad_idx += 1
        plt.legend(fontsize=7)
        plt.tight_layout()
        plt.savefig(file_base + ".png")
        plt.clf()

    if save_averages is not None:
        write_average_data_csv(save_averages, average_data)

    ###############################################################################
    # ISOTOPE PLOTS
    ###############################################################################
    reactor_physics_isotopes = ["U235", "U238", "Pu239", "Pu240", "Pu241"]
    poisons = ["Gd157", "Gd155", "Xe135", "Sm149"]
    nuclide_list = list(set(reactor_physics_isotopes + poisons))

    for power in powers:
        for nuc in nuclide_list:
            plot_total_atoms_isotope_comparison(
                nuc,
                burnups,
                base_path,
                "explicit",
                "full_homog",
                power,
                f"exp_to_homog_{nuc}_comparison_{power}",
            )

    interesting_isotopes = [
        "Pu239",
        "Pu240",
        "Pu241",
        "Gd157",
        "Gd155",
        "Xe135",
        "Sm149",
    ]
    for power in powers:
        for interesting_isotope in interesting_isotopes:
            plot_total_atoms_isotope_ratio_comparison(
                interesting_isotope,
                burnups,
                base_path,
                "explicit",
                "full_homog",
                power,
                f"exp_to_homog_{interesting_isotope}_ratios_{power}",
            )

    for interesting_isotope in interesting_isotopes:
        if "Gd" in interesting_isotope:
            yticks = np.linspace(0.8, 1.0, 3)
        else:
            yticks = np.linspace(0.9, 1.0, 3)
        plot_total_atoms_isotope_ratio_comparison_all_powers(
            interesting_isotope,
            burnups,
            base_path,
            "explicit",
            "full_homog",
            powers,
            yticks,
            f"exp_to_homog_{interesting_isotope}_ratios",
        )

    for interesting_isotope in interesting_isotopes:
        plot_total_atoms_isotope_ratio_comparison_all_powers(
            interesting_isotope,
            burnups,
            base_path,
            "two_layer",
            "kernel_only",
            powers,
            np.linspace(0.9, 1.1, 3),
            f"two_to_kern_{interesting_isotope}_ratios",
        )


def parse_args():
    ap = ArgumentParser()
    ap.add_argument(
        "-b",
        "--base_path",
        dest="base_path",
        type=str,
        help="the path to the directory that houses all fuel representations",
    )
    ap.add_argument(
        "-p",
        "--full_power",
        dest="full_power",
        type=float,
        default=225000,
        help="the full power in [W]",
    )
    ap.add_argument(
        "-i",
        "--idx",
        dest="idx",
        type=int,
        default=None,
        help="the index corresponding to the specific compact for visualization, if desired",
    )
    ap.add_argument(
        "-s",
        "--save_averages",
        dest="save_averages",
        type=str,
        default=None,
        help="Filename for CSV list of averages",
    )
    return ap.parse_args()


if __name__ == "__main__":
    args = parse_args()
    main(args.base_path, args.full_power, args.idx, args.save_averages)
