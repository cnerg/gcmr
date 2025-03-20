import openmc
import openmc.deplete
from collections import defaultdict
import matplotlib.pyplot as plt
import numpy as np
from argparse import ArgumentParser
from plot_isotope_distributions import *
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
    computes the burnups for a given simulation time steps

    results_path: path to the directory holding the depletion_results.h5 and the materials.xml
    power: the simulation power used for each step (assumes constant power simulation)
    """
    results = openmc.deplete.Results(filename=f"{results_path}/depletion_results.h5")
    materials = openmc.Materials.from_xml(f"{results_path}/materials.xml")
    times = results.get_times(
        time_units="d"
    )  # physical time (starts at t=0), use days for GWd/tonne-U
    # list to store OpenMC fuel material IDs ordered by material index
    depletable_fuel_mat_ids = []
    for mat in materials:
        if mat.depletable and mat.name != "poison particle":
            depletable_fuel_mat_ids.append(str(mat.id))

    # compute burnup at each time step
    amu_to_kg = 1.6605390666e-27  # kg per amu
    amu = {235: 235.0439299, 238: 238.05078826}  # amu of U235,  amu of U238
    # dictionary of kg per atom for fuel isotopes
    kg_per_atom = {mass: amu * amu_to_kg for mass, amu in amu.items()}

    initial_mass_U235 = compute_initial_mass_isotope(
        results, depletable_fuel_mat_ids, "U235", kg_per_atom[235]
    )
    initial_mass_U238 = compute_initial_mass_isotope(
        results, depletable_fuel_mat_ids, "U238", kg_per_atom[238]
    )
    initial_mass_U = initial_mass_U235 + initial_mass_U238  # in tonne
    burnups = times * power / initial_mass_U * 1e-9
    return burnups, len(depletable_fuel_mat_ids)


def compare_eigenvalues(
    base_path, rep_1, rep_2, power, compute_pcm_diff=True, report_average=True
):
    """ "
    compares two simulation of eigenvalues either by the reactivity difference in pcm or a ratio between the two

    base_path: path to the directory containing both simulations
    rep_1: the name of the directory for simulation 1
    rep_2: the name of the directory for simulation 2
    power: the power for the desired comparisonc
    compute_pcm diff: True if the difference is desired and False if the ratio is instead desired, default True
    report_average: printing utility, which is True by default. False for no printing
    """
    eig_data_dict = {}
    reps = [rep_1, rep_2]
    for rep in reps:
        results = openmc.deplete.Results(
            filename=f"{base_path}/{rep}/{power}/depletion_results.h5"
        )
        _, eigs = results.get_keff(time_units="d")
        k, sig_k_rel = eigs[:, 0], eigs[:, 1]
        eig_data_dict[rep] = (
            k,
            (k - 1) / k,
            k * sig_k_rel,
        )  # tuple of results for k, rho, and uncertainty in k
    if compute_pcm_diff:
        pcm_diff = eig_data_dict[rep_1][1] - eig_data_dict[rep_2][1]  # delta rho
        uncertainty = np.sqrt(
            (eig_data_dict[rep_1][2] * eig_data_dict[rep_1][2])
            / (eig_data_dict[rep_1][0] * eig_data_dict[rep_1][0])
            + (eig_data_dict[rep_2][2] * eig_data_dict[rep_2][2])
            / (eig_data_dict[rep_2][0] * eig_data_dict[rep_2][0])
        )  # sqrt ( sig_k_1^2/k_1^2 + sig_k_2^2/k_2^2 )
        if report_average:
            mean_delta_rho = 100000 * np.average(pcm_diff)
            uncertainty_in_mean_delta_rho = (
                100000
                * np.sqrt(np.sum(np.multiply(uncertainty, uncertainty)))
                / len(pcm_diff)
            )
            print(
                f"For the comparison of {rep_1} and {rep_2} at {power}% power, "
                f"the average reactivity difference is {mean_delta_rho} +/- "
                f"{2*uncertainty_in_mean_delta_rho} pcm (2 sigma)"
            )
        return pcm_diff * 100000, uncertainty * 100000  # return in units of pcm
    else:
        # if compute_pcm_diff is false, compute the ratio and the corresponding uncertainty in the ratio
        ratio = eig_data_dict[rep_1][0] / eig_data_dict[rep_2][0]
        uncertainty = np.sqrt(
            (
                eig_data_dict[rep_1][2] * eig_data_dict[rep_1][2]
                + (ratio * ratio * eig_data_dict[rep_2][2] * eig_data_dict[rep_2][2])
            )
            / (eig_data_dict[rep_2][0] * eig_data_dict[rep_2][0])
        )  # sqrt( ( sig_k_1^2 +  r^2 * sig_k_2^2 ) / k_2^2 ) )

        return ratio, uncertainty


# this function builds a dictionary containing ratios for all the isotopes in a nuclide_list between rep_1 and rep_2 either for the whole system or for one particular compact as a function of burnup
def build_isotope_ratio_dict(base_path, rep_1, rep_2, powers, nuclide_list, idx):
    """
    builds a doubly-nested dictionary to store isotopic information comparing two fuel comapcts between the two fuel representations

    outer key: power
    middle key: idx (which compact in the system is the comparison for)
    inner key: nuc (which nuclide)

    value: tuple ( burnups  [numpy array],
                  ratios    [numpy array],
                  ref_atoms [numpy array])

    base_path: path to the directory containing both simulations
    rep_1: the name of the directory for simulation 1
    rep_2: the name of the directory for simulation 2
    powers: list of simulation powers to collect data for
    nuclide_list: list of nuclides to collect data for
    idx: the idx corresponding to the fuel compact of interest for the data
    """
    # base_path is the root path. powers are organized like: base_path/rep/power
    # nuclide list is the set of nuclides to put in the ratio dictionary
    isotope_ratio_dict = {
        "100": defaultdict(dict),
        "50": defaultdict(dict),
        "10": defaultdict(dict),
    }
    # outermost key is simulation string, each maps to a dictinary of dictionaries
    # the outer dictionary is keyed by the idx corresponding to the Material ID in the model)
    # once a power and OpenMC Material are specified, the final key is nuclide
    # at this point, it maps to a tuple:
    # ( numpy array of burnup steps,
    #   numpy array of the ratios between rep_1 and rep_2 that correspond to each burnup,
    #   string to store which ratio this data is for,
    #   atoms of the reference case only (rep_1))
    ratio_string = f"ratio_{rep_1}_to_{rep_2}"
    # compute burnups from full power explicit (225000 W). it shares the same burnups as all cases by design
    burnups, _ = compute_burnups(
        "/home/lgross/gcmr_playground/depletion/explicit_8/100", 225000
    )
    for power in powers:
        results_1 = openmc.deplete.Results(
            filename=f"{base_path}/{rep_1}/{power}/depletion_results.h5"
        )
        results_2 = openmc.deplete.Results(
            filename=f"{base_path}/{rep_2}/{power}/depletion_results.h5"
        )
        # get depletable material IDs
        materials_1 = openmc.Materials.from_xml(
            f"{base_path}/{rep_1}/{power}/materials.xml"
        )
        depletable_fuel_mat_ids_1 = []  # list to store OpenMC material IDs
        for mat in materials_1:
            if mat.depletable and mat.name != "poison particle":
                depletable_fuel_mat_ids_1.append(str(mat.id))
        materials_2 = openmc.Materials.from_xml(
            f"{base_path}/{rep_2}/{power}/materials.xml"
        )
        depletable_fuel_mat_ids_2 = []  # list to store OpenMC material IDs
        for mat in materials_2:
            if mat.depletable and mat.name != "poison particle":
                depletable_fuel_mat_ids_2.append(str(mat.id))
        if len(depletable_fuel_mat_ids_1) != len(depletable_fuel_mat_ids_2):
            raise AssertionError(
                f"The number of depletable materials is not the same between the two systems. "
                f"{rep_1} has {len(depletable_fuel_mat_ids_1)} depletable materials and "
                f"{rep_2} has {len(depletable_fuel_mat_ids_2)}."
            )
        for nuc in nuclide_list:
            _, atoms_1 = results_1.get_atoms(
                mat=depletable_fuel_mat_ids_1[idx],
                nuc=nuc,
                nuc_units="atoms",
                time_units="d",
            )
            _, atoms_2 = results_2.get_atoms(
                mat=depletable_fuel_mat_ids_2[idx],
                nuc=nuc,
                nuc_units="atoms",
                time_units="d",
            )
            # store the burnups that correspond with each ratio
            # store ratio_string for verification
            # store the reference case (rep_1) atoms
            isotope_ratio_dict[power][idx][nuc] = (
                burnups,
                np.divide(atoms_2, atoms_1),
                atoms_1,
            )  # computed to expected, denotes ref atoms as expected
    return isotope_ratio_dict, ratio_string


def build_system_wide_isotope_ratio_dict(base_path, rep_1, rep_2, powers, nuclide_list):
    """
    builds a nested dictionary to store isotopic information all fuel comapcts in the system between the two fuel representations

    outer key: power
    inner key: nuc (which nuclide)

    value: tuple ( burnups  [numpy array],
                  ratios    [numpy array],
                  ref_atoms [numpy array])

    base_path: path to the directory containing both simulations
    rep_1: the name of the directory for simulation 1
    rep_2: the name of the directory for simulation 2
    powers: list of simulation powers to collect data for
    nuclide_list: list of nuclides to collect data for
    """
    system_wide_isotope_ratio_dict = defaultdict(dict)
    # outermost key is simulation string, each maps to a dictinary of dictionaries
    # once a power and OpenMC Material are specified, the final key is nuclide
    # at this point, it maps to a tuple:
    # ( numpy array of burnup steps,
    #   numpy array of the ratios between rep_1 and rep_2 that correspond to each burnup,
    #   string to store which ratio this data is for,
    #   atoms of the reference case only (rep_1))
    ratio_string = f"ratio_{rep_1}_to_{rep_2}_sys_wide"
    # compute burnups from full power explicit (225000 W). it shares the same burnups as all cases by design
    burnups, num_depl_fuel_mats = compute_burnups(
        "/home/lgross/gcmr_playground/depletion/explicit_8/100", 225000
    )
    for power in powers:
        results_1 = openmc.deplete.Results(
            filename=f"{base_path}/{rep_1}/{power}/depletion_results.h5"
        )
        results_2 = openmc.deplete.Results(
            filename=f"{base_path}/{rep_2}/{power}/depletion_results.h5"
        )
        # get depletable material IDs
        materials_1 = openmc.Materials.from_xml(
            f"{base_path}/{rep_1}/{power}/materials.xml"
        )
        depletable_fuel_mat_ids_1 = []  # list to store OpenMC material IDs
        for mat in materials_1:
            if mat.depletable and mat.name != "poison particle":
                depletable_fuel_mat_ids_1.append(str(mat.id))
        materials_2 = openmc.Materials.from_xml(
            f"{base_path}/{rep_2}/{power}/materials.xml"
        )
        depletable_fuel_mat_ids_2 = []  # list to store OpenMC material IDs
        for mat in materials_2:
            if mat.depletable and mat.name != "poison particle":
                depletable_fuel_mat_ids_2.append(str(mat.id))
        if len(depletable_fuel_mat_ids_1) != len(depletable_fuel_mat_ids_2):
            raise AssertionError(
                f"The number of depletable materials is not the same between the two systems. "
                f"{rep_1} has {len(depletable_fuel_mat_ids_1)}: depletable materials and "
                f"{rep_2} has {len(depletable_fuel_mat_ids_2)}."
            )
        # user wants ratios for all fuel compacts
        for nuc in nuclide_list:
            nuc_ratios_list = []
            nuc_refs_list = []
            burnup_list = []
            for idx in range(num_depl_fuel_mats):
                _, atoms_1 = results_1.get_atoms(
                    mat=depletable_fuel_mat_ids_1[idx],
                    nuc=nuc,
                    nuc_units="atoms",
                    time_units="d",
                )
                _, atoms_2 = results_2.get_atoms(
                    mat=depletable_fuel_mat_ids_2[idx],
                    nuc=nuc,
                    nuc_units="atoms",
                    time_units="d",
                )
                nuc_ratios_list.append(
                    np.divide(atoms_2, atoms_1)
                )  # computed to expected ratio, denotes ref atoms as expected
                nuc_refs_list.append(atoms_1)
                burnup_list.append(burnups)
            # concatenate into single array
            nuc_ratios = np.concatenate(nuc_ratios_list, axis=0)
            nuc_refs = np.concatenate(nuc_refs_list, axis=0)
            burnups = np.concatenate(burnup_list, axis=0)
            # store the burnups that correspond with each ratio
            # store ratio_string for verification
            # store the reference case (rep_1) atoms
            system_wide_isotope_ratio_dict[power][nuc] = (burnups, nuc_ratios, nuc_refs)

    return system_wide_isotope_ratio_dict, ratio_string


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


def main(base_path, full_power, idx):
    ###############################################################################
    #  list of nuclides
    ###############################################################################
    # fmt:off
    actinides          = ["U235", "U236", "U238", "U239", "Np236", "Np237", "Np238", "Np239",
                          "Pu238", "Pu239", "Pu240", "Pu241", "Pu242", "Am241", "Am243", "Cm244"]
    fission_products   = ["Kr83", "Tc99", "Ru101", "Rh103", "Rh105", "I135", "Xe131",
                          "Xe133", "Xe135", "Cs133", "Cs135", "Pr143", "Nd143", "Nd145",
                          "Pm147", "Pm148_m1", "Pm149", "Pm151", "Sm149", "Sm150", "Sm151",
                          "Sm152", "Sm153", "Eu153", "Eu155", "Gd157"]
    short_lived_waste  = ["Sr89", "Zr95", "Nb95", "Ru106", "Rh106", "I131", "Ba140", "Ce141", "Ce144", "Pr144", "Pm147" ]
    medium_lived_waste = ["Kr85", "Sr90", "Cs137", "Sm151", "Eu155"] # omit "Cd113_m", "Sn121_m" since it isn't in the chain
    long_lived_waste   = ["Zr93", "Tc99", "Pd107", "I129", "Cs135"] # omit "Se79", "Sn126" since it isn't in the chain
    reactor_physics_isotopes = ["U235", "U238", "Pu239", "Pu240", "Pu241"]

    nuclide_list = list(set(actinides + fission_products + short_lived_waste + medium_lived_waste + long_lived_waste))

    # plotting convenience
    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = 'Ubuntu'
    plt.rcParams['xtick.labelsize'] = 8
    plt.rcParams['ytick.labelsize'] = 8
    plt.rcParams['lines.markersize'] = 4

    powers = ["100", "50", "10"]

    # compute full power burnups from explicit case, but all 3 cases should give the same
    burnups, _ = compute_burnups(f"{base_path}/explicit_8/100", full_power)

    ###############################################################################
    # ISOTOPIC COMPARISONS
    ###############################################################################
    if idx is None:
        idx = 54 # this corresponds to the inner most ring, compact 1 of layer 4 3*18 + 1 - 1 = 54
    unified_histogram_bins = np.linspace(0.9,1.1,21)
    # build isotope ratio dictionaries
    e2k_isotope_ratio_dict, _  = build_isotope_ratio_dict(base_path=base_path, rep_1="explicit_8", rep_2="pack_kernel_only", powers=powers, nuclide_list=nuclide_list, idx=idx)

    ###############################################################################
    # EIGENVALUE COMPARISONS
    ###############################################################################
    # compare EXPLICIT to HOMOGENIZED
    for power in powers:
        explicit_minus_homog, uncertainty_e_minus_h = compare_eigenvalues(base_path, "explicit_8", "homogenized", power)
        plot_eigenvalue_comparison(burnups, explicit_minus_homog, xticks=np.linspace(0, 30, 16), yticks=np.linspace(800, 2400, 9), yerr=2*uncertainty_e_minus_h, title=r"Difference in $k_{inf}$ (Explicit $-$ Homogenized ) vs Burnup", label=f"{power}% power")
    plt.savefig("explicit_minus_homog.png")
    plt.clf()

    # compare KERNEL ONLY to HOMOGENIZED
    for power in powers:
        kern_minus_homog, uncertainty_k_minus_h = compare_eigenvalues(base_path, "pack_kernel_only", "homogenized", power)
        plot_eigenvalue_comparison(burnups, kern_minus_homog, xticks=np.linspace(0, 30, 16), yticks=np.linspace(1000, 2400, 8), yerr=2*uncertainty_k_minus_h, title=r"Difference in $k_{inf}$ (Kernel Only $-$ Homogenized ) vs Burnup", label=f"{power}% power")
    plt.savefig("kern_minus_homog.png")
    plt.clf()

    # compare EXPLICIT to KERNEL ONLY
    for power in powers:
        explicit_minus_kern, uncertainty_e_minus_k = compare_eigenvalues(base_path, "explicit_8", "pack_kernel_only", power)
        plot_eigenvalue_comparison(burnups, explicit_minus_kern, xticks=np.linspace(0, 30, 16), yticks=np.linspace(600, -800, 8), yerr=2*uncertainty_e_minus_k, title=r"Difference in $k_{inf}$ (Explicit $-$ Kernel Only ) vs Burnup ", label=f"{power}% power")
    plt.savefig("explicit_minus_kern.png")
    plt.clf()
    # fmt:on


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
    return ap.parse_args()


if __name__ == "__main__":
    args = parse_args()
    main(args.base_path, args.full_power, args.idx)
