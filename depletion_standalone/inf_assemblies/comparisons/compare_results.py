import openmc
import openmc.deplete
from collections import defaultdict
import matplotlib.pyplot as plt
import numpy as np
from argparse import ArgumentParser
from plot_isotope_distributions import *
import warnings

warnings.filterwarnings("ignore")


def compute_burnups(results_path, power):
    """
    computes the burnups for a given simulation time steps

    results_path: path to the directory holding the depletion_results.h5 and the materials.xml
    power: the simulation power used for each step (assumes constant power simulation)
    """
    results = openmc.deplete.Results(filename=f"{results_path}/depletion_results.h5")
    materials = openmc.Materials.from_xml(f"{results_path}/materials.xml")
    depletable_fuel_mat_ids = (
        []
    )  # list to store OpenMC fuel material IDs ordered by material index
    for mat in materials:
        if mat.depletable and mat.name != "poison particle":
            depletable_fuel_mat_ids.append(str(mat.id))
    num_depl_fuel_mats = len(depletable_fuel_mat_ids)

    # compute burnup at each time step
    amu_to_kg = 1.6605390666e-27  # kg per amu
    amu_235 = 235.0439299  # amu of U235
    kg_per_atom_U235 = (
        amu_235 * amu_to_kg
    )  # kg per U235 atom, use to convert atoms to mass
    amu_238 = 238.05078826  # amu of U238
    kg_per_atom_U238 = (
        amu_238 * amu_to_kg
    )  # kg per U238 atom, use to convert atoms to mass
    kg_per_tonne = 1000  # amount of kg in one metric tonne
    masses_235 = np.zeros(num_depl_fuel_mats)
    masses_238 = np.zeros(num_depl_fuel_mats)
    # sum all mass at first time step of U235
    for idx in range(num_depl_fuel_mats):
        times, atoms_U235 = results.get_atoms(
            mat=depletable_fuel_mat_ids[idx],
            nuc="U235",
            nuc_units="atoms",
            time_units="d",
        )
        masses_235[idx] = (
            kg_per_atom_U235 * atoms_U235[0] / kg_per_tonne
        )  # get initial mass in tonne of U235 for each material containig U235 in the reactor
    initial_mass_U235 = sum(masses_235)
    # sum all mass at first time step of U238
    for idx in range(num_depl_fuel_mats):
        times, atoms_U238 = results.get_atoms(
            mat=depletable_fuel_mat_ids[idx],
            nuc="U238",
            nuc_units="atoms",
            time_units="d",
        )
        masses_238[idx] = (
            kg_per_atom_U238 * atoms_U238[0] / kg_per_tonne
        )  # get initial mass in tonne of U235 for each material containig U235 in the reactor
    initial_mass_U238 = sum(masses_238)
    initial_mass_U = initial_mass_U235 + initial_mass_U238
    burnups = np.zeros(len(times))
    for step in range(len(times)):
        t = times[step]
        burnups[step] = t * power / initial_mass_U * 1e-9  # GWd/tonne-U
    return (
        burnups,
        num_depl_fuel_mats,
    )


def compare_eigenvalues(
    base_path, rep_1, rep_2, sim_power, compute_pcm_diff=True, report_average=True
):
    """ "
    compares two simulation of eigenvalues either by the reactivity difference in pcm or a ratio between the two

    base_path: path to the directory containing both simulations
    rep_1: the name of the directory for simulation 1
    rep_2: the name of the directory for simulation 2
    sim_power: the power for the desired comparison
    compute_pcm diff: True if the difference is desired and False if the ratio is instead desired, default True
    report_average: printing utility, which is True by default. False for no printing
    """
    results_1 = openmc.deplete.Results(
        filename=f"{base_path}/{rep_1}/{sim_power}/depletion_results.h5"
    )
    results_2 = openmc.deplete.Results(
        filename=f"{base_path}/{rep_2}/{sim_power}/depletion_results.h5"
    )
    _, eigs_1 = results_1.get_keff(time_units="d")
    _, eigs_2 = results_2.get_keff(time_units="d")
    # shorthand for clarity of reading
    # eigenvalues (grab all the rows of the first column)
    k_1 = eigs_1[:, 0]
    rho_1 = np.divide(k_1 - 1, k_1)
    k_2 = eigs_2[:, 0]
    rho_2 = np.divide(k_2 - 1, k_2)
    # uncertainty in eigenvalues (grab all the rows of the second column)
    sig_k_1_rel = eigs_1[:, 1]
    sig_k_2_rel = eigs_2[:, 1]
    sig_k_1 = np.multiply(k_1, sig_k_1_rel)
    sig_k_2 = np.multiply(k_2, sig_k_2_rel)
    if compute_pcm_diff:
        pcm_diff = rho_1 - rho_2  # compute delta rho
        uncertainty = np.sqrt(
            np.divide(np.multiply(sig_k_1, sig_k_1), np.multiply(k_1, k_1))
            + np.divide(np.multiply(sig_k_2, sig_k_2), np.multiply(k_2, k_2))
        )
        if report_average:
            mean_delta_rho = 100000 * np.sum(pcm_diff) / len(pcm_diff)
            uncertainty_in_mean_delta_rho = (
                100000
                * np.sqrt(np.sum(np.multiply(uncertainty, uncertainty)))
                / len(pcm_diff)
            )
            print(
                f"For the comparison of {rep_1} and {rep_2} at {sim_power}% power, the average reactivity difference is {mean_delta_rho} +/- {2*uncertainty_in_mean_delta_rho} pcm (2 sigma)"
            )
        return pcm_diff * 100000, uncertainty * 100000  # return in units of pcm
    else:
        # if compute_pcm_diff is false, compute the ratio and the corresponding uncertainty in the ratio
        ratio = np.divide(k_1, k_2)
        uncertainty = np.sqrt(
            np.divide(
                np.multiply(sig_k_1, sig_k_1)
                + np.multiply(np.multiply(ratio, ratio), np.multiply(sig_k_2, sig_k_2)),
                np.multiply(k_2, k_2),
            )
        )
        return ratio, uncertainty


# this function builds a dictionary containing ratios for all the isotopes in a nuclide_list between rep_1 and rep_2 either for the whole system or for one particular compact as a function of burnup
def build_isotope_ratio_dict(base_path, rep_1, rep_2, sims, nuclide_list, idx):
    """
    builds a doubly-nested dictionary to store isotopic information comparing two fuel comapcts between the two fuel representations

    outer key: sim (which simulation power)
    middle key: idx (which compact in the system is the comparison for)
    inner key: nuc (which nuclide)

    value: tuple ( burnups  [numpy array]
                  ratios    [numpy array],
                  ref_atoms [numpy array])

    base_path: path to the directory containing both simulations
    rep_1: the name of the directory for simulation 1
    rep_2: the name of the directory for simulation 2
    sims: list of simulation powers to collect data for
    nuclide_list: list of nuclides to collect data for
    idx: the idx corresponding to the fuel compact of interest for the data
    """
    # base_path is the root path. sims are organized like: base_path/rep/sim
    # nuclide list is the set of nuclides to put in the ratio dictionary
    isotope_ratio_dict = {
        "100": defaultdict(dict),
        "50": defaultdict(dict),
        "10": defaultdict(dict),
    }
    # outermost key is simulation string, each maps to a dictinary of dictionaries
    # the outer dictionary is keyed by the idx corresponding to the Material ID in the model)
    # once a simulation (sim) and OpenMC Material are specified, the final key is nuclide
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
    for sim in sims:
        results_1 = openmc.deplete.Results(
            filename=f"{base_path}/{rep_1}/{sim}/depletion_results.h5"
        )
        results_2 = openmc.deplete.Results(
            filename=f"{base_path}/{rep_2}/{sim}/depletion_results.h5"
        )
        # get depletable material IDs
        materials_1 = openmc.Materials.from_xml(
            f"{base_path}/{rep_1}/{sim}/materials.xml"
        )
        depletable_fuel_mat_ids_1 = []  # list to store OpenMC material IDs
        for mat in materials_1:
            if mat.depletable and mat.name != "poison particle":
                depletable_fuel_mat_ids_1.append(str(mat.id))
        materials_2 = openmc.Materials.from_xml(
            f"{base_path}/{rep_2}/{sim}/materials.xml"
        )
        depletable_fuel_mat_ids_2 = []  # list to store OpenMC material IDs
        for mat in materials_2:
            if mat.depletable and mat.name != "poison particle":
                depletable_fuel_mat_ids_2.append(str(mat.id))
        if len(depletable_fuel_mat_ids_1) != len(depletable_fuel_mat_ids_2):
            print(
                f"The number of depletable materials is not the same between the two systems. {rep_1} has {len(depletable_fuel_mat_ids_1)} depletable materials and {rep_2} has {len(depletable_fuel_mat_ids_2)}."
            )
            exit()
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
            isotope_ratio_dict[sim][idx][nuc] = (
                burnups,
                np.divide(atoms_2, atoms_1),
                atoms_1,
            )  # computed to expected, denotes ref atoms as expected
    return isotope_ratio_dict, ratio_string


def build_system_wide_isotope_ratio_dict(base_path, rep_1, rep_2, sims, nuclide_list):
    """
    builds a nested dictionary to store isotopic information all fuel comapcts in the system between the two fuel representations

    outer key: sim (which simulation power)
    inner key: nuc (which nuclide)

    value: tuple ( burnups  [numpy array]
                  ratios    [numpy array],
                  ref_atoms [numpy array])

    base_path: path to the directory containing both simulations
    rep_1: the name of the directory for simulation 1
    rep_2: the name of the directory for simulation 2
    sims: list of simulation powers to collect data for
    nuclide_list: list of nuclides to collect data for
    """
    system_wide_isotope_ratio_dict = defaultdict(dict)
    # outermost key is simulation string, each maps to a dictinary of dictionaries
    # once a simulation (sim) and OpenMC Material are specified, the final key is nuclide
    # at this point, it maps to a tuple:
    # ( numpy array of burnup steps,
    #   numpy array of the ratios between rep_1 and rep_2 that correspond to each burnup,
    #   string to store which ratio this data is for,
    #   atoms of the reference case only (rep_1))
    ratio_string = f"ratio_{rep_1}_to_{rep_2}_sys_wide"
    # compute burnups from full power explicit (225000 W). it shares the same burnups as all cases by design
    sim_burnups, num_depl_fuel_mats = compute_burnups(
        "/home/lgross/gcmr_playground/depletion/explicit_8/100", 225000
    )
    for sim in sims:
        results_1 = openmc.deplete.Results(
            filename=f"{base_path}/{rep_1}/{sim}/depletion_results.h5"
        )
        results_2 = openmc.deplete.Results(
            filename=f"{base_path}/{rep_2}/{sim}/depletion_results.h5"
        )
        # get depletable material IDs
        materials_1 = openmc.Materials.from_xml(
            f"{base_path}/{rep_1}/{sim}/materials.xml"
        )
        depletable_fuel_mat_ids_1 = []  # list to store OpenMC material IDs
        for mat in materials_1:
            if mat.depletable and mat.name != "poison particle":
                depletable_fuel_mat_ids_1.append(str(mat.id))
        materials_2 = openmc.Materials.from_xml(
            f"{base_path}/{rep_2}/{sim}/materials.xml"
        )
        depletable_fuel_mat_ids_2 = []  # list to store OpenMC material IDs
        for mat in materials_2:
            if mat.depletable and mat.name != "poison particle":
                depletable_fuel_mat_ids_2.append(str(mat.id))
        if len(depletable_fuel_mat_ids_1) != len(depletable_fuel_mat_ids_2):
            print(
                f"The number of depletable materials is not the same between the two systems. {rep_1} has {len(depletable_fuel_mat_ids_1)} depletable materials and {rep_2} has {len(depletable_fuel_mat_ids_2)}."
            )
            exit()
        # user wants ratios for all fuel compacts
        for nuc in nuclide_list:
            nuc_ratios_list = []
            nuc_refs_list = []
            burnup_list = (
                []
            )  # append the burnups too so that the burnup of each nuc_ratio and nuc_ref can be easily checked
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
                burnup_list.append(sim_burnups)
            # concatenate into single array
            nuc_ratios = np.concatenate(nuc_ratios_list, axis=0)
            nuc_refs = np.concatenate(nuc_refs_list, axis=0)
            burnups = np.concatenate(burnup_list, axis=0)
            # store the burnups that correspond with each ratio
            # store ratio_string for verification
            # store the reference case (rep_1) atoms
            system_wide_isotope_ratio_dict[sim][nuc] = (burnups, nuc_ratios, nuc_refs)

    return system_wide_isotope_ratio_dict, ratio_string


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

    # define simulation types to compare
    sims = ["100", "50", "10"]

    # compute full power burnups from explicit case, but all 3 cases should give the same
    burnups_e, _ = compute_burnups(f"{base_path}/explicit_8/100", full_power)

    ###############################################################################
    # ISOTOPIC COMPARISONS
    ###############################################################################
    if idx is None:
        idx = 54 # this corresponds to the inner most ring, compact 1 of layer 4 3*18 + 1 - 1 = 54
    unified_histogram_bins = np.linspace(0.9,1.1,21)
    # build isotope ratio dictionaries
    e2k_isotope_ratio_dict, _  = build_isotope_ratio_dict(base_path=base_path, rep_1="explicit_8", rep_2="pack_kernel_only", sims=sims, nuclide_list=nuclide_list, idx=idx)

    ###############################################################################
    # EIGENVALUE COMPARISONS
    ###############################################################################
    # compare EXPLICIT to HOMOGENIZED
    for sim in sims:
        explicit_minus_homog, uncertainty_e_minus_h = compare_eigenvalues(base_path, "explicit_8", "homogenized", sim)
        plt.errorbar(burnups_e, explicit_minus_homog, fmt='.', yerr=2*uncertainty_e_minus_h, elinewidth=1, capsize=2, capthick=1, label=f"{sim}% power")
        plt.xticks(np.linspace(0, 30, 16))
        plt.yticks(np.linspace(800, 2400, 9))
        plt.title(r"Difference in $k_{inf}$ (Explicit $-$ Homogenized ) vs Burnup ")
        plt.grid()
        plt.legend()
        plt.xlabel("Burnup [GWd/tonne-U]")
        plt.ylabel(r"$\Delta \rho$ [pcm]")
        plt.tight_layout()
    plt.savefig("explicit_minus_homog.png")
    plt.clf()

    # compare KERNEL ONLY to HOMOGENIZED
    for sim in sims:
        kern_minus_homog, uncertainty_k_minus_h = compare_eigenvalues(base_path, "pack_kernel_only", "homogenized", sim)
        plt.errorbar(burnups_e, kern_minus_homog, fmt='.', yerr=2*uncertainty_k_minus_h, elinewidth=1, capsize=2, capthick=1, label=f"{sim}% power")
        plt.xticks(np.linspace(0, 30, 16))
        plt.yticks(np.linspace(1000, 2400, 8))
        plt.title(r"Difference in $k_{inf}$ (Kernel Only $-$ Homogenized ) vs Burnup ")
        plt.grid()
        plt.legend()
        plt.xlabel("Burnup [GWd/tonne-U]")
        plt.ylabel(r"$\Delta \rho$ [pcm]")
        plt.tight_layout()
    plt.savefig("kern_minus_homog.png")
    plt.clf()

    # compare EXPLICIT to KERNEL ONLY
    for sim in sims:
        explicit_minus_kern, uncertainty_e_minus_k = compare_eigenvalues(base_path, "explicit_8", "pack_kernel_only", sim)
        plt.errorbar(burnups_e, explicit_minus_kern, fmt='.', yerr=2*uncertainty_e_minus_k, elinewidth=1, capsize=2, capthick=1, label=f"{sim}% power")
        plt.xticks(np.linspace(0, 30, 16))
        plt.yticks(np.linspace(600, -800, 8))
        plt.title(r"Difference in $k_{inf}$ (Explicit $-$ Kernel Only ) vs Burnup ")
        plt.grid()
        plt.legend()
        plt.xlabel("Burnup [GWd/tonne-U]")
        plt.ylabel(r"$\Delta \rho$ [pcm]")
        plt.tight_layout()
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
