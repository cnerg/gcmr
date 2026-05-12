import openmc, openmc.deplete
from compare_results import compute_burnups
from argparse import ArgumentParser
import numpy as np
import matplotlib.pyplot as plt
import common_input as specs
import convert_specs_to_openmc_units as units
import statsmodels.api as sm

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
    plot_quantity_over_drum_angles(
        burnups,
        angle_to_eigs_dict,
        ylabel="keff",
        yticks=np.linspace(0.925, 1.05, 11),
        title="Depleting Each Drum Angle with MP Properties",
        figname="pass_1.png",
    )
    angle_to_reactivity_dict = convert_to_reactivity(angle_to_eigs_dict)
    plot_quantity_over_drum_angles(
        burnups,
        angle_to_reactivity_dict,
        ylabel=r"$\rho_{total}(BU)\ [pcm]$",
        yticks=np.linspace(-8000, 5000, 14),
        title="Depletion Data in Reactivity Format",
        figname="pass_1_rho.png",
    )
    angle_to_poison_reactivity_dict = isolate_poison_reactivity(
        angle_to_reactivity_dict, burnups, fit_start_idx=40
    )
    plot_quantity_over_drum_angles(
        burnups,
        angle_to_poison_reactivity_dict,
        ylabel=r"$\rho_{Gd}(BU)\ [pcm]$",
        yticks=np.linspace(-16000, 1000, 18),
        title="Poison Reactivity",
        figname="pass_1_rho_poison.png",
    )

    for k_target in [1.002, 1.00125, 1.001, 1.000]:
        theta_crits = compute_target_angles_over_burnup(
            drum_angles,
            burnups,
            angle_to_eigs_dict,
            k_target=k_target,
            warning=False,
        )
        plt.plot(burnups, theta_crits, "-o")
        plt.title(
            f"Predicting Control Drum Angle Over Burnup for k_target = {k_target}"
        )
        plt.xlim([0, 62])
        plt.ylim([0, 180])
        plt.xticks(np.linspace(0, 62, 32))
        plt.yticks(np.linspace(0, 180, 19))
        plt.xlabel("Burnup [GWday/tonne-U]")
        plt.ylabel(r"$\theta_{k_{target}}(BU)$")
        plt.legend()
        plt.grid()
        plt.savefig(f"predicted_theta_k_target_{k_target}.png", dpi=400)
        plt.clf()

    # add one more point between first two burnup steps to improve initial xenon estimate
    bu_add = 0.5 * (burnups[0] + burnups[1])
    bu_sched = np.insert(burnups, 1, bu_add)
    theta_crits = compute_target_angles_over_burnup(
        drum_angles,
        burnups,
        angle_to_eigs_dict,
        bu_samples=bu_sched,
        k_target=1.0,
        warning=False,
    )
    write_angle_depl_schedule(bu_sched, theta_crits)

    ###############################################################################
    # ISOTOPE PLOTS
    ###############################################################################
    reactor_physics_isotopes = ["U235", "U238", "Pu239", "Pu240", "Pu241"]
    poisons = ["Gd157", "Gd155", "Xe135"]
    nuclide_list = list(set(reactor_physics_isotopes + poisons))

    for nuc in nuclide_list:
        plot_total_atoms(nuc, results_path, drum_angles)
    # zoomed in poison plots
    poison_ylims = [[3e23, 1.3e24], [1e23, 1.3e24], [1e22, 9e23]]
    poison_slices = [(0, 20), (0, 25), (20, 40)]
    for nuc in ["Gd157", "Gd155"]:
        for ylim, slice in zip(poison_ylims, poison_slices):
            plot_total_atoms(
                nuc,
                results_path,
                drum_angles,
                yscale="log",
                ylim=ylim,
                slice_tuple=slice,
            )


def compute_target_angles_over_burnup(
    drum_angles,
    burnups,
    angle_to_eigs_dict,
    bu_samples=None,
    k_target=1.0,
    warning=True,
):
    """
    This function takes depletion data at given burnup points over various drum angles
    and predicts  angles that will give a specified k_target (default 1) at given
    bu_samples. If no bu_samples are provided, it will predict the angle at the burnups
    associated with the eigenvalue data. The predicted angles are stored/returned in a
    list, theta_targets

    In the case that k_target is lower than the 0-degree (drums in) configuration, a
    value of 0.0 is appended to the theta_crit list. In the case that k_target is
    higher than than 180-degree case (drums out) configuration, a value of 180.0
    is appended to the theta_crit list.

    Parameters
    __________
    drum_angles : list of int, the drum angles at which there is depletion data for
    burnups : list of float, the burnup points at which the eigenvalue data exists at
    angle_to_eigs_dict : dict, int -> ndarray containing k,sig_k values
    bu_samples list of float, default None, a list of bunrups to compute target angles, if None, use the existing burnups data
    k_target : float, default 1, the target eigenvalue at which each computed theta_target should result in
    warning : bool, default True, whether to print warnings about k_target that are outside given data

    Returns
    _______
    theta_targets : list of float, angles at bu_samples that give k_target
    """
    theta_targets = []
    k_angle_burnup_array = np.zeros((len(drum_angles), len(burnups)))
    # get the burnup data for each angle and discard the tally uncertainty from the angle_to_eigs_dict
    for angle_idx, angle in enumerate(drum_angles):
        k_angle_burnup_array[angle_idx] = angle_to_eigs_dict[angle][:, 0]

    # interpolate the eigenvalue data for each angle at a fine array of burnups and use that data
    # to determine the bounding angle cases for the target
    if bu_samples is None:
        # if unspecified, just compute at the computed burn steps
        bu_samples = burnups
    for bu in bu_samples:
        # fill with each drum angle at the interpolated bu, should be monotone increasing
        k_interpolated_at_each_angle = np.zeros((len(drum_angles)))
        for angle_idx, angle in enumerate(drum_angles):
            k_interpolated_at_each_angle[angle_idx] = np.interp(
                bu, burnups, k_angle_burnup_array[angle_idx, :]
            )

        # index at which the k_target would be inserted in the list of interpolated k_theta(BU)
        sort_idx = np.searchsorted(k_interpolated_at_each_angle, k_target)

        if sort_idx == 0:
            # this means that the target is less than or equal to the 0 drum case eigenvalue, the best we can do is insert 0
            if warning:
                print(
                    f"WARNING: At {bu} GWday/tonne-U the 0 degree case had an eigenvalue greater than the target {k_target}."
                    " This likely measn that the k_target cannot be achieved with the maximal control position."
                )
            theta_targets.append(0.0)
        elif sort_idx == len(drum_angles):
            # this means that the target is greater than or equal the 180 drum case eigenvalue, the best we can do is insert 180
            if warning:
                print(
                    f"WARNING: At {bu} GWday/tonne-U the 180 degree case had an eigenvalue less than the target {k_target}."
                    " This likely means that you target cannot be achieved with the minimal control position."
                )
            theta_targets.append(180.0)
        else:
            # get the theta,k one below the sort_idx
            theta_lower = drum_angles[sort_idx - 1]
            k_lower = k_interpolated_at_each_angle[sort_idx - 1]
            # get the theta,k at the sort_idx
            theta_upper = drum_angles[sort_idx]
            k_upper = k_interpolated_at_each_angle[sort_idx]
            #fmt: off
            # assume linear shape for k,angle relationship 
            t = theta_lower + (theta_upper - theta_lower) * (k_target - k_lower) / (k_upper - k_lower)
            #fmt: on
            theta_targets.append(t)
    return np.array(theta_targets)


def plot_quantity_over_drum_angles(
    burnups, angle_to_quantity_dict, ylabel, yticks, title, figname
):
    """
    Function to plot k vs BU over a range of control drum angles

    Parameters
    __________
    burnups : list of float, burnup points with data
    angle_to_quantity_dict : dict, int -> ndarray containing data,uncertainty in data values at each burnup
    """
    for angle, data in angle_to_quantity_dict.items():
        data = angle_to_quantity_dict[angle]
        q, sig_q = data[:, 0], data[:, 1]
        plt.errorbar(
            burnups,
            q,
            fmt=".",
            yerr=sig_q,
            elinewidth=1,
            capsize=2,
            capthick=1,
            label=angle,
        )
    plt.xlabel("Burnup [GWd/tonne-U]")
    plt.ylabel(ylabel)
    plt.xticks(np.linspace(0, 62, 32))
    plt.yticks(yticks)
    plt.title(title)
    plt.grid()
    plt.legend(ncols=2)
    plt.savefig(figname, dpi=400)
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


def convert_to_reactivity(angle_to_eigs_dict):
    """
    Takes an angle to keff dictionary and converts the eigenvalue data to units of reactivity (rho).

    Parameters
    __________
    angle_to_eigs_dict : dict, int -> ndarray containing k,sig_k values

    Returns
    _______
    angle_to_reactivity_dict : dict, int -> ndarray containing rho,sig_rho values
    """
    fraction_to_pcm = 100000
    angle_to_reactivity_dict = {}
    for angle, data in angle_to_eigs_dict.items():
        k, sig_k = data[:, 0], data[:, 1]
        rho = 1 - 1 / k
        sig_rho = sig_k / k
        angle_to_reactivity_dict[angle] = np.column_stack(
            (rho * fraction_to_pcm, sig_rho * fraction_to_pcm)
        )
    return angle_to_reactivity_dict


def compute_fuel_reactivity_via_WLS(
    burnup_data,
    reactivity_values,
    reactivity_uncertainty,
    test_burnups,
    show_regression_data=False,
):
    """
    Computes a Weighted Least Square linear fit of the data. This is standard for heteroscedastic
    line data i.e, y = m*x + b with known y uncertainties. Uses the statsmodel package.

    Parameters
    __________
    burnup_data : numpy array, sample burnup points
    reactivity_values :  numpy array, reactivity at each burnup
    reactivity_uncertainty :  numpy array, reactivity uncertainty at each burnup
    test_burnups : numpy array, list of points to evalute the fit at
    show_regression_data : bool, default False, whether to print information about the regression and its uncertainties

    Returns
    _______
    fuel_reactivity : numpy array, evaluated linear fit at test_burnups points
    slope_uncertainty : float, uncertainty in the estimated slope parameter
    intercept_uncertainty : float, uincertainty in the estimated intercept paramter
    """

    # statsmodels uses columns in the order [x, const] -> [m, b].
    X = sm.add_constant(burnup_data, prepend=False)
    weights = 1.0 / reactivity_uncertainty**2
    model = sm.WLS(reactivity_values, X, weights=weights)
    result = model.fit()

    # evaluate the fit at the test_burnups and query covariance matrix for uncertainy in fit parameters
    fuel_reactivity = result.predict(sm.add_constant(test_burnups, prepend=False))
    slope, intercept = result.params
    cov_mb = result.cov_params()  # contains squared
    slope_uncertainty_squared, intercept_uncertainty_squared = np.diag(cov_mb)

    if show_regression_data:
        print("WLS predicts: y = mx + b with")
        print(f"m = {slope:.6g} +/- {np.sqrt(slope_uncertainty_squared):.6g}")
        print(f"b = {intercept:.6g} +/- {np.sqrt(intercept_uncertainty_squared):.6g}")

    return fuel_reactivity, slope_uncertainty_squared, intercept_uncertainty_squared


def isolate_poison_reactivity(angle_to_reactivity_dict, burnups, fit_start_idx):
    """
    Takes a reactivity dictionary and isolates the contribution from poison

    Parameters
    __________
    angle_to_reactivity_dict : dict, int -> ndarray containing rho,sig_rho values

    Returns
    _______
    angle_to_poison_reactivity_dict : dict, int -> ndarray containing rho,sig_rho values for the poison only
    """
    angle_to_poison_reactivity_dict = {}

    for angle, data in angle_to_reactivity_dict.items():
        delta_rho_cd = (
            angle_to_reactivity_dict[angle][0, 0] - angle_to_reactivity_dict[0][0, 0]
        )
        sig_squared_delta_rho_cd = (
            angle_to_reactivity_dict[angle][0, 1] ** 2
            + angle_to_reactivity_dict[0][0, 1] ** 2
        )

        rho_T, sig_rho_T = data[:, 0], data[:, 1]
        rho_F, sig_rho_0_theta_squared, sig_m_theta_squared = (
            compute_fuel_reactivity_via_WLS(
                burnups[fit_start_idx:],
                rho_T[fit_start_idx:],
                sig_rho_T[fit_start_idx:],
                burnups,
            )
        )
        sigma_rho_F_squared = sig_rho_0_theta_squared + sig_m_theta_squared * burnups**2

        rho_poison = rho_T - delta_rho_cd - rho_F
        sig_squared_rho_poison = sig_rho_T**2 + sig_squared_delta_rho_cd
        # sig_squared_rho_poison_w_regression_error = (
        #     sig_squared_rho_poison + sigma_rho_F_squared
        # ) # TODO improve fuel formulation and include its error contribution https://www.kaggle.com/code/eugeniyosetrov/wls-weighted-least-squares#6.-Prediction-Intervals-Comparison
        angle_to_poison_reactivity_dict[angle] = np.column_stack(
            (rho_poison, np.sqrt(sig_squared_rho_poison))
        )

    return angle_to_poison_reactivity_dict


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
        plt.savefig(fig_name, dpi=400)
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
            plt.savefig(fig_name, dpi=400)
            plt.clf()

    return


def write_angle_depl_schedule(burnups, burn_angles):
    """
    This function takes burnups and burn_angles at those burnups
    to produce a depletion schedule. The resulting schedule is a
    histogram of angles to run over each burn step. The value at
    each burn step is the average of the beginning and end of step
    drum_angle specified. It saves a png and csv version of the
    schedule.

    Parameters
    __________
    burnups : list of float, the burnup points
    burn_angles : list of float, angles computed at each burnup point
    """
    if len(burnups) != len(burn_angles):
        raise ValueError(
            "The list of burnup does not have the ame length as the list of th"
        )
    burn_steps = 0.5 * (burnups[1:] - burnups[:-1])
    angle_step_height = 0.5 * (burn_angles[1:] + burn_angles[:-1])
    plt.plot(burnups, burn_angles, "-o", label="interpolated_theta")
    plt.stairs(angle_step_height, burnups, label="burn_step_ave_angle")
    plt.title("Critical Angle Schedule")
    plt.legend()
    plt.xlim([0, 62])
    plt.ylim([-1, 181])
    plt.xticks(np.linspace(0, 62, 32))
    plt.yticks(np.linspace(0, 180, 19))
    plt.savefig("schedule.png", dpi=400)
    plt.clf()
    data = np.c_[
        burnups[1:],
        burn_steps,
        angle_step_height,
    ]
    np.savetxt(
        "schedule.csv",
        data,
        header="end of step bu [GWDay/tonne-I],step burn increment [GWday/tonne-U], critical angle [deg]",
        delimiter=",",
        fmt="%.5f",
        comments="",
    )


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
