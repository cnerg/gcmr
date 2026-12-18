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
        f"{results_path}/{drum_angles[0]}/depl_outputs", specs.full_core_power / 6
    )
    times, angle_to_eigs_dict = populate_eigs_dict(drum_angles, results_path)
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

    theta_crits = compute_target_angles_over_burnup(drum_angles, burnups, angle_to_eigs_dict)
    plt.plot(burnups, theta_crits, "-o")
    plt.title("Predicting Critical Control Drum Angle Over Burnup")
    plt.xlim([0, 66])
    plt.ylim([0, 180])
    plt.xticks(np.linspace(0, 66, 34))
    plt.yticks(np.linspace(0, 180, 19))
    plt.xlabel("Burnup [GWday/tonne-U]")
    plt.ylabel(r"$\theta_{k_{target}}(BU)$")
    plt.legend()
    plt.grid()
    plt.savefig(f"predicted_theta_crit.png", dpi=400)
    plt.clf()

    # add one more point between first two burnup steps to improve initial xenon estimate
    time_add, bu_add = 0.5 * (times[0] + times[1]), 0.5 * (burnups[0] + burnups[1])
    bu_sched = np.insert(burnups, 1, bu_add)
    time_sched = np.insert(times, 1, time_add)
    bu_to_time_conv = time_sched[-1]/bu_sched[-1]
    # 1) remove the last two time and BU steps which were visibly subcritical in pass 1
    bu_sched = bu_sched[:-2]
    time_sched = time_sched[:-2]
    fine_near_EOL_bus = np.linspace(62,62.001,11) 
    # 2) small iterative process found that beyond 62 GWday/tonne-U, the predicted BOS angle is 180 signifying EOL
    bu_sched = np.append(bu_sched, 62)
    time_sched = np.append(time_sched, 62 * bu_to_time_conv)
    theta_crits = compute_target_angles_over_burnup(drum_angles, burnups, angle_to_eigs_dict, bu_samples=bu_sched)
    # average BOS and EOS predicted angle for schedule
    write_angle_depl_schedule(time_sched, bu_sched, theta_crits)
    # BOS schedule
    write_angle_depl_schedule(
        time_sched, bu_sched, theta_crits, av_step=False, filebase="BOS_schedule"
    )

    ###############################################################################
    # ISOTOPE PLOTS
    ###############################################################################
    reactor_physics_isotopes = ["U235", "U238", "Pu239", "Pu240", "Pu241"]
    poisons = ["Gd157", "Gd155", "Xe135", "Sm149"]
    nuclide_list = list(set(reactor_physics_isotopes + poisons))

    for nuc in nuclide_list:
        plot_total_atoms(nuc, bu_sched, results_path, drum_angles)
    for nuc in nuclide_list:
        plot_total_atoms(nuc, bu_sched, results_path, drum_angles, yscale="log")
    # zoomed in poison plots
    poison_ylims = [[3e23, 1.3e24], [1e23, 1.3e24], [1e22, 9e23]]
    poison_slices = [(0, 20), (0, 25), (20, 40)]
    for nuc in ["Gd157", "Gd155"]:
        for ylim, slice in zip(poison_ylims, poison_slices):
            plot_total_atoms(
                nuc,
                bu_sched,
                results_path,
                drum_angles,
                yscale="log",
                ylim=ylim,
                slice_tuple=slice,
            )

    plot_pass_2(results_path, nuclide_list)


def plot_pass_2(results_path, nuclide_list):
    """
    This function visualizes the critical depletion simulation eigenvalue evolution 
    as well as plots nuclide evolution for the specified nuclides in nuclide_list.

    Parameters
    ----------
    results_path : str, path to directory that houses each angles' data
    nuclide_list : list of str, nuclides to visualize
    """
    # load the schedule provided as input to pass 2
    _, _, pass_2_burnups, _, critical_angles = np.loadtxt(
        "schedule.csv", skiprows=1, delimiter=",", unpack=True
    )
    bu = np.insert(
        pass_2_burnups, 0, 0
    )  # add zero for BOL k since schedule does not contain it

    # load the eigenvalue results from pass 2
    pass_2_results = openmc.deplete.Results(
        f"{results_path}/theta_crit_depl/depl_outputs/depletion_results.h5"
    )
    times_2, eigdata_pass2 = pass_2_results.get_keff(time_units="d")
    k_pass_2, sig_k_pass_2 = eigdata_pass2[:, 0], eigdata_pass2[:, 1]
    fig, ax1 = plt.subplots()
    ax1.errorbar(
        bu, k_pass_2, fmt=".", yerr=sig_k_pass_2, elinewidth=1, capsize=2, capthick=1
    )
    ax2 = ax1.twinx()
    ax1.set_xlabel("Burnup [GWd/tonne-U]")
    ax1.set_ylim([0.989, 1.0022])
    ax1.set_xticks(np.linspace(0, 62, 32))
    ax1.set_xlim([-1, 62])
    ax1.set_yticks(np.linspace(0.989, 1.0022, 25))
    ax1.set_ylabel("keff")
    ax1.grid(axis="y")
    ax2.grid(axis="y")
    ax2.stairs(critical_angles, bu, color="green", linewidth=1, baseline=None)
    ax2.set_yticks([0, 30, 60, 90, 120, 150, 180])
    ax2.set_ylabel("Critical Angle")
    ax2.set_ylim([0, 180])
    bounds = [
        (0, 15),
        (15, 45),
        (45, 75),
        (75, 105),
        (105, 135),
        (135, 165),
        (165, 180),
    ]
    colors = ["C0", "C1", "C2", "C3", "C4", "C5", "C6"]
    for bound, color in zip(bounds, colors):
        ax2.axhspan(bound[0], bound[1], color=color, alpha=0.3)
    plt.title("Depletion Following the Predicted Critical Schedule")
    plt.savefig("pass_2.png",dpi=400)
    plt.clf()

    for nuc in nuclide_list:
        nuc_history = retrieve_total_atoms(results_path, "theta_crit_depl", nuc)
        plt.plot(bu, nuc_history)
        plt.title(f"Theta Crit {nuc} Total Atoms vs Burnup")
        plt.ylabel(f"{nuc} [atoms]")
        plt.xlabel("Burnup [GWday/tonne-U]")
        plt.xticks(np.linspace(0, 62, 32))
        plt.grid()
        plt.savefig(f"theta_crit_{nuc}.png", dpi=400)
        plt.clf()


def compute_target_angles_over_burnup(
    drum_angles, burnups, angle_to_eigs_dict, bu_samples=None, k_target=1.0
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
    ----------
    drum_angles : list of int, the drum angles at which there is depletion data for
    burnups : list of float, the burnup points at which the eigenvalue data exists at
    angle_to_eigs_dict : dict, int -> ndarray containing k,sig_k values
    bu_samples list of float, default None, a list of bunrups to compute target angles, if None, use the existing burnups data
    k_target : float, default 1, the target eigenvalue at which each computed theta_target should result in

    Returns
    -------
    theta_targets : list of float, angles at bu_samples that give k_target
    """

    theta_targets = []
    if bu_samples is None:
        # if unspecified, just compute at the computed burn steps
        bu_samples = burnups
    # interpolate the eigenvalue data to compute the angle that yields k_target data for all specified burnups
    for bu in bu_samples:
        # fill with each drum angle at the interpolated bu, should be monotone increasing
        k_interpolated_at_each_angle = np.zeros((len(drum_angles)))
        for angle_idx, angle in enumerate(drum_angles):
            k_angle = angle_to_eigs_dict[angle][:, 0]
            k_interpolated_at_each_angle[angle_idx] = np.interp(bu, burnups, k_angle)
        # if k_target is outside the k_interpolated_at_each_angle, np.interp returns the border drum_angle
        t = np.interp(k_target, k_interpolated_at_each_angle, drum_angles)
        theta_targets.append(t)
    return np.array(theta_targets)


def plot_quantity_over_drum_angles(
    burnups, angle_to_quantity_dict, ylabel, yticks, title, figname
):
    """
    Function to plot k vs BU over a range of control drum angles. The quantity is expected to be
    an ndarray with two columns of data.

    Parameters
    ----------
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
    plt.xticks(np.linspace(0, 66, 34))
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
    ----------
    drum_angles : list of int, angles over which there is data
    results_path : str, path to directory that houses each angles' data

    Returns
    -------
    angle_to_eigs_dict : dict, int -> ndarray containing k,sig_k values
    """

    angle_to_eigs_dict = {}
    for angle in drum_angles:
        results = openmc.deplete.Results(
            filename=f"{results_path}/{angle}/depl_outputs/depletion_results.h5"
        )
        times, data = results.get_keff(time_units="d")
        angle_to_eigs_dict[angle] = data
    return times, angle_to_eigs_dict


def convert_to_reactivity(angle_to_eigs_dict):
    """
    Takes an angle to keff dictionary and converts the eigenvalue data to units of reactivity (rho).

    Parameters
    ----------
    angle_to_eigs_dict : dict, int -> ndarray containing k,sig_k values

    Returns
    -------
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
    ----------
    burnup_data : numpy array, sample burnup points
    reactivity_values :  numpy array, reactivity at each burnup
    reactivity_uncertainty :  numpy array, reactivity uncertainty at each burnup
    test_burnups : numpy array, list of points to evalute the fit at
    show_regression_data : bool, default False, whether to print information about the regression and its uncertainties

    Returns
    -------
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
    ----------
    angle_to_reactivity_dict : dict, int -> ndarray containing rho,sig_rho values

    Returns
    -------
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
    ----------
    materials : openmc.Materials object from which to collect depletable material IDs

    Returns
    -------
    depletable_fuel_mat_ids : list of str, the list of IDs corresponding to each fuel material in the problem
    depletable_poison_mat_ids : list of str, the list of IDs corresponding to each poison material in the problem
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
    burnups,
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
    ----------
    nuc : the nuclide to sum and plot at each step
    burnups : list of burnup values corresponding to each depletion step
    results_path : str, path to directory that houses each angles' data
    drum_angles : list of int, angles over which there is data
    yscale : str, default linear. linear or log
    ylim : list, a list containing a minimum and maximum value for plotting
    slice_tuple : tuple of int, indices of which to slice the plot
    one_plot : bool, default True, whether to plot the results from each drum angle on one plot or not
    """

    if slice_tuple is None:
        res_slice = slice(None)
        fig_name_base = f"{nuc}_vs_bu"
    else:
        start = slice_tuple[0]
        stop = slice_tuple[1]
        res_slice = slice(start, stop)
        fig_name_base = f"{nuc}_vs_bu_slice_idx_{start}_to_{stop}"

    if one_plot:
        fig_name = "all_angles_" + fig_name_base
        for angle in drum_angles:
            nuc_history = retrieve_total_atoms(results_path, angle, nuc)
            plt.plot(burnups[res_slice], nuc_history[res_slice], label=str(angle))
        plt.title(f"All Angles {nuc} vs Burnup")
        plt.yscale(yscale)
        if yscale == "log":
            fig_name += "_log"
        if ylim is not None:
            plt.ylim(ylim)
        plt.ylabel(f"{nuc} [atoms]")
        plt.xlabel("Burnup [GWday/tonne-U]")
        plt.minorticks_on()
        plt.grid(which="both")
        plt.legend(ncols=3)
        plt.savefig(f"{fig_name}.png", dpi=400)
        plt.clf()
    else:
        for angle in drum_angles:
            fig_name = f"{angle}_rotation_" + fig_name_base
            nuc_history = retrieve_total_atoms(results_path, angle, nuc)
            plt.plot(burnups[res_slice], nuc_history[res_slice])
            plt.title(f"{angle} {nuc} vs Burnup")
            plt.yscale(yscale)
            if yscale == "log":
                fig_name += "_log"
            if ylim is not None:
                plt.ylim(ylim)
            plt.ylabel(f"{nuc} [atoms]")
            plt.xlabel("Burnup [GWday/tonne-U]")
            plt.minorticks_on()
            plt.grid(which="both")
            plt.savefig(f"{fig_name}.png", dpi=400)
            plt.clf()

    return


def write_angle_depl_schedule(
    times, burnups, burn_angles, av_step=True, filebase="schedule"
):
    """
    This function takes burnups and burn_angles at those burnups
    to produce a depletion schedule. The resulting schedule is a
    histogram of angles to run over each burn step. The value at
    each burn step is the average of the beginning and end of step
    drum_angle specified. It saves a png and csv version of the
    schedule.

    Parameters
    ----------
    times : list of float, the time points units of [days]
    burnups : list of float, the burnup points
    burn_angles : list of float, angles computed at each burnup point
    av_step : bool, whether or not to average burn_angles BOS and EOS when producing the stair plot
    filebase : the name of the file to save, adds png
    """

    if len(burnups) != len(burn_angles):
        raise ValueError(
            "The list of burnups does not have the same length as the list of burn_angles."
        )
    time_steps = times[1:] - times[:-1]
    burn_steps = burnups[1:] - burnups[:-1]
    plt.plot(burnups, burn_angles, "-o", label="step interpolated angle")
    if av_step:
        stair_data = 0.5 * (burn_angles[1:] + burn_angles[:-1])
        label = "step average angle"
        title = "Step Averaged Critical Angle Schedule"
    else:
        # just plot the step graph using the beginning of step value
        # this means the final angle will not be simulated but that
        # is fine because it's simply a prediction of k at the end of
        # pass 1 for each drum angle
        stair_data = burn_angles[:-1]
        label = "BOS critical angle"
        title = "BOS Critical Angle Schedule"
    plt.stairs(stair_data, burnups, label=label)
    plt.title("BOS Critical Angle Schedule")
    plt.title(title)
    plt.legend()
    plt.xlim([0, 62])
    plt.ylim([-1, 181])
    plt.xticks(np.linspace(0, 62, 34))
    plt.yticks(np.linspace(0, 180, 19))
    plt.grid()
    plt.savefig(f"{filebase}.png", dpi=400)
    plt.clf()
    data = np.c_[
        times[1:],
        time_steps,
        burnups[1:],
        burn_steps,
        stair_data,
    ]
    np.savetxt(
        f"{filebase}.csv",
        data,
        header="end of step time [d],time step increment [d],end of step bu [GWDay/tonne-U],step burn increment [GWday/tonne-U],critical angle [deg]",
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
    ----------
    results_path : str, path to directory that houses each angles' data
    angle : str or int, the angle case to query dat from
    nuc : str, nuclide to sum
    count : one of ["fuel", "poison", "both"], default "both". type of material over which to sum
    timestep_units : str, optional, default "d". the string for the timestep unit for OpenMC to use

    Returns
    -------
    total_atoms : list of float, the list of total atoms at each time step with the user specified settings
    """

    results = openmc.deplete.Results(
        filename=f"{results_path}/{angle}/depl_outputs/depletion_results.h5"
    )
    materials = openmc.Materials.from_xml(
        f"{results_path}/{angle}/depl_outputs/materials.xml"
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
        help="The path to the directory containing the angle subdirectories and their data.",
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
