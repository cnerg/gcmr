import numpy as np
import matplotlib.pyplot as plt
from argparse import ArgumentParser
from collections import defaultdict


def main(tols, powers):
    """
    This funciton processes the results of multiphysics criticality searches
    given some list of tolerances and powers.

    It assumes that there are POW_MW and POW_MW_500000_ppb directories
    for each power, with subdirectories for each tolerance containing a CSV
    output from the Cardinal multiphysics search simulation. Note that there
    is an appended _reflective for all directories that were simulated with
    reflective boundary conditions. The default boundary condition is periodic
    but due to a past bug in OpenMC, all the simulations were first run with
    reflective boundary conditions, which is why both sets of data exist.

    Parameters
    ----------
    tols : list of float, the absolute tolerances on drum angle used in each convergence study
    powers : list of int, the powers [MW] of each convergence study
    """

    its_dict = {}
    its_dict["periodic"] = {
        10: [190, 181, 162, 151, 135, 124, 121, 119, 117],
        20: [207, 187, 172, 161, 148, 134, 132, 130, 119],
    }  # data collected from SLURM output log file
    its_dict["reflective"] = {
        10: [193, 173, 157, 145, 132, 124, 122, 119, 119],
        20: [208, 192, 173, 161, 152, 137, 136, 130, 120],
    }  # data collected from SLURM output log file

    results_dict = {}
    color_blind_scheme = [
        "#CC6677",
        "#332288",
        "#DDCC77",
        "#117733",
        "#88CCEE",
        "#882255",
        "#44AA99",
        "#999933",
        "#AA4499",
    ]
    bc_dict = {"periodic": "", "reflective": "_reflective"} # bc_type key to bc_string value

    for bc_type in bc_dict.keys():
        print(f"{bc_type} boundary condition")
        # because all the file systems do not append _periodic, use an empty string for bc_string
        results_dict[bc_type] = create_final_crit_drum_angle_dict_and_plot_results(
            tols, powers, color_blind_scheme, "MW", bc_dict[bc_type]
        )

    # only plot final crit answers vs tol for dictionary containing all tolerances, omitting x10 cases
    for bc_type in bc_dict.keys():
        plot_tol_vs_metric(
            tols,
            results_dict[bc_type],
            powers,
            "Final Drum Angle vs Drum Angle Convergence Tolerance",
            "Final Drum Angle",
            np.linspace(112, 136, 13),
            ["r", "k"],
            f"tol_vs_final_drum_angle{bc_dict[bc_type]}",
            show_av=True,
            xlog=False,
        )
        plot_tol_vs_metric(
            tols,
            its_dict[bc_type],
            powers,
            "Total Iterations vs Drum Angle Convergence Tolerance",
            "Total Monte Carlo Search Iterations",
            [100, 125, 150, 175, 200, 225],
            ["r", "k"],
            f"tol_vs_total_its{bc_dict[bc_type]}",
        )

    # process and plot the 10x cases, which only use a subset of the colors for tol=1,2,3
    x10_tol_start_idx = 3
    x10_tol_stop_idx = 6
    for bc_type in bc_dict.keys():
        print(f"{bc_type} boundary condition")
        # do not need to store the x10 version of the dictionary
        _ = create_final_crit_drum_angle_dict_and_plot_results(
            tols[x10_tol_start_idx:x10_tol_stop_idx],
            powers,
            color_blind_scheme[x10_tol_start_idx:x10_tol_stop_idx],
            "MW_500000_ppb",
            bc_dict[bc_type],
        )

    metrics = ["diff_u_to_u", "diff_u_to_sigma"]
    abs_plot_bounds = [0.006, 0.9]
    colors = ["r", "g"]
    post_power_dir_names = ["MW", "MW_500000_ppb"]
    for power in powers:
        for post_power_dir_name in post_power_dir_names:
            for metric, abs_plot_bound, color in zip(metrics, abs_plot_bounds, colors):
                plot_by_element_distribution(
                    metric,
                    abs_plot_bound,
                    num_bins=35,
                    color=color,
                    tol=1,
                    power=power,
                    post_power_dir_name=post_power_dir_name,
                    timestep=20,
                )


def create_final_crit_drum_angle_dict_and_plot_results(
    tols,
    powers,
    color_scheme,
    post_power_dir_name,
    post_tol_dir_name,
):
    """
    Parameters
    ----------
    tols : list of float, the absolute tolerances on drum angle used in each convergence study
    powers : list of int, the powers [MW] of each convergence study
    color_scheme : list of color strings for matplotlib.pyplot
    post_power_dir_name : str, the suffix to append to the numeric power specified to locate the CSV files' directory
    post_tol_dir_name : str, the suffix to append to the tolerance to locate the CSV file locations

    Returns
    -------
    final_crit_drum_angle_dict : dict int->list of float, power key to list of critical drum angles for each tolerance
    """
    final_crit_drum_angle_dict = {}
    all_powers_crit_drum_angle_convergence_dict = defaultdict(dict)
    for power in powers:
        final_crit_drum_angles = []
        crit_drum_angle_convergence_dict = {}
        heat_source_rel_norm_convergence_dict = {}
        for tol, color in zip(tols, color_scheme):
            critical_value, heat_source_rel_norm = np.loadtxt(
                f"{power}_{post_power_dir_name}/{tol}{post_tol_dir_name}/openmc.csv",
                skiprows=1,
                delimiter=",",
                usecols=(1, 10),
                unpack=True,
            )
            final_crit_drum_angles.append(critical_value[-1])
            plot_drum_angle_converge_with_tol_band(
                critical_value,
                power,
                tol,
                color,
                f"{tol}_drum_angle_convergence_{power}_{post_power_dir_name}{post_tol_dir_name}",
            )
            crit_drum_angle_convergence_dict[tol] = critical_value
            heat_source_rel_norm_convergence_dict[tol] = heat_source_rel_norm
            all_powers_crit_drum_angle_convergence_dict[tol][power] = critical_value
            print(f"At {power} MW, tol={tol} deg has minimum rn of {np.min(heat_source_rel_norm[1:]):.3E}")

        plot_drum_angle_heat_source_walk_over_tols(
            tols,
            color_scheme,
            crit_drum_angle_convergence_dict,
            heat_source_rel_norm_convergence_dict,
            f"{power}_{post_power_dir_name} Walk Plot",
            f"{power}_{post_power_dir_name}{post_tol_dir_name}_angle_tol_walk",
        )

        plot_postprocessor_convergence(
            crit_drum_angle_convergence_dict,
            f"{power} MW Convergence of the Drum Angle",
            "Drum Angle Tolerance",
            "Critical Drum Angle",
            [90, 100, 110, 120, 130, 140],
            f"drum_angle_conv_over_tols_line_{power}_{post_power_dir_name}{post_tol_dir_name}",
            color_scheme,
            alpha=0.75,
        )
        plot_postprocessor_convergence(
            crit_drum_angle_convergence_dict,
            f"{power} MW Convergence of the Drum Angle",
            "Drum Angle Tolerance",
            "Critical Drum Angle",
            [90, 100, 110, 120, 130, 140],
            f"drum_angle_conv_over_tols_{power}_{post_power_dir_name}{post_tol_dir_name}",
            color_scheme,
            "o",
        )
        plot_postprocessor_convergence(
            heat_source_rel_norm_convergence_dict,
            f"{power} MW Convergence of the Heat Source",
            "Drum Angle Tolerance",
            "Heat Source Rel Norm From Previous Iteration",
            [0, 0.1, 0.2, 0.3],
            f"heat_source_rel_norm_conv_over_tols_{power}_{post_power_dir_name}{post_tol_dir_name}",
            color_scheme,
        )
        plot_postprocessor_convergence(
            heat_source_rel_norm_convergence_dict,
            f"{power} MW Convergence of the Heat Source",
            "Drum Angle Tolerance",
            "Heat Source Rel Norm From Previous Iteration",
            [0, 1e-4, 1e-3, 1e-2, 1e-1],
            f"heat_source_rel_norm_conv_over_tols_log_{power}_{post_power_dir_name}{post_tol_dir_name}",
            color_scheme,
            "o",
            ylog=True,
            ylim=[1e-4, 1],
        )
        plot_postprocessor_convergence(
            heat_source_rel_norm_convergence_dict,
            f"{power} MW Convergence of the Heat Source",
            "Drum Angle Tolerance",
            "Heat Source Rel Norm From Previous Iteration",
            [0, 1e-4, 1e-3, 1e-2, 1e-1],
            f"heat_source_rel_norm_conv_over_tols_log_line_{power}_{post_power_dir_name}{post_tol_dir_name}",
            color_scheme,
            ylog=True,
            ylim=[1e-4, 1],
            alpha=0.65,
        )
        final_crit_drum_angle_dict[power] = final_crit_drum_angles
    print("")

    plot_all_powers_for_each_tol(
        all_powers_crit_drum_angle_convergence_dict,
        color_scheme,
        post_power_dir_name,
        post_tol_dir_name,
    )
    return final_crit_drum_angle_dict


def plot_drum_angle_heat_source_walk_over_tols(
    tols,
    color_scheme,
    crit_drum_angle_convergence_dict,
    heat_source_rel_norm_convergence_dict,
    title,
    filebase,
):
    """
    Parameters
    ----------
    tols : list of float, the absolute tolerances on drum angle used in each convergence study
    color_scheme : list of color strings for matplotlib.pyplot
    crit_drum_angle_convergence_dict : dict float->list of float, tol key to list of critical drum angles on each multiphysics iteration
    heat_source_rel_norm_convergence_dict : dict float-> list of float, tol key to list of heat_source_rel_norm on each multiphysics iteration
    title : str, plot title
    filebase : str , the base name of the file to save (appends PNG)
    """
    for tol, color in zip(tols, color_scheme):
        plt.plot(
            crit_drum_angle_convergence_dict[tol][1:],
            heat_source_rel_norm_convergence_dict[tol][1:],
            "-o",
            color=color,
            label=tol,
        )
    plt.ylabel("Heat Source Rel Norm From Previous Iteration")
    plt.yscale("log")
    plt.yticks([1e-3, 1e-2, 1e-1, 1])
    plt.xlim([100, 140])
    plt.xlabel("Drum Angle Current Iteration")
    plt.xticks([100, 110, 120, 130, 140])
    plt.title(title)
    plt.legend(title="Search Tolerance")
    plt.grid()
    plt.savefig(f"{filebase}.png")
    plt.clf()


def plot_drum_angle_converge_with_tol_band(crit_value_PP, power, tol, c, filebase):
    """
    Plots the convergence of the critical value as a function of multiphysics outer
    iteration. The plot shades plus/minus the tolerance on the final drum angle to
    give an idea of which multiphysics iterations are within tolerance of the final
    value. Note that the actual multiphysics solutions themselves may not be actually
    converged if an early point falls inside the tolerance band, either due to
    large tolerance or randomness from the Monte Carlo method. A situation like this
    likely means that while the drum angle might be close, the multiphysics solutions
    are still not converged.

    Parameters
    ----------
    crit_value_PP : np.array, list of results from each multiphysics iteration for the critical drum angle
    power : int, the power [MW]
    tol : float, the absolute tolerance on drum angle used in the search
    c : :mpltype:`color`
    filebase : str , the base name of the file to save (appends PNG)
    """

    it_count = np.arange(len(crit_value_PP))
    plt.plot(
        it_count[1:],
        crit_value_PP[1:],
        color=c,
        marker="o",
        linestyle="solid",
        markersize=3,
    )
    plt.axhspan(crit_value_PP[-1] - tol, crit_value_PP[-1] + tol, color=c, alpha=0.2)
    plt.title(f"{power} MW Drum Angle Convergence for Tolerance={tol}")
    plt.xlabel("Multiphysics Iteration")
    plt.xticks(it_count[1:])
    plt.yticks([100, 110, 120, 130, 140])
    plt.ylabel("Critical Drum Angle")
    plt.grid()
    plt.savefig(f"{filebase}.png", dpi=400)
    plt.clf()


def plot_all_powers_for_each_tol(
    all_powers_crit_drum_angle_convergence_dict,
    color_scheme,
    post_power_dir_name,
    post_tol_dir_name,
):
    """
    Takes a dictionary containing drum angle convergence data for each tolerance and power
    and plots the convergence plots for both powers on one graph for each tolerance

    Parameters
    ----------
    all_powers_crit_drum_angle_convergence_dict : nested dictionary storing all drum angle convergence data. outer key tol, inner key power
    color_scheme : list of color strings for matplotlib.pyplot
    post_power_dir_name : str, the suffix to append to the numeric power specified to locate the CSV files' directory
    post_tol_dir_name : str, the suffix to append to the tolerance to locate the CSV file locations
    """

    # grab the outer and inner keys
    tols = all_powers_crit_drum_angle_convergence_dict.keys()
    powers = next(iter(all_powers_crit_drum_angle_convergence_dict.values())).keys()
    markers = ["o", "s"]
    # for each tolerance, plot both powers on one graph
    for tol, c in zip(tols, color_scheme):
        for power, m in zip(powers, markers):
            critical_value = all_powers_crit_drum_angle_convergence_dict[tol][power]
            it_count = np.arange(len(critical_value))
            plt.plot(
                it_count[1:],
                critical_value[1:],
                color=c,
                marker=m,
                linestyle="solid",
                markersize=4,
                label=f"{power} MW",
            )
            plt.axhspan(
                critical_value[-1] - tol, critical_value[-1] + tol, color=c, alpha=0.2
            )
        plt.xlabel("Multiphysics Iteration")
        plt.xticks(it_count[1:])
        plt.yticks([100, 110, 120, 130, 140])
        plt.ylabel("Critical Drum Angle [degrees]")
        plt.legend(loc="lower right")
        plt.title(f"Drum Angle Convergence, Tolerance={tol} [degrees]")
        plt.grid()
        plt.tight_layout()
        plt.savefig(
            f"all_powers_{tol}_drum_angle_convergence_{post_power_dir_name}{post_tol_dir_name}.png",
            dpi=400,
        )
        plt.clf()


def plot_postprocessor_convergence(
    PP_dict,
    title,
    legend_title,
    ylabel,
    yticks,
    filebase,
    colors,
    marker="-o",
    ylog=False,
    ylim=None,
    alpha=1.0,
):
    """
    Plots convergence of some postprocessor value as a function of multiphysics outer
    iteration for each tolerance used in the convergence study.

    Parameters
    ----------
    PP_dict : dict: float -> np.array, the tolerance key leads to an array of values for each iteration
    title : str, plot title
    legend_title : str, title of the legend
    ylabel : str, name of y-axis variable
    yticks : list of float, y-axis tickmarks
    filebase : str , the base name of the file to save (appends PNG)
    marker : :mpltype:`MarkerStyle`, default "-o"
    ylog : bool, whether to make the y-axis log scale, default = False
    """

    for idx, (tol, PP_vals) in enumerate(PP_dict.items()):
        it_count = np.arange(len(PP_vals))
        plt.plot(
            it_count[1:],
            PP_vals[1:],
            marker,
            color=colors[idx],
            markersize=3,
            label=tol,
            alpha=alpha,
        )
    plt.title(title)
    plt.xlabel("Multiphysics Iteration")
    plt.xticks(it_count[1:])
    plt.yticks(yticks)
    plt.ylabel(ylabel)
    if ylog:
        plt.yscale("log")
    if ylim is not None:
        plt.ylim(ylim)
    plt.legend(ncols=2, title=legend_title)
    plt.grid()
    plt.savefig(f"{filebase}.png", dpi=400)
    plt.clf()


def plot_tol_vs_metric(
    tols,
    metric_dict,
    powers,
    title,
    ylabel,
    yticks,
    cs,
    filebase,
    show_av=False,
    xlog=True,
):
    """
    Plots metric evaluated at each tolerance for a given power.

    Parameters
    ----------
    tols : list of float, the absolute tolerances on drum angle used in each convergence study
    metric_dict : dict: int -> np.array, the power key leads to an array of metric values for each tolerance
    powers : list of int, the powers [MW] of each convergence study
    title : str, plot title
    ylabel : str, name of y-axis variable
    yticks : list of float, y-axis tickmarks
    cs : list of  :mpltype:`color`, the list of colors to use for each power
    filebase : str , the base name of the file to save (appends PNG)
    ylog : bool, whether to make the x-axis log scale, default = True
    """

    fig, ax = plt.subplots()
    for power_idx, power in enumerate(powers):
        ax.plot(tols, metric_dict[power], f"{cs[power_idx]}o", label=f"{power} MW")
        if show_av:
            av_val = np.average(metric_dict[power])
            print(f"power={power} metric dict for filebase={filebase} has av_val={av_val}")
            print(metric_dict[power])
            ax.axhline(y=av_val, color=cs[power_idx])
    ax.set_title(title)
    ax.set_xlabel("Absolute Tolerance on Drum Angle")
    if xlog:
        ax.set_xscale("log")
        ax.set_xticks([0.1, 1, 10])
    else:
        ax.set_xticks(np.linspace(0, 10, 6))
    ax.set_xticks(tols, minor=True)
    ax.set_yticks(yticks)
    ax.set_ylabel(ylabel)
    ax.grid(which="both")
    ax.legend()
    fig.savefig(f"{filebase}.png", dpi=400)
    fig.clf()


def plot_by_element_distribution(
    metric_name,
    abs_plot_bound,
    num_bins,
    color,
    tol,
    power,
    post_power_dir_name,
    timestep,
):
    _, metrics = np.loadtxt(
        f"{power}_{post_power_dir_name}/{tol}/{power}_{post_power_dir_name}_tol_{tol}_{metric_name}_{timestep}.csv",
        skiprows=1,
        delimiter=",",
        unpack=True,
    )
    counts, bin_edges = np.histogram(
        metrics, bins=np.linspace(-abs_plot_bound, abs_plot_bound, num_bins)
    )
    norm_counts = counts / counts.sum()
    fig, ax = plt.subplots()
    ax.stairs(norm_counts, bin_edges, fc=color, ec="black", lw=0.5, fill=True)
    ax.vlines(
        bin_edges[1:-1],
        ymin=0,
        ymax=np.maximum(norm_counts[:-1], norm_counts[1:]),
        color="black",
        lw=0.5,
    )
    ax.set_xlabel(metric_name)
    ax.set_ylabel("Frequency")
    plt.savefig(
        f"{power}_{post_power_dir_name}_tol_{tol}_{metric_name}_distribution.png",
        dpi=400,
    )
    plt.clf()


def parse_args():
    ap = ArgumentParser()
    ap.add_argument(
        "-t",
        "--tols",
        dest="tols",
        nargs="+",
        default=[0.1, 0.25, 0.5, 1, 2, 3, 4, 5, 10],
        help="The tolerances used to study multiphysics search. Default [0.1, 0.25, 0.5, 1, 2, 3, 4, 5, 10]",
    )
    ap.add_argument(
        "-p",
        "--powers",
        dest="powers",
        nargs="+",
        default=[10, 20],
        help="The reactor power in MW for each test case. Default [10, 20]",
    )
    return ap.parse_args()


if __name__ == "__main__":
    args = parse_args()
    main(args.tols, args.powers)
