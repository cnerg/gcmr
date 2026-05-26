import numpy as np
import matplotlib.pyplot as plt


def main():
    tols = [0.1, 0.25, 0.5, 1, 2, 3, 4, 5, 10]
    # fmt: off
    total_its = [208,192,173,161,152,137,136,130,120]  # critical solve and transfer but not including the critical distribution solves
    # fmt: on

    final_crit_drum_angles = []
    crit_drum_angle_convergence_dict = {}
    heat_source_rel_norm_convergence_dict = {}
    colors = ["C0","C1","C2","C3","C4","C5","C6","C7","C8"]
    for tol,color in zip(tols,colors):
        critical_value, heat_source_rel_norm = np.loadtxt(
            f"{tol}_reflective/openmc.csv",
            skiprows=1,
            delimiter=",",
            usecols=(1, 10),
            unpack=True,
        )
        final_crit_drum_angles.append(critical_value[-1])
        plot_drum_angle_converge_with_tol_band(
            critical_value, tol, color, f"{tol}_drum_angle_convergence"
        )
        crit_drum_angle_convergence_dict[tol] = critical_value
        heat_source_rel_norm_convergence_dict[tol] = heat_source_rel_norm

    plot_postprocessor_convergence(
        crit_drum_angle_convergence_dict,
        "Convergence of the Drum Angle",
        "Drum Angle Tolerance",
        "Critical Drum Angle",
        [90, 100, 110, 120, 130, 140],
        "drum_angle_conv_over_tols_line",
    )
    plot_postprocessor_convergence(
        crit_drum_angle_convergence_dict,
        "Convergence of the Drum Angle",
        "Drum Angle Tolerance",
        "Critical Drum Angle",
        [90, 100, 110, 120, 130, 140],
        "drum_angle_conv_over_tols",
        "o",
    )
    plot_postprocessor_convergence(
        heat_source_rel_norm_convergence_dict,
        "Convergence of the Heat Source",
        "Drum Angle Tolerance",
        "Heat Source Rel Norm From Previous Iteration",
        [0, 0.1, 0.2, 0.3],
        "heat_source_rel_norm_conv_over_tols",
    )
    plot_postprocessor_convergence(
        heat_source_rel_norm_convergence_dict,
        "Convergence of the Heat Source",
        "Drum Angle Tolerance",
        "Heat Source Rel Norm From Previous Iteration",
        [0, 1e-3, 1e-2, 1e-1],
        "heat_source_rel_norm_conv_over_tols_log",
        "o",
        ylog=True,
    )

    plot_tol_vs_metric(
        tols,
        total_its,
        "Total Iterations vs Drum Angle Convergence Tolerance",
        "Total Monte Carlo Search Iterations",
        [100, 125, 150, 175, 200, 225],
        "g",
        "tol_vs_total_its",
    )
    plot_tol_vs_metric(
        tols,
        final_crit_drum_angles,
        "Final Drum Angle vs Drum Angle Convergence Tolerance",
        "Final Drum Angle",
        [129, 130, 131, 132, 133],
        "b",
        "tol_vs_final_drum_angle",
        log_scale=False,
    )


def plot_drum_angle_converge_with_tol_band(crit_value_PP, tol, c, filebase):
    it_count = np.arange(len(crit_value_PP))
    plt.plot(it_count[1:], crit_value_PP[1:], f"-{c}o", markersize=3)
    plt.axhspan(crit_value_PP[-1]-tol,crit_value_PP[-1]+tol, color=c, alpha=0.2)
    plt.title(f"Drum Angle Convergence for Tolerance={tol}")
    plt.xlabel("Multiphysics Iteration")
    plt.xticks(it_count[1:])
    plt.yticks([100, 110, 120, 130, 140])
    plt.ylabel("Critical Drum Angle")
    plt.grid()
    plt.savefig(f"{filebase}.png", dpi=400)
    plt.clf()


def plot_postprocessor_convergence(
    PP_dict, title, legend_title, ylabel, yticks, filebase, marker="-o", ylog=False
):
    for tol, PP_vals in PP_dict.items():
        it_count = np.arange(len(PP_vals))
        plt.plot(it_count[1:], PP_vals[1:], marker, markersize=3, label=tol)
    plt.title(title)
    plt.xlabel("Multiphysics Iteration")
    plt.xticks(it_count[1:])
    plt.yticks(yticks)
    plt.ylabel(ylabel)
    if ylog:
        plt.yscale("log")
    plt.legend(ncols=2, title=legend_title)
    plt.grid()
    plt.savefig(f"{filebase}.png", dpi=400)
    plt.clf()


def plot_tol_vs_metric(
    tols, metric, title, ylabel, yticks, c, filebase, log_scale=True
):
    plt.plot(tols, metric, f"{c}o")
    plt.title(title)
    plt.xlabel("Absolute Tolerance on Drum Angle")
    if log_scale:
        plt.xscale("log")
        plt.xticks(tols)
    plt.yticks(yticks)
    plt.ylabel(ylabel)
    plt.grid()
    plt.savefig(f"{filebase}.png", dpi=400)
    plt.clf()


if __name__ == "__main__":
    main()
