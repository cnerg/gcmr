import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import csv
import common_input as specs


regions = [
    0,
    specs.refl_height,
    specs.refl_height + specs.active_height / 2,
    specs.refl_height + specs.active_height,
    specs.refl_height + specs.active_height + specs.refl_height,
]


def main():
    # plot THM VPPs
    plot_thm_VPP("T", "K", "sixth_core_MOOSE_THM")
    plot_thm_VPP("T_wall", "K", "sixth_core_MOOSE_THM")
    return


def plot_thm_VPP(vpp, y_units, file_base, max_it=14, num_pipes=440, nodal=False):
    thm_nodes = np.linspace(
        0,
        specs.refl_height * 2 + specs.active_height,
        specs.n_refl_layers * 2 + specs.n_active_layers + 1,
    )
    thm_centers = 0.5 * (thm_nodes[1:] + thm_nodes[:-1])
    y_min = 1e12
    y_max = 0
    if nodal:
        axial_points = thm_nodes
    else:
        axial_points = thm_centers
    for pipe in range(num_pipes):
        df = pd.read_csv(f"solid_main_out_thm{pipe:03d}_{vpp}_{max_it:04d}.csv")
        data_keys = list(df.keys())
        for key in data_keys:
            plt.plot(axial_points, df[key], "o", markersize=2, label=f"channel {pipe}")
            y_min = min(np.min(df[key]), y_min)
            y_max = max(np.max(df[key]), y_max)
    # plt.legend(ncol=3)
    plt.xlabel("z [m]")
    plt.xticks(regions)
    y_min = np.floor(y_min / 100) * 100
    y_max = np.ceil(y_max / 100) * 100
    y_ticks = np.linspace(y_min, y_max, 5)
    plt.yticks(y_ticks)
    plt.ylabel(vpp.replace("_", " ") + f" [{y_units}]")
    plt.grid()
    plt.tight_layout()
    plt.savefig(f"{file_base}_{vpp}_all_pipes.png")
    plt.clf()


if __name__ == "__main__":
    main()
