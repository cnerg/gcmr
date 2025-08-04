import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import csv

regions = [0,0.2,1.2,2.2,2.4]
elem_width = 2.4/36
def main():
    # plot THM VPPs
    plot_thm_VPP("T", "K","sixth_core_MOOSE_THM")
    plot_thm_VPP("T_wall", "K","sixth_core_MOOSE_THM")
    return


def plot_thm_VPP(vpp, y_units, file_base, max_it = 14, num_pipes = 440, nodal = False):
    thm_nodes = np.linspace(0,2.4,37)
    thm_centers = [0.5*(thm_nodes[i+1]+thm_nodes[i]) for i in range(len(thm_nodes)-1)]
    y_min = 1E12
    y_max = 0
    if(nodal):
        for pipe in range(num_pipes):
            df = pd.read_csv(f"solid_main_out_thm{pipe:03d}_{vpp}_{max_it:04d}.csv")
            data_keys = list(df.keys())
            for key in data_keys:
                plt.plot(thm_nodes,df[key],"-o", markersize=2, label=f"channel {pipe}")
                if(np.min(df[key])<y_min):
                    y_min = np.min(df[key])
                if(np.max(df[key])>y_max):
                    y_max = np.max(df[key])
        # plt.legend(ncol=3)
        plt.xlabel("z [m]")
        plt.xticks(regions)
        y_min = np.floor(y_min / 100) * 100
        y_max = np.ceil(y_max / 100) * 100
        y_ticks = np.linspace(y_min,y_max,5)
        plt.yticks(y_ticks)
        plt.ylabel(vpp.replace("_"," ") + f" [{y_units}]")
        plt.grid()
        plt.tight_layout()
        plt.savefig(f"{file_base}_{vpp}_all_pipes.png")
        plt.clf()
    else:
        for pipe in range(num_pipes):
            df = pd.read_csv(f"solid_main_out_thm{pipe:03d}_{vpp}_{max_it:04d}.csv")
            data_keys = list(df.keys())
            for key in data_keys:
                plt.plot(thm_centers,df[key],"o", markersize=2, label=f"channel {pipe}")
                if(np.min(df[key])<y_min):
                    y_min = np.min(df[key])
                if(np.max(df[key])>y_max):
                    y_max = np.max(df[key])
        # plt.legend(ncol=3)
        plt.xlabel("z [m]")
        plt.xticks(regions)
        y_min = np.floor(y_min / 100) * 100
        y_max = np.ceil(y_max / 100) * 100
        y_ticks = np.linspace(y_min,y_max,5)
        plt.yticks(y_ticks)
        plt.ylabel(vpp.replace("_"," ") + f" [{y_units}]")
        plt.grid()
        plt.tight_layout()
        plt.savefig(f"{file_base}_{vpp}_all_pipes.png")
        plt.clf()


if __name__ == "__main__":
    main()