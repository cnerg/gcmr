import openmc
import numpy as np
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_samples, silhouette_score
import colorcet as cc
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from argparse import ArgumentParser


def format_data_into_list_of_compact_features(
    heating_data, num_compacts, feature_columns
):
    formatted_data = []  # list of lists, list feature values for each fuel compact
    # length of outer list is number of fuel compacts
    # length of inner lists is number of features over which we apply clustering
    for compact in range(num_compacts):
        compact_tuple = (
            tuple()
        )  # tuple to contain the heating data for a given compact over each feature column
        for feature_column in feature_columns:
            compact_tuple += (heating_data[compact, feature_column],)
        formatted_data.append(list(compact_tuple))
    return formatted_data


def extract_heating_data(sp_filename, tally_name, num_compacts, num_layers):
    """
    This function takes a stateopoint filename with a given tally name and reshapes it so that
    the tally data is organized into a numpy array of shape num_compacts (rows) by num_layers
    (columns). Each "row" corresponds to the tally data for a given compact in each axial layer.

    Parameters
    ----------
    sp_filename : str, the name of the statepoint file
    tally_name :  str, the name of the tally (appearing in tallies.xml)
    num_compacts : int, the number of fuel compacts per layer
    num_layers= : int, the number of axial layers, default 10

    Returns
    -------
    means : np.ndarray, the tally means
    std_devs : np.array, the tally standard deviations
    """
    with openmc.StatePoint(sp_filename) as sp:
        # extract data from statepoint
        zt = sp.get_tally(name=tally_name)
        # get flattened array that is n_compacts * n_layers long
        means = zt.get_reshaped_data(value="mean")
        std_devs = zt.get_reshaped_data(value="std_dev")
        # reshape into num_compacts lists each of length num_layers
        means = means.reshape((num_compacts, num_layers))
        std_devs = std_devs.reshape((num_compacts, num_layers))

    return means, std_devs


def layer_bar_chart(
    layered_var_list, ylim, ylabel, title, fig_name, num_layers=10, bar_fmt_str="{:.0f}"
):
    """
    Creates a bar chart comparing an data among axial layers

    Parameters
    ----------
    layered_var_list : list of float, values for each layer's bar
    ylim : tuple of int, limits for y=axis plotting
    ylabel : str,
    title : str, title name
    fig_name : str, figure name
    num_layers : int, number of layers, default 10
    bar_fmt_str : str, format string for the number above the bar, default "{:.0f}"

    """
    if len(layered_var_list) != num_layers:
        raise ValueError(
            f"The number of layers in the variable {len(layered_var_list)} does not match the length provided {num_layers}"
        )

    layer_numbers = list(range(num_layers))
    fig, ax = plt.subplots()
    bar_container = ax.bar(layer_numbers, layered_var_list)
    ax.set_xticks(layer_numbers)
    ax.set_xlabel("Layer")
    ax.set(ylabel=ylabel, title=title, ylim=ylim)
    ax.bar_label(bar_container, fmt=bar_fmt_str)
    plt.savefig(fig_name)
    plt.clf()


def two_axis_cluster_plot(
    clusters1,
    cluster_metric1,
    clusters2,
    cluster_metric2,
    label1,
    line1_style,
    ylabel1,
    label2,
    line2_style,
    ylabel2,
    bbox_tuple,
    title,
    figname,
):
    fig, ax1 = plt.subplots()
    ax1.plot(clusters1, cluster_metric1, line1_style, label=label1)
    ax2 = ax1.twinx()
    ax2.plot(clusters2, cluster_metric2, line2_style, label=label2)
    ax1.set_xlabel("Number of Clusters")
    ax1.set_ylabel(ylabel1)
    ax2.set_ylabel(ylabel2)
    fig.legend(bbox_to_anchor=bbox_tuple)
    plt.title(title)
    plt.tight_layout()
    ax1.grid()
    plt.savefig(f"{figname}.png")
    plt.clf()


def main(num_compacts, num_layers, cluster_max, k):

    heating_layer_data, heating_layer_std_devs = extract_heating_data(
        "statepoint.150.h5", "zoning_tally", num_compacts, num_layers
    )

    mins = []
    maxs = []
    for layer in range(num_layers):
        mins.append(np.min(heating_layer_data[:, layer]))
        maxs.append(np.max(heating_layer_data[:, layer]))

    layer_bar_chart(
        mins,
        (0, 5000),
        "Heating [ev-cm/sp]",
        "Minimum Heating vs Layer",
        "layer_mins.png",
    )
    layer_bar_chart(
        maxs,
        (0, 22500),
        "Heating [ev-cm/sp]",
        "Maximum Heating vs Layer",
        "layer_maxs.png",
    )
    # format data so that each compact contains a list of its values over each feaeture
    first_layer = 1
    second_layer = 4
    formatted_data = format_data_into_list_of_compact_features(
        heating_layer_data, num_compacts, [first_layer, second_layer]
    )

    # k-means clustering
    cluster_sizes = range(2, cluster_max + 1)
    fits = []
    cluster_inertias = []
    cluster_silhouette_scores = []

    for cluster_size in cluster_sizes:
        model = KMeans(n_clusters=cluster_size, random_state=0).fit(formatted_data)
        fits.append(model)
        cluster_inertias.append(model.inertia_)
        cluster_silhouette_scores.append(
            silhouette_score(formatted_data, model.labels_, metric="euclidean")
        )

    inertia_rel_change = [
        (cluster_inertias[i + 1] - cluster_inertias[i]) / (cluster_inertias[i])
        for i in range(len(cluster_inertias) - 1)
    ]
    silhouette_rel_change = [
        (cluster_silhouette_scores[i + 1] - cluster_silhouette_scores[i])
        / (cluster_silhouette_scores[i])
        for i in range(len(cluster_silhouette_scores) - 1)
    ]

    # create "elbow" test to visualize optimal clustering
    two_axis_cluster_plot(
        cluster_sizes,
        cluster_inertias,
        cluster_sizes[1:],
        inertia_rel_change,
        "inertia",
        "-bo",
        "Cluster Inertia",
        "rel_iner_change",
        "-go",
        "Relative Difference From Last Inertia",
        (0.7, 0.5),
        "Elbow Test For Clustering",
        "cluster_size_vs_inertia",
    )

    # visualize silhouette scores
    two_axis_cluster_plot(
        cluster_sizes,
        cluster_silhouette_scores,
        cluster_sizes[1:],
        silhouette_rel_change,
        "silhouette",
        "-co",
        "Silhouette Score",
        "rel_sil_change",
        "-mo",
        "Relative Difference From Last Inertia",
        (0.7, 0.925),
        "Silhouette Score VS Cluster Size",
        "cluster_size_vs_silhouette_score",
    )

    # visualize silhouette scores and inertia
    two_axis_cluster_plot(
        cluster_sizes,
        cluster_silhouette_scores,
        cluster_sizes,
        cluster_inertias,
        "silhouette",
        "-ro",
        "Silhouette Score",
        "inertia",
        "-ko",
        "Cluster Inertia",
        (0.9, 0.9),
        "Silhouette Score and Inertia VS Cluster Size",
        "comparing_silhouette_and_inertia",
    )

    # if no k is selected, take the middle cluster value
    k_choice = cluster_max // 2 if k is None else k
    # visualize and save the clustering
    palette = cc.glasbey_dark
    cmap = ListedColormap(palette)
    power_layer_1 = [power_list[0] for power_list in formatted_data]
    power_layer_4 = [power_list[1] for power_list in formatted_data]
    plt.scatter(
        power_layer_1,
        power_layer_4,
        cmap=cmap,
        c=fits[k_choice].labels_,
    )
    plt.title(f"{k_choice} clusters")
    plt.xlabel(f"power in layer {first_layer}")
    plt.ylabel(f"power in layer {second_layer}")
    plt.grid(True, color="lightgrey", linestyle="-", linewidth=0.5)
    plt.tight_layout()
    plt.savefig("clustering_map.png")
    np.savetxt("clusters.txt", fits[k_choice].labels_, fmt="%d")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument(
        "-nc",
        "--num_compacts",
        dest="num_compacts",
        type=int,
        default=668,
        help="Number fuel compacts: default 668",
    )
    parser.add_argument(
        "-nl",
        "--num_layers",
        dest="num_layers",
        type=int,
        default=10,
        help="Number axial fuel layers: default 10",
    )
    parser.add_argument(
        "-m",
        "--cluster_max",
        dest="cmax",
        type=int,
        default=96,
        help="The max cluster size to try in k-means",
    )
    parser.add_argument(
        "-k",
        "--k_choice",
        dest="k",
        type=int,
        default=None,
        help="The choice of k clusters",
    )
    args = parser.parse_args()
    main(args.num_compacts, args.num_layers, args.cmax, args.k)
