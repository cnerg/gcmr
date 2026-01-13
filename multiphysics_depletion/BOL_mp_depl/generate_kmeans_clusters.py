import openmc
import numpy as np
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_samples, silhouette_score
import colorcet as cc
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from argparse import ArgumentParser
from pathlib import Path


def extract_heating_data(sp_filename, tally_name, num_compacts, num_layers):
    """
    This function takes a stateopoint filename with a given tally name and reshapes it so that
    the tally data is organized into a numpy array of shape num_compacts (rows) by num_layers
    (columns). Each "row" corresponds to the tally data for a given compact in each axial layer.

    Parameters
    ----------
    sp_filename: str, the name of the statepoint file
    tally_name:  str, the name of the tally (appearing in tallies.xml)
    num_compacts: int, the number of fuel compacts per layer
    num_layers: int, the number of axial layers

    Returns
    -------
    means: np.ndarray, the tally means
    std_devs: np.array, the tally standard deviations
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


def create_drum_data_dict(
    angles, num_compacts, num_layers, statepoint_name="statepoint.150.h5"
):
    """
    Collects the drum angle data from each simulation statepoint file
    into a dictionary that has the mean and standard deviation returned
    by the extract_heating_data function.

    Parameters
    ----------
    angles: list of str, the angles to collect statepoint tally data from
    num_compacts: int, the number of fuel compacts per layer
    num_layers: int, the number of axial layers
    statepoint_name: str, the name of the statepoint file in the angle directory

    Returns
    -------
    drum_angle_heating_data: dict, drum angle key that points to the mean/std tally data of that simulation
    """
    drum_angle_heating_data = {}
    BOL_mp_depl_path = Path(__file__).parent
    for angle in angles:
        statepoint_path = BOL_mp_depl_path / angle / statepoint_name
        if statepoint_path.is_file():
            drum_angle_heating_data[angle] = extract_heating_data(
                statepoint_path, "zoning_tally", num_compacts, num_layers
            )
        else:
            print(
                f"Warning: You specified to include data from {statepoint_path}"
                f" but there was no statepoint file, so data from {angle} was not included."
            )
    return drum_angle_heating_data


def plot_fuel_pin_axial_power(
    drum_angle_heating_data, angle, num_compacts, num_layers, compact_number=None
):
    """
    Given a specific compact number, this function plots the axial power density. If no
    compact is specified (by number), it plots compacts assuming that there are
    num_compacts in total. The comapct ordering has to do with the tally data structure
    and is not the same as the cell instance.

    drum_angle_heating_data: dict, data fo
    angle: str, drum rotation angle to visualize
    num_compacts: int, the number of fuel compacts per layer
    num_layers: int, the number of axial layers
    compact_number: int, the compact number corresponding to the order in which they appear from the statepoint
    """
    drum_angle_means, _ = drum_angle_heating_data[angle]
    layer_numbers = list(range(num_layers))
    if compact_number is not None:
        plt.plot(
            layer_numbers,
            drum_angle_means[compact_number, :],
            marker="o",
            markersize=4,
        )
        plt.xlabel("Axial Layer")
        plt.ylabel("Power Density")
        plt.title(f"Compact {compact_number} Axial Power Density")
        plt.savefig(f"drum_{angle}_compact_{compact_number}_axial_power.png")
    else:
        for comapct in range(num_compacts):
            plt.plot(
                layer_numbers,
                drum_angle_means[comapct, :],
                marker="o",
                markersize=4,
            )
        plt.xlabel("Axial Layer")
        plt.ylabel("Power Density")
        plt.title(f"All Compacts Axial Power Density")
        plt.savefig(f"drum_{angle}_all_compacts_axial_power.png")


def plot_tally_data_at_layer_over_angles(
    drum_angle_heating_data, angle_strs, num_compacts, feature_layer
):
    """
    Plots a specific layer from each drum angle

    heating_data: dict, dictionary of heating data over each angle
    angle_strs: list str, the angles over which to plot
    num_compacts: int, the number of fuel compacts per layer
    feature_layer: int, the layer from each drum angle to plot
    """
    pin_number = np.linspace(0, num_compacts - 1, num_compacts)
    for angle in angle_strs:
        curr_angle_means, _ = drum_angle_heating_data[angle]
        curr_drum_angle_feature_layer = curr_angle_means[:, feature_layer]
        plt.plot(
            pin_number,
            curr_drum_angle_feature_layer,
            marker="o",
            markersize=4,
            linestyle="None",
            label=angle,
        )
    plt.xlabel("Pin Number")
    plt.ylabel("Power Density")
    plt.yticks(np.linspace(0, 25000, 11))
    plt.legend(ncols=2, fontsize="x-small")
    plt.title(f"Layer {feature_layer} Power Density Across All Drum Angles")
    plt.tight_layout()
    plt.savefig(f"layer_{feature_layer}_all_angles.png")
    plt.clf()


def plot_tally_data_over_all_layers(heating_data, angle, num_compacts, num_layers):
    """
    Plot all layers for a given statepoint

    heating_data: dict, dictionary of heating data over each angle
    angle: str, the angle to plot data from
    num_compacts: int, the number of fuel compacts per layer
    num_layers: int, the number of axial layers
    """
    drum_means, _ = heating_data[angle]
    pin_number = np.linspace(0, num_compacts - 1, num_compacts)
    for layer in range(num_layers):
        plt.plot(
            pin_number,
            drum_means[:, layer],
            marker="o",
            markersize=4,
            linestyle="None",
            label=layer,
        )
    plt.yticks(np.linspace(0, 25000, 11))
    plt.xlabel("Pin Number")
    plt.ylabel("Power Density")
    plt.legend(ncols=4, fontsize="x-small")
    plt.title(f"Power Density Each Layer for Drum {angle}")
    plt.savefig(f"all_layers_drum_{angle}.png")
    plt.clf()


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
    xticks,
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
    """
    Plots two cluster metric quantieis that are, in the most general case, each with their own clustering

    clusters1: list, The cluster sizes for metric 1
    cluster_metric1: list, The first metric as a funciton of cluter size
    clusters2: list, The cluster sizes for metric 2
    cluster_metric2: list, The second metric as a funciton of cluter size
    xticks: ticks to use on the axis representing the clusters
    label1: label of metric 1 for legend
    line1_style: line style for metric 1
    ylabel1: y-axis label for metric 1
    label2: label of metric 2 for legend
    line2_style: line style for metric 2
    ylabel2: y-axis label for metric 2
    bbox_tuple: tuple of positions to anchor the legend
    title: title of plot
    figname: filename to save figure
    """
    fig, ax1 = plt.subplots()
    ax1.plot(clusters1, cluster_metric1, line1_style, label=label1)
    ax2 = ax1.twinx()
    ax2.plot(clusters2, cluster_metric2, line2_style, label=label2)
    ax1.set_xlabel("Number of Clusters")
    ax1.set_ylabel(ylabel1)
    ax2.set_ylabel(ylabel2)
    fig.legend(bbox_to_anchor=bbox_tuple)
    plt.xticks(xticks)
    plt.title(title)
    plt.tight_layout()
    ax1.grid()
    plt.savefig(f"{figname}.png")
    plt.clf()


def visualize_clustering_across_two_features(
    first_feature_column,
    second_feature_column,
    feature_layer,
    first_feature_name,
    second_feature_name,
    k_choice,
    cmap,
    color_list,
):
    """
    Visualizes a 2D slice of the full clustering for k-clusters.

    first_feature_column: first column of the numpy array of data to visualize
    second_feature_column: second column of the numpy array of data to visualize
    feature_layer: Description
    first_feature_name: str, name of the first feature
    second_feature_name: str, name of the second feature
    k_choice: the number of clusters to visualize
    cmap: colorcet ListedColormap, the colormap to use for visualizing the clusters
    color_list: list of int, the cluster id that is used to assign a color for every point in a cluster
    """
    plt.scatter(
        first_feature_column,
        second_feature_column,
        s=4,
        cmap=cmap,
        c=color_list,
    )
    plt.title(f"{k_choice} clusters")
    plt.xticks(np.linspace(0, 25000, 11))
    plt.yticks(np.linspace(0, 25000, 11))
    plt.xlabel(f"Power in Layer {feature_layer} {first_feature_name}")
    plt.ylabel(f"Power in Layer {feature_layer} {second_feature_name}")
    plt.grid(True, color="lightgrey", linestyle="-", linewidth=0.5)
    plt.tight_layout()
    plt.savefig(
        f"clustering_map_{k_choice}_clusters_{first_feature_name.replace(' ', '_')}_{second_feature_name.replace(' ', '_')}.png"
    )
    plt.clf()


# based on scikit example:
# https://scikit-learn.org/stable/auto_examples/cluster/plot_kmeans_silhouette_analysis.html
def visualize_silhoutte_weights(
    clusterer,
    num_clusters,
    feature_data,
):
    """
    This method visualizes the silhoutte mean distributions for a clustering and is heavily
    borrowed from the linked sci-kit article above.

    clusterer: sklearn.cluster.KMeans object
    num_clusters: int, the number of clusters to use
    feature_data: numpy ndarray, set of data points each with the same number of features
    """
    fig, ax = plt.subplots()
    fig.set_size_inches(8, 10)
    # The (num_clusters+1)*10 is for inserting blank space between silhouette
    # plots of individual clusters, to demarcate them clearly.
    ax.set_ylim([0, len(feature_data) + (num_clusters + 1) * 10])
    # TODO learn about predict
    cluster_labels_fit_predict = clusterer.fit_predict(feature_data)

    # The silhouette_score gives the average value for all the samples.
    # This gives a perspective into the density and separation of the formed
    # clusters
    silhouette_avg = silhouette_score(feature_data, cluster_labels_fit_predict)
    print(
        "For num_clusters =",
        num_clusters,
        "The average silhouette_score is :",
        silhouette_avg,
    )

    # Compute the silhouette scores for each sample
    sample_silhouette_values = silhouette_samples(
        feature_data, cluster_labels_fit_predict
    )

    y_lower = 10
    for i in range(num_clusters):
        # Aggregate the silhouette scores for samples belonging to
        # cluster i, and sort them
        ith_cluster_silhouette_values = sample_silhouette_values[
            cluster_labels_fit_predict == i
        ]

        ith_cluster_silhouette_values.sort()

        size_cluster_i = ith_cluster_silhouette_values.shape[0]
        y_upper = y_lower + size_cluster_i

        color = cc.glasbey_dark[i]
        ax.fill_betweenx(
            np.arange(y_lower, y_upper),
            0,
            ith_cluster_silhouette_values,
            facecolor=color,
            edgecolor=color,
            alpha=0.7,
        )

        # Label the silhouette plots with their cluster numbers at the middle
        ax.text(-0.05, y_lower + 0.5 * size_cluster_i, str(i))

        # Compute the new y_lower for next plot
        y_lower = y_upper + 10  # 10 for the 0 samples

    ax.set_title(f"KMeans Silhouette Analysis for {num_clusters} Clusters")
    ax.set_xlabel("The silhouette coefficient values")
    ax.set_ylabel("Cluster label")

    # The vertical line for average silhouette score of all the values
    ax.axvline(x=silhouette_avg, color="red", linestyle="--")

    ax.set_yticks([])  # Clear the yaxis labels / ticks
    ax.set_xticks([-0.25, 0, 0.25, 0.5, 0.75])
    plt.grid(True, axis="x", color="lightgrey", linestyle="-", linewidth=0.5)
    plt.tight_layout()
    plt.savefig(f"{num_clusters}_clusters_silhoutte_weight_viz.png")
    plt.clf()
    plt.close()


def main(num_compacts, num_layers, feature_layer, cluster_max, k):
    """
    This function is responsible for loading the tally data and then visualizing all KMeans
    clusterings between 2 and a specified clust_max. If a specific number of clusters (k)
    is provided, it will generate three 2D slices of the clusterings using the following
    groupings of features: 0-90, 0-180, and 90-180. If a k is not specified, it will produce
    the clustering slices with k=cluster_max//2.

    num_compacts: int, the number of fuel compacts per layer
    num_layers: int, the number of axial layers
    feature_layer: int, the axial layer to use from each drum angle (0-indexed)
    cluster_max: The largest number of clusters to generate data for
    k: The choice of k to generate the three 2D slices
    """
    # dictinoary where the key is the control drum angle and the value is the mean/std dev tuple of data for the entire system
    drum_angle_heating_data = {}
    angles = np.linspace(0, 180, 7, dtype=int)
    angle_strs = [str(angle) for angle in angles]

    drum_angle_heating_data = create_drum_data_dict(
        angle_strs, num_compacts, num_layers, statepoint_name="statepoint.150.h5"
    )

    # for each possible layer, generate a plot comparing all angles
    for layer in range(num_layers):
        plot_tally_data_at_layer_over_angles(
            drum_angle_heating_data, angle_strs, num_compacts, layer
        )
    # for each angle, generate a plot comparing all layers
    for angle in angle_strs:
        plot_tally_data_over_all_layers(
            drum_angle_heating_data, angle, num_compacts, num_layers
        )

    # organize into feature data: each row is an individual fuel pin, each column is a specific drum angle
    feature_data = np.zeros((668, 7))
    for angle_idx, angle in enumerate(angle_strs):
        drum_angle_means, _ = drum_angle_heating_data[angle]
        feature_data[:, angle_idx] = drum_angle_means[:, feature_layer]
    np.savetxt("feature_data.txt", feature_data)

    # k-means clustering
    num_clusters_list = list(range(2, cluster_max + 1))
    k_choice = cluster_max // 2 if k is None else k
    fits = []
    fit_offset = 2  # fits[0] corresponds to k=2, fit_idx = k_choice - 2
    # if no k is specified, take the middle cluster value
    cluster_inertias = np.array([])
    cluster_silhouette_scores = np.array([])

    for num_clusters in num_clusters_list:
        clusterer = KMeans(n_clusters=num_clusters, random_state=0)
        cluster_fit = clusterer.fit(feature_data)
        fits.append(cluster_fit)
        visualize_silhoutte_weights(clusterer, num_clusters, feature_data)
        cluster_inertias = np.append(cluster_inertias, cluster_fit.inertia_)
        cluster_silhouette_scores = np.append(
            cluster_silhouette_scores,
            silhouette_score(feature_data, cluster_fit.labels_, metric="euclidean"),
        )

    inertia_rel_change = cluster_inertias[1:] / cluster_inertias[:-1] - 1
    silhouette_rel_change = (
        cluster_silhouette_scores[1:] / cluster_silhouette_scores[:-1] - 1
    )

    cluster_ticks = np.linspace(0, cluster_max, 11)
    # create "elbow" test to visualize optimal clustering
    two_axis_cluster_plot(
        num_clusters_list,
        cluster_inertias,
        num_clusters_list[1:],
        inertia_rel_change,
        cluster_ticks,
        "inertia",
        "-bo",
        "Cluster Inertia",
        "rel_iner_change",
        "-go",
        "Relative Difference From Last Inertia",
        (0.7, 0.5),
        "Elbow Test For Clustering",
        "num_clusters_vs_inertia",
    )

    # visualize silhouette scores
    two_axis_cluster_plot(
        num_clusters_list,
        cluster_silhouette_scores,
        num_clusters_list[1:],
        silhouette_rel_change,
        cluster_ticks,
        "silhouette",
        "-co",
        "Silhouette Score",
        "rel_sil_change",
        "-mo",
        "Relative Difference From Last Inertia",
        (0.7, 0.925),
        "Silhouette Score VS Cluster Size",
        "num_clusters_vs_silhouette_score",
    )

    # visualize silhouette scores and inertia
    two_axis_cluster_plot(
        num_clusters_list,
        cluster_silhouette_scores,
        num_clusters_list,
        cluster_inertias,
        cluster_ticks,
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

    column_tuples = [(0, 3), (0, 6), (3, 6)]
    feature_name_tuples = [
        (
            "Drum 0",
            "Drum 90",
        ),
        (
            "Drum 0",
            "Drum 180",
        ),
        (
            "Drum 90",
            "Drum 180",
        ),
    ]
    cmap = ListedColormap(cc.glasbey_dark)
    # visualize 2D slices of the 7D data
    for column_tup, feature_name_tup in zip(column_tuples, feature_name_tuples):
        visualize_clustering_across_two_features(
            feature_data[:, column_tup[0]],
            feature_data[:, column_tup[1]],
            feature_layer,
            feature_name_tup[0],
            feature_name_tup[1],
            k_choice,
            cmap,
            fits[k_choice - fit_offset].labels_,
        )
    np.savetxt("clusters.txt", fits[k_choice - fit_offset].labels_, fmt="%d")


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
        "-l",
        "--feature_layer",
        dest="feature_layer",
        type=int,
        default=4,
        help="The layer from each case to use as the drum angle feature data: default to the fifth layer (zero indexed, so l=4) ",
    )
    parser.add_argument(
        "-m",
        "--cluster_max",
        dest="cmax",
        type=int,
        default=50,
        help="The max cluster size to try in k-means",
    )
    parser.add_argument(
        "-k",
        "--k_choice",
        dest="k",
        type=int,
        default=None,
        help="Number of clusters saved in final k-mean clustering",
    )
    args = parser.parse_args()
    main(args.num_compacts, args.num_layers, args.feature_layer, args.cmax, args.k)
