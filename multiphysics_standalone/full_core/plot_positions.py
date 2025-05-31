import matplotlib.pyplot as plt
import csv
import numpy as np
import json

epsilon = 0.003  # m use coolant channel radius for tolerance on positions for selection


def read_positions(filename, position_name):

    with open(filename, "r") as json_file:
        data = json.load(json_file)

    # position_data is a list of dictionaries with keys "x","y","z" and float values
    position_data = data["time_steps"][0][position_name][
        "positions_1d"
    ]  # first key returns a list so we need to access the 0-index

    positions = np.ndarray((len(position_data), 3), dtype=float)

    for pos_idx, position in enumerate(position_data):
        positions[pos_idx, :] = np.round(
            [position["x"], position["y"], position["z"]], decimals=12
        )

    return positions


def constrain_by_slope(points, indep_idx, dep_idx, slope, select_above):
    """
    Reduces a set of points to those which are located either above or below
    (inclusive) of a line with a given slope that passes through the origin

    The constraint line would be defined as points[dep_idx] = slope * points[indep_idx]

    Parameters
    __________
    points :  list of tuples of (x,y,z) coordinates
    indep_idx : the index in the point corresponding to the independent variable: 0 (x), 1 (y), or 2 (z)
    dep_idx : the index in the point corresponding to the dependent variable:  0 (x), 1 (y), or 2 (z)
    slope : float representing a line's slope
    select_above : bool: when true, keep points on or above the line. when false, keep points on or below the line

    Returns
    ______
    list of point tuples corresponding that satisfy the selection criteria
    """
    if indep_idx == dep_idx:
        raise ValueError(
            f"You've defined a constraint using the same variable for the indep_idx ({indep_idx}) and the dep_idx ({dep_idx})"
        )

    valid_points = []
    for point in points:
        if select_above and point[dep_idx] >= slope * point[indep_idx] - epsilon:
            valid_points.append(point)
        if not select_above and point[dep_idx] <= slope * point[indep_idx] + epsilon:
            valid_points.append(point)
    return np.array(valid_points)


def constrain_by_value(points, dim_idx, value, select_above):
    """
    Reduces a set of points by selecting all points with one
    of the dimensions above or below a certain value.

    Parameters
    __________
    points : list of tuples of (x,y,z) coordinates
    dim_idx : the index corresponding to the dimension to constrain:  0 (x), 1 (y), or 2 (z)
    value : float representing the value to compare against
    select_above : bool: when true, keep points on or above value. when false, keep points on or below value
    Returns
    ______
    list of point tuples corresponding that satisfy the selection criteria
    """

    valid_points = []
    for point in points:
        if select_above and point[dim_idx] >= value - epsilon:
            valid_points.append(point)
        if not select_above and point[dim_idx] <= value + epsilon:
            valid_points.append(point)

    return np.array(valid_points)


def restrict_points_between_lines(
    points, slope_discriminator_tuple_list, indep_idx, dep_idx, u_constraint=None
):
    """
    Takes a set of points and returns the subset of points between two
    lines that pass through the origin
    Parameters
    _________
    points : list of tuples of points within a plane (u,v)
    slope_discriminator_tuple_list : a list of (float,bool) tuples that correspond to individual lines and selection booleans
    u_constraint : a tuple of (dimension, threshold, above/below boolean) to define an axis-aligned constraint (default: None - don't do anything)

    Returns
    ______
    list of tuples corresponding to points that satisfy all selection criteria
    """
    valid_points = points

    if any(len(tup) != 2 for tup in slope_discriminator_tuple_list):
        raise TypeError(
            "At least one tuple in the tuple list does not contain two items: (slope, bool)"
        )
    if any(not isinstance(tup[1], bool) for tup in slope_discriminator_tuple_list):
        raise TypeError("One of the select_above provided was not a boolean")
    if u_constraint:
        dim_idx = u_constraint[0]
        value = u_constraint[1]
        select_above = u_constraint[2]
        if dim_idx not in [0, 1, 2]:
            raise ValueError(f"You supplied an index {dim_idx} that was not 0, 1, or 2")
        if not isinstance(value, (int, float)):
            raise TypeError(
                f"You supplied a constraint {value} but should supply a numeric value of type int or float"
            )
        if not isinstance(select_above, bool):
            raise TypeError(
                f"The discriminator passed was not a boolean. Please provide True to select points above {value} or False to select points below {value}"
            )
        valid_points = constrain_by_value(valid_points, dim_idx, value, select_above)

    for slope, select_above in slope_discriminator_tuple_list:
        valid_points = constrain_by_slope(
            valid_points, indep_idx, dep_idx, slope, select_above
        )

    return valid_points


def main():
    # clean input file to remove small floating point zeros
    positions = read_positions("coolant_channel_positions.json", "align_for_y_flow")
    np.savetxt(
        "full_core_coolant_channel_positions.txt",
        positions,
        fmt="%1.10f",
        delimiter=",",
    )
    indep_idx = 0
    dep_idx = 2
    one_sixth_positions = restrict_points_between_lines(
        positions, [(np.sqrt(3) / 3, True)], indep_idx, dep_idx, (0, 0.0, True)
    )  # discrim by -coolant_channel_radius to prevent any on x=0 from being excluded
    np.savetxt(
        "one_sixth_coolant_channel_positions.txt",
        one_sixth_positions,
        fmt="%1.10f",
        delimiter=",",
    )

    for points, title, xlim, ylim, filename in zip(
        [positions, one_sixth_positions],
        ["full", r"$\frac{1}{6}$th"],
        [[-1.05, 1.05], [-0.05, 1.05]],
        [[-1.05, 1.05], [-0.05, 1.05]],
        ["points", "one_sixth_points"],
    ):
        fig = plt.figure()
        ax = fig.add_subplot()
        plt.plot(
            points[:, indep_idx], points[:, dep_idx], "bo", markersize=2
        )  # xz plane plotting
        plt.xlim(xlim)
        plt.ylim(ylim)
        plt.xlabel("x [m]")
        plt.ylabel("z [m]")
        plt.grid()
        plt.title(f"{title} core coolant channel positions")
        ax.set_aspect(1.0 / ax.get_data_ratio(), adjustable="box")
        plt.savefig(f"{filename}.png", dpi=500)
        plt.clf()


if __name__ == "__main__":
    main()
