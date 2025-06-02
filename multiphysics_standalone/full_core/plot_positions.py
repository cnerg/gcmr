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


def constrain_by_slope(points, constraint):
    """
    Reduces a set of points to those which are located either above or below
    (inclusive) of a line with a given slope that passes through the origin

    The constraint line would be defined as points[dep_idx] = slope * points[indep_idx]

    Parameters
    __________
    points :  list of tuples of (x,y,z) coordinates
    constraint : a tuple with 4 members
        indep_idx : the index in the point corresponding to the independent variable: 0 (x), 1 (y), or 2 (z)
        dep_idx : the index in the point corresponding to the dependent variable:  0 (x), 1 (y), or 2 (z)
        slope : float representing a line's slope
        select_above : bool: when true, keep points on or above the line. when false, keep points on or below the line

    Returns
    ______
    list of point tuples corresponding that satisfy the selection criteria
    """

    if len(constraint) < 4:
        raise ValueError(f"A constraint must contain an index "
                         "for the independent variable, and index "
                         "for the dependent variable, "
                         "a slope value, and a "
                         "Boolean indicating whether to select above "
                         "the threshold")


    indep_idx, dep_idx, slope, select_above = constraint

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


def constrain_by_value(points, constraint):
    """
    Reduces a set of points by selecting all points with one
    of the dimensions above or below a certain value.

    Parameters
    __________
    points : list of tuples of (x,y,z) coordinates
    constraint : a tuple containing three members:
        dim_idx : the index corresponding to the dimension to constrain:  0 (x), 1 (y), or 2 (z)
        value : float representing the value to compare against
        select_above : bool: when true, keep points on or above value. when false, keep points on or below value
  
    Returns
    ______
    list of point tuples corresponding that satisfy the selection criteria
    """

    if len(constraint) < 3:
        raise ValueError(f"A constraint must contain a dimension "
                         "index and a threshold value, and a "
                         "Boolean indicating whether to select above "
                         "the threshold")

    dim_idx, value, select_above = constraint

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

    valid_points = []
    for point in points:
        if select_above and point[dim_idx] >= value - epsilon:
            valid_points.append(point)
        if not select_above and point[dim_idx] <= value + epsilon:
            valid_points.append(point)

    return np.array(valid_points)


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

    one_sixth_slope_constraint = (indep_idx, dep_idx, np.sqrt(3)/3, True)
    one_sixth_yaxis_constraint = (0, 0.0, True)

    one_sixth_positions = constrain_by_slope(positions, one_sixth_slope_constraint)
    one_sixth_positions = constrain_by_value(one_sixth_positions, one_sixth_yaxis_constraint)

    np.savetxt(
        "one_sixth_coolant_channel_positions.txt",
        one_sixth_positions,
        fmt="%1.10f",
        delimiter=",",
    )

    for points, title, lims, filename in zip(
        [positions, one_sixth_positions],
        ["full", r"$\frac{1}{6}$th"],
        [[-1.05, 1.05], [-0.05, 1.05]],
        ["points", "one_sixth_points"],
    ):
        fig = plt.figure()
        ax = fig.add_subplot()
        plt.plot(
            points[:, indep_idx], points[:, dep_idx], "bo", markersize=2
        )  # xz plane plotting
        plt.xlim(lims)
        plt.ylim(lims)
        plt.xlabel("x [m]")
        plt.ylabel("z [m]")
        plt.grid()
        plt.title(f"{title} core coolant channel positions")
        ax.set_aspect(1.0 / ax.get_data_ratio(), adjustable="box")
        plt.savefig(f"{filename}.png", dpi=500)
        plt.clf()


if __name__ == "__main__":
    main()
