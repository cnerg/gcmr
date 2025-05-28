import matplotlib.pyplot as plt
import csv
import numpy as np


def write_csv(xyz_tuple, filename):
    with open(filename, mode="w") as file:
        csvFile = csv.writer(file)
        csvFile.writerows(xyz_tuple)


def clean(vals, tol):
    clean_vals = []
    for v in vals:
        if -tol < v and v < tol:
            clean_vals.append(0.0)
        else:
            clean_vals.append(v)
    return clean_vals


def convert_small_floats_to_zero(filename):
    data = []
    with open(filename, mode="r") as file:
        csvFile = csv.reader(file)
        for lines in csvFile:
            data.append(tuple(lines))
    # grab vals from data
    x_vals = [float(u[0]) for u in data]
    y_vals = [float(u[1]) for u in data]
    z_vals = [float(u[2]) for u in data]

    clean_x = clean(x_vals, 1e-14)
    clean_y = clean(y_vals, 1e-14)
    clean_z = clean(z_vals, 1e-14)

    clean_data = zip(clean_x, clean_y, clean_z)
    write_csv(clean_data, "full_core_coolant_channel_positions.txt")


def check_slope_constraint(points, slope, discrim):
    """
    Reduces a set of points to those which are located either
    above or below (inclusive) of a line with a given slope that
    passes through the origin

    Parameters
    __________
    points -  list of tuples of (u,v) coordinates
    slope - float representing a line's slope
    discrim - string, either "above" or "below" to determine if the points (inclusive) above or below the line should be kept

    Returns
    ______
    list of tuples corresponding to points that satisfy the selection criteria
    """
    if discrim not in ["above", "below"]:
        raise ValueError(
            f"The discriminator {discrim} was passed but it must either be above or below"
        )

    valid_points = []
    for u, v in points:
        match discrim:
            case "above":
                if v >= slope * u:
                    valid_points.append((u, v))
            case "below":
                if v <= slope * u:
                    valid_points.append((u, v))
    return valid_points


def constrain_by_u_value(points, x_val, discrim):
    """
    Reduces a set of points by eliminating all values above or below a certain
    u value. This function exists because a line discriminating by u value
    would need an infinite slope for check_slope_constraint's formulation


    Parameters
    __________
    points -  list of tuples of (u,v) coordinates
    x_val - float representing the x_val to compare
    discrim - string, either "above" or "below" to determine if the points (inclusive) above or below the line x=x_val should be kept
    Returns
    ______
    list of tuples corresponding to points that satisfy the selection criteria
    """
    if discrim not in ["above", "below"]:
        raise ValueError(
            f"The discriminator {discrim} was passed but it must either be above or below"
        )
    valid_points = []
    for x, y in points:
        match discrim:
            case "above":
                if x >= x_val:
                    valid_points.append((x, y))
            case "below":
                if x <= x_val:
                    valid_points.append((x, y))
    return valid_points


def restrict_points_between_lines(
    points,
    slope_discriminator_tuple_list,
    constrain_u=False,
    u_constraint=0.0,
    u_discrim=None,
):
    """
    Takes a set of points and returns the subset of points between two
    lines that pass through the origin
    Parameters
    _________
    points - a list of tuples of points within a plane (u,v)
    slope_discriminator_tuple_list - a list of (float,string) tuples that correspond to individual lines and discriminators

    Returns
    ______
    list of tuples corresponding to points that satisfy all selection criteria
    """

    valid_points = points
    if constrain_u:
        valid_points = constrain_by_u_value(valid_points, u_constraint, u_discrim)
    for slope, discrim in slope_discriminator_tuple_list:
        valid_points = check_slope_constraint(valid_points, slope, discrim)

    return valid_points


def main():
    # clean input file to remove small floating point zeros
    convert_small_floats_to_zero("coolant_channel_positions.txt")

    # store lines as tuples
    data = []
    with open("full_core_coolant_channel_positions.txt", mode="r") as file:
        csvFile = csv.reader(file)
        for lines in csvFile:
            data.append(tuple(lines))

    # grab vals from data
    x_vals = [float(u[0]) for u in data]
    y_vals = [float(u[1]) for u in data]
    z_vals = [float(u[2]) for u in data]

    one_sixth_vals = restrict_points_between_lines(
        zip(x_vals, z_vals),
        [(np.sqrt(3) / 3, "above")],
        True,
        0.0,
        "above",
    )
    sixth_x = [sv[0] for sv in one_sixth_vals]
    sixth_y = [0.0 for sv in one_sixth_vals]
    sixth_z = [sv[1] for sv in one_sixth_vals]

    sixth_data = zip(sixth_x, sixth_y, sixth_z)
    write_csv(sixth_data, "one_sixth_coolant_channel_positions.txt")

    # plot all points
    fig = plt.figure()
    ax = fig.add_subplot()
    plt.plot(x_vals, z_vals, "bo", markersize=2)  # xz plane plotting
    plt.xlabel("x [m]")
    plt.ylabel("z [m]")
    # plt.xlim([-1.25, 1.25])
    # plt.ylim([-1.25, 1.25])
    plt.xlim([-1.05, 1.05])
    plt.ylim([-1.05, 1.05])
    plt.title("coolant channel positions")
    ax.set_aspect(1.0 / ax.get_data_ratio(), adjustable="box")
    plt.savefig("points.png")
    plt.clf()

    fig = plt.figure()
    ax = fig.add_subplot()
    plt.plot(sixth_x, sixth_z, "bo", markersize=2)  # xz plane plotting
    plt.xlabel("x [m]")
    plt.ylabel("z [m]")
    plt.xlim([-0.05, 1.05])
    plt.ylim([-0.05, 1.05])
    plt.title(r"$\frac{1}{6}$th coolant channel positions")
    ax.set_aspect(1.0 / ax.get_data_ratio(), adjustable="box")
    plt.savefig("one_sixth_points.png")


if __name__ == "__main__":
    main()
