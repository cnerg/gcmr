import csv
from argparse import ArgumentParser
from pathlib import Path


def read_table(fh, first_separator):
    """
    Read a complete Brent search table, including both valid and invalid tables
    Store the first separator, header, second separator, and remaining table rows

    Parameters
    ----------
    fh : file object, input file containing Brent search tables
    first_separator : str, first separator line already read from input file

    Returns
    -------
    table : list of str, lines containing the complete Brent search table
    """
    table = []
    table.append(first_separator)
    header = next(fh)
    table.append(header)
    separator = next(fh)
    table.append(separator)

    # read table lines until closing separator
    for line in fh:
        table.append(line)
        if line.strip().startswith("----------"):
            break
    return table


def check_table(fh, table):
    """
    Check if a Brent search table is valid based on the following line

    Parameters
    ----------
    fh : file object, input file containing Brent search tables
    table : list of str, lines containing the complete Brent search table

    Returns
    -------
    bool : True if the Brent search is complete, False otherwise
    """
    next_line = next(fh, "")
    if "OpenMC will run with next guess" in next_line:
        return False
    if "Running the critical state calculation" in next_line:
        return True
    return False


def main(filename):
    """
    Extract valid Brent search tables and write each to a separate file
    Record the associated outer depletion and multiphysics iterations

    Parameters
    ----------
    filename : str, path to the input file containing Brent search tables
    """
    # nested dictionary: tables[outer_step][multiphysics_iteration] = table
    tables = {}
    outer_step = None
    multiphysics_iteration = None

    with open(filename) as fh:
        for line in fh:
            # note outer depletion step
            if "Staring outer loop step=" in line:
                outer_step = int(line.split("step=")[1].split()[0])
            # note multiphysics iteration
            if line.startswith("Time Step"):
                multiphysics_iteration = int(line.split()[2].strip(","))
            # locate leakage fraction to find beginning of table
            if "Leakage Fraction" in line:
                next_line = next(fh, "")
                # confirm following blank line separator
                if next_line.strip() == "":
                    next_line = next(fh, "")
                    # confirm dashed table separator line
                    if next_line.strip().startswith("----------"):
                        # pass the separator already read from the file
                        table = read_table(fh, next_line)
                        # store valid tables by outer step, then multiphysics iteration
                        if check_table(fh, table):
                            if outer_step is None or multiphysics_iteration is None:
                                raise ValueError(
                                    "missing outer step or multiphysics iteration"
                                )
                            tables.setdefault(outer_step, {})
                            tables[outer_step][multiphysics_iteration] = table

    # write each parsed table to separate csv file
    output_dir = Path("brentsearch_tables")
    output_dir.mkdir(exist_ok=True)

    for outer_step, iterations in tables.items():
        for multiphysics_iteration, table in iterations.items():
            output_file = output_dir / (
                f"brentsearch_outer_{outer_step}_multi_{multiphysics_iteration}.csv"
            )
            with open(output_file, "w", newline="") as output:
                writer = csv.writer(output)
                for line in table:
                    if "|" in line:
                        row = [value.strip() for value in line.strip().split("|")]
                        writer.writerow(row[1:-1])


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument(
        "-f",
        "--file",
        dest="filename",
        type=str,
        required=True,
        help="Path to the input file containing Brent search tables.",
    )
    args = ap.parse_args()
    main(args.filename)
