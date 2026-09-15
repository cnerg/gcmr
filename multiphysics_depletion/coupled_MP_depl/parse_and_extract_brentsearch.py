# Command prompt to run:
# python parse_and_extract_brentsearch.py -f <input_file>

from argparse import ArgumentParser


# Read Brent search table
# Read first separator line
# Read header line
# Read second separator line
def read_table(fh, first_separator):
    table = []
    table.append(first_separator)

    header = next(fh)
    table.append(header)

    separator = next(fh)
    table.append(separator)

    # Keep reading table until closing separator
    for line in fh:
        table.append(line)

        if line.strip().startswith("----------"):
            break

    return table


# Check if Brent search has finished:
# "Running the critical state calculation" indicates that
# the Brent search has finished and the table is valid
def check_table(fh, table):
    next_line = next(fh)

    if "OpenMC will run with next guess" in next_line:
        table.clear()
        return False

    if "Running the critical state calculation" in next_line:
        return True

    return False


def main(filename):
    found_table = False
    tables = []

    outer_step = None
    multiphysics_step = None

    with open(filename) as fh:
        for line in fh:

            # Update outer depletion step
            if "Staring outer loop step=" in line:
                outer_step = int(line.split("step=")[1].split()[0])

            # Update multiphysics step
            if line.startswith("Time Step"):
                multiphysics_step = int(line.split()[2].strip(","))

            # Locate Leakage Fraction to find beginning of table
            if not found_table and "Leakage Fraction" in line:
                next_line = next(fh)

                # Confirm following blank line separator
                if next_line.strip() == "":
                    next_line = next(fh)

                    # Confirm dashed table separator line
                    if next_line.strip().startswith("----------"):
                        found_table = True

                        # Read complete table
                        table = read_table(fh, next_line)

                        # Store only complete Brent search tables
                        # with associated outer and multiphysics steps
                        if check_table(fh, table):
                            tables.append({
                                "outer_step": outer_step,
                                "multiphysics_step": multiphysics_step,
                                "table": table
                            })

                        found_table = False

    # write each parsed table into one CSV file
    with open("brentsearch_tables.cvs", "w") as output:
        for result in tables:

            # identify which simulation steps this table came from
            output.write(
                f"Outer Step: {result['outer_step']}\n"
            )
            output.write(
                f"Multiphysics Step: {result['multiphysics_step']}\n"
            )

            #write table exactly as it appeared
            output.write("".join(result["table"]))
            
            # blank line between tables
            output.write("\n")


if __name__ == "__main__":
    ap = ArgumentParser()

    ap.add_argument(
        "-f",
        "--file",
        dest="filename",
        type=str,
        required=True,
        help="Path to the input file containing Brent search tables."
    )

    args = ap.parse_args()
    main(args.filename)

