import matplotlib.pyplot as plt
import csv

# store lines as tuples
data = []
with open("coolant_channel_positions.txt", mode="r") as file:
    csvFile = csv.reader(file)
    for lines in csvFile:
        data.append(tuple(lines))

# grab vals from data
x_vals = [float(u[0]) for u in data]
y_vals = [float(u[1]) for u in data]
z_vals = [float(u[2]) for u in data]

# plot
fig = plt.figure()
ax = fig.add_subplot()
# plt.plot(x_vals, y_vals, "o") # xy plane plotting
plt.plot(x_vals, z_vals, "o")  # xz plane plotting
plt.xlabel("x [m]")
plt.ylabel("z [m]")
plt.xlim([-0.125, 0.125])
plt.ylim([-0.125, 0.125])
plt.title("coolant channel positions")
ax.set_aspect(1.0 / ax.get_data_ratio(), adjustable="box")
plt.savefig("points.png")
