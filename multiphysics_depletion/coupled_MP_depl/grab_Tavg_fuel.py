import numpy as np

_, Tavg_fuel, _, _, _, _, _, _, _, _, _, _ = np.loadtxt(
    "mp_crit_tol_2_solid0.csv",
    skiprows=1,
    delimiter=",",
    unpack=True,
    dtype=float,
)
print(Tavg_fuel[-1]) # will fail if there's only the IC in the file by design (since this usually indicates bracket failure)
