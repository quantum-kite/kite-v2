import numpy as np
import subprocess
import sys
sys.path.insert(1, '..')
import compare

# The same graphene Hamiltonian twice: once with the energy origin shifted by
# `delta`, once without (config.py and config_sym.py). Two things have to hold,
# and until now only the first was checked.
#
# 1. The moments reproduce their references, in both runs.
#
# 2. The density of states KITE-tools reconstructs is the same function of
#    physical energy either way. This is the shift invariance the directory
#    exists to test, and the moments are blind to it by construction: they are
#    computed on the rescaled axis, so a mishandled shift moves the energies
#    KITE-tools writes without touching a single MU.
#
# The two runs cover different energy windows with the same number of points,
# so their grids never coincide and the curves cannot be subtracted row by row.
# What is compared instead is the number of states in each of 20 energy
# windows across the overlap -- an integral, so it does not care which grid
# sampled it. Measured, the two agree to 7e-3 of the largest window; displacing
# one curve by `delta`, which is what a reintroduced shift bug does, gives 0.9.
# The threshold below sits between them with room on both sides. It is not 1e-8
# like the moment comparison and cannot be: the two windows give the same 128
# moments different energy resolution, so a small genuine difference remains.
tol = 1e-8
dos_tol = 5e-2
bins = 20

ok = True

for run, ref in (("config.h5", "configREF.h5"),
                 ("config_sym.h5", "config_symREF.h5")):
    result = subprocess.run([f"SEED=3 ${{KITEX:-../../build/KITEx}} {run}"],
                            capture_output=True, shell=True)
    if result.returncode != 0:
        print("ERROR")
        exit(0)
    res = compare.compare([run, "/Calculation/dos/MU", ref, "/Calculation/dos/MU"])
    if res[0] > tol:
        ok = False

# KITE-tools is run from here rather than from test.sh so that the density of
# states compared below is the one this invocation produced. The quick path
# used to call this file first and write the .dat afterwards, which left any
# comparison reading the previous run's output.
for source, output in (("config_sym.h5", "dos_sym.dat"), ("config.h5", "dos.dat")):
    command = (f"${{KITE_TOOLS:-../../build/KITE-tools}} {source} "
               f"--DOS -N {output} -X")
    result = subprocess.run([command], capture_output=True, shell=True)
    if result.returncode != 0:
        print("ERROR")
        exit(0)


def states_per_window(curve, edges):
    """States in each window, by integrating the curve over it."""
    counts = []
    for low, high in zip(edges[:-1], edges[1:]):
        inside = (curve[:, 0] >= low) & (curve[:, 0] <= high)
        counts.append(np.trapezoid(curve[inside, 1], curve[inside, 0])
                      if inside.sum() > 1 else 0.0)
    return np.asarray(counts)


shifted = np.loadtxt("dos.dat")
plain = np.loadtxt("dos_sym.dat")
low = max(shifted[0, 0], plain[0, 0])
high = min(shifted[-1, 0], plain[-1, 0])
edges = np.linspace(low, high, bins + 1)
counted_shifted = states_per_window(shifted, edges)
counted_plain = states_per_window(plain, edges)
scale = np.abs(counted_plain).max()
difference = np.abs(counted_shifted - counted_plain).max() / scale

if difference > dos_tol:
    ok = False

print("OK" if ok else "Problem")
