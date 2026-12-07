"""Linear optical conductivity of graphene, compared against a seeded run.

This directory used to run with `SEED=ones`, and under that setting half of
what it compared was identically zero.

`SEED=ones` replaces the probe vector with the uniform vector -- every site of
both sublattices set to the same value (Src/Vector/KPM_Vector2D.cpp). KITE
builds the velocity operator by weighting each hopping with the Cartesian
component of its bond vector, so acting with v^y on the uniform vector gives,
at each site, the hopping times the sum of the bond-vector y-components. For
ideal graphene the three nearest-neighbour bond vectors sum to zero, so v^y
annihilates the vector exactly -- and so would v^x, this is not specific to y.
Gamma applies the velocity to the probe vector before anything else, so every
moment of Gammayy came out identically zero no matter what the Hamiltonian
did, and the comparison was zeros against zeros at tol=1e-8.

Lambdayy survived because it is not built from v^y at all: it is the
diamagnetic term, whose bond weight is d_y squared, a sum of squares that
cannot cancel. But the uniform vector is also an exact eigenstate of the clean
Hamiltonian at the band bottom, so Lambda_n reduced to a constant times
T_n(E/EnergyScale) -- one eigenvalue and a Chebyshev sequence, which does not
exercise the recursion in any non-trivial way either.

So the run is seeded instead. SEED=3 is not "seed 3": initiate_vector branches
only on "deterministic" and "ones", and anything else falls through to the
random probe drawn from the generator seeded by /Seed0 and /Seed1 in the HDF5
file. That is reproducible only because config.py now sets both seeds
explicitly -- left at their default of 0 they mean "do not seed", and the
reference would not be reproducible at all.
"""
import numpy as np
import subprocess
import sys
sys.path.insert(1, '..')
import compare

# Parameters
file1 = "config.h5"
file2 = "configREF.h5"
tol = 1e-8

dsets = ["/Calculation/conductivity_optical/Gammayy", "/Calculation/conductivity_optical/Lambdayy"]
for dset in dsets:

    dset1 = dset2 = dset
    result = subprocess.run(["SEED=3 ${KITEX:-../../build/KITEx} config.h5"], capture_output=True, shell=True)
    error_code = result.returncode
    if error_code != 0:
        print("ERROR")
        exit(0)

    # Perform the comparison
    argv = [file1,dset1,file2,dset2]
    res = compare.compare(argv)

    if res[0] > tol:
        print("Problem", *res)
        exit(0)
    else:
        print("OK ", end="")
print("")




