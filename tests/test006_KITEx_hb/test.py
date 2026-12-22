"""Second-order optical conductivity of clean hBN, against a seeded run.

This directory used to run with `SEED=ones`, and under that setting three of
its four comparisons were identically zero on both sides.

`SEED=ones` replaces the probe with the uniform vector. On a honeycomb the
three nearest-neighbour bond vectors sum to zero, so v^y annihilates it, and
every Gamma built by acting with a velocity on the probe came out exactly zero
whatever the Hamiltonian did. That is a property of the probe, not of hBN.
Seeded instead, Gamma1yyy and Gamma2yyy carry their real values, near 0.26.

Gamma3yyy is a different case and stays at zero: for this clean,
time-reversal-symmetric lattice the totally antisymmetric permutation
combination that Src/Tools/Gamma3D.cpp builds at store time vanishes for every
random vector, not merely on average, so 3e-9 is the float32 floor of an exact
zero. KITE-tools says the same in tools/Src/OptCond_2order/conductivity_2order.cpp.
It is asserted explicitly, with that reason, in
tests/legacy_zero_reference_regression.py. NOTE it is a clean-limit result:
adding on-site disorder here makes Gamma3yyy genuinely non-zero, and the
assertion would then have to go.

yyy is the component to look at, not xxx. With this configuration's lattice
vectors the zigzag direction lies along x and the armchair along y, so the
mirror of the C3v point group is normal to x: it forbids xxx and allows yyy.

`precision=0` makes these float32, so repeated runs agree to about 2e-9
against the tolerance of 1e-8 below -- a real but narrow margin. Reproducible
only because config.py pins seed_h and seed_v; left at 0 they mean "do not
seed".
"""
import numpy as np
import subprocess
import sys
sys.path.insert(1, '..')
import compare

# Parameters
file1 = "config.h5"
file2 = "configREF.h5"
# These arrays are float32 (`precision=0`), so two runs of the same seeded
# configuration agree only to about float32 epsilon times their norm -- around
# 1e-8 absolute on an array whose norm is 0.26. An absolute 1e-8, as used here
# before, is therefore not a tolerance the data can meet; it sat exactly on the
# run-to-run floor and the verdict depended on which run you got. The test is
# relative instead, with an absolute floor for the arrays that are genuinely
# zero. A real regression is orders of magnitude above this: 1% of Gamma1yyy
# is 3e-3 against a budget of 3e-7.
atol = 1e-8
rtol = 1e-6

dsets=["/Calculation/conductivity_optical_nonlinear/Gamma0yyy",
"/Calculation/conductivity_optical_nonlinear/Gamma1yyy",
"/Calculation/conductivity_optical_nonlinear/Gamma2yyy",
"/Calculation/conductivity_optical_nonlinear/Gamma3yyy"]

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

    budget = atol + rtol*res[3]
    if res[0] > budget:
        print("Problem", *res, budget)
        exit(0)
    else:
        print("OK ", end="")
print("")




