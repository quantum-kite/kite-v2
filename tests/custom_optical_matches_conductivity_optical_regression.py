"""conductivity_optical_custom must reproduce the built-in conductivity_optical.

`conductivity_optical_custom` assembles the optical conductivity from the two
custom-operator traces KITEx already computes: a rank-one one for the diamagnetic
Lambda and a rank-two one for the paramagnetic Gamma. Asking for A = v_x and
beta = x is asking for the longitudinal conductivity the built-in path computes,
so the two must produce the same two moment objects. If they do, the pieces this
function is responsible for are right: the product rule that turns A into
Lambda ("vx" -> "vxx"), the vertex pair handed to the rank-two trace, and the
velocity-operator count that fixes the parity of both.

Why the comparison is to a noise floor and not to round-off
-----------------------------------------------------------
The two calculations each draw their own random vectors -- they are separate
requests, and nothing synchronises the probe between them. So the two estimates
of the same trace differ by the stochastic error of a Hutchinson trace, which
goes as 1/sqrt(R*D) in the number of random vectors times the number of
orbitals. Demanding agreement to round-off would be demanding something the
method does not offer, and a test written that way would fail for a correct
implementation.

What separates "agrees up to noise" from "wrong by a little" is how the
difference behaves when the noise is made smaller. A stochastic difference falls
as 1/sqrt(R); a systematic one does not move. This test therefore asks for the
*scaling*, which is the part a wrong normalisation, a wrong parity or a
transposed index could not fake -- all three would survive raising R unchanged.

Measured while this was written, on Haldane at 128x128: raising R from 1 to 4
took the Lambda difference from 3.54e-2 to 1.79e-2 and the Gamma difference from
2.94e-2 to 1.54e-2, both a factor of two for a factor of four in R.
"""

import importlib.util
import subprocess
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
KITEX = REPO / "build" / "KITEx"

pytestmark = pytest.mark.skipif(not KITEX.exists(), reason="needs a built KITEx")

MOMENTS = 64
SEED = 20261101
LENGTH = 64
ORBITALS = LENGTH * LENGTH * 2


def _haldane():
    """The shipped model, imported rather than retyped."""
    spec = importlib.util.spec_from_file_location(
        "hal", REPO / "examples" / "dos_dccond_haldane.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.haldane()


def _both_paths(work, num_random):
    """One KITEx run producing the built-in pair and the custom pair."""
    import kite
    from kite import custom
    import h5py

    h5 = work / f"opt_{num_random}.h5"
    configuration = kite.Configuration(
        divisions=[2, 2], length=[LENGTH, LENGTH],
        boundaries=["periodic", "periodic"], is_complex=True,
        precision=0, spectrum_range=[-10, 10], seed_h=SEED, seed_v=SEED)
    calculation = kite.Calculation(configuration)
    calculation.conductivity_optical(
        direction="xx", num_points=200, num_moments=MOMENTS,
        num_random=num_random, num_disorder=1, temperature=0.05)
    calculation.conductivity_optical_custom(
        vertex_a=custom.Vertex(MOMENTS, [[1.0, "vx"]]), direction="x",
        num_points=200, num_random=num_random, num_disorder=1, temperature=0.05)
    kite.config_system(_haldane(), configuration, calculation, filename=str(h5))

    subprocess.run([str(KITEX), str(h5)], cwd=work, check=True, capture_output=True,
                   env={"OMP_NUM_THREADS": "1", "PATH": "/usr/bin:/bin"})

    with h5py.File(h5, "r") as f:
        built_lambda = f["/Calculation/conductivity_optical/Lambdaxx"][()].squeeze()
        built_gamma = f["/Calculation/conductivity_optical/Gammaxx"][()]
        custom_lambda = f["/Calculation/CustomOne/Gamma"][()].squeeze()
        custom_gamma = f["/Calculation/CustomTwo/Gamma"][()]

    rel = lambda a, b: np.linalg.norm(a - b) / np.linalg.norm(a)
    return rel(built_lambda, custom_lambda), rel(built_gamma, custom_gamma)


@pytest.fixture(scope="module")
def differences(tmp_path_factory):
    pytest.importorskip("kite")
    pytest.importorskip("h5py")
    work = tmp_path_factory.mktemp("custom_optical_vs_builtin")
    return {1: _both_paths(work, 1), 4: _both_paths(work, 4)}


def test_the_custom_path_builds_the_lambda_vertex_by_the_product_rule():
    """A = "vx" differentiated along x is "vxx", the built-in diamagnetic vertex."""
    from kite import _lambda_vertex_from

    assert _lambda_vertex_from(["vx"], [1.0], "x") == (["vxx"], [1.0])
    assert _lambda_vertex_from(["vx"], [1.0], "y") == (["vxy"], [1.0])


def test_a_vertex_with_no_velocity_has_no_diamagnetic_term():
    """Not an omission: dA/dk vanishes when A does not couple to the gauge field."""
    from kite import _lambda_vertex_from

    assert _lambda_vertex_from(["l0"], [1.0], "x") == (None, None)


@pytest.mark.parametrize("quantity,index", [("Lambda", 0), ("Gamma", 1)])
def test_both_objects_agree_with_the_built_in_within_the_stochastic_floor(
        differences, quantity, index):
    floor = 1.0 / np.sqrt(1 * ORBITALS)
    difference = differences[1][index]

    assert difference < 12 * floor, (
        f"the custom {quantity} differs from the built-in one by {difference:.2e}, "
        f"which is {difference / floor:.1f} times the stochastic floor {floor:.2e}. "
        "That is too large to be the independent random vectors."
    )


@pytest.mark.parametrize("quantity,index", [("Lambda", 0), ("Gamma", 1)])
def test_the_difference_falls_as_the_noise_does(differences, quantity, index):
    """The part a wrong normalisation or parity could not fake.

    Quadrupling the random vectors halves a stochastic difference and leaves a
    systematic one where it was. Allowing anything below 0.75 keeps the test from
    firing on the scatter of a single pair of runs, while still failing outright
    on a difference that does not move.
    """
    one, four = differences[1][index], differences[4][index]
    ratio = four / one

    assert ratio < 0.75, (
        f"the custom {quantity} differs from the built-in one by {one:.2e} at "
        f"R=1 and {four:.2e} at R=4, a ratio of {ratio:.2f}. A difference made of "
        "random vectors would fall by about a half; one that stays put is a real "
        "disagreement in normalisation, parity or index order."
    )


# --------------------------------------------------------------------------
# The same comparison one level further on: not the moments, but the
# conductivity KITE-tools reconstructs from them.
# --------------------------------------------------------------------------

KITE_TOOLS = REPO / "build" / "KITE-tools"

#: Below this frequency the comparison is not meaningful, and the reason is in
#: the formalism rather than in this code. The first-order conductivity is a
#: velocity-gauge expression: the diamagnetic and paramagnetic terms are
#: individually large and must cancel, the whole thing sits under a 1/omega
#: prefactor, and a finite Chebyshev expansion leaves a residual that does not
#: cancel. The authors of the derivation describe exactly this and give the
#: remedy as many more polynomials. The two paths here draw independent random
#: vectors, so their residuals differ, and 1/omega magnifies the difference:
#: measured at 24% in Re below this cut against 1.8% above it. Asserting
#: agreement there would be asserting that two different stochastic residuals
#: coincide, which is not true and not required.
TRUSTED_FROM = 0.5


#: Both orientations, because they fail differently.
#:
#: Longitudinal is the natural check -- it is the same quantity by two routes.
#: But Gamma_nm is symmetric there to about 5e-9, so a reader that transposed
#: the custom matrix on the way in would produce identical output and this test
#: would never notice. Transverse is where that matters: Gamma is strongly
#: antisymmetric, |G - G^T|/|G| = 2.0, and a transpose reverses the sign of the
#: Hall response while still drawing a perfectly normal-looking curve.
ORIENTATIONS = [
    pytest.param(("xx", "x"), id="longitudinal"),
    pytest.param(("xy", "y"), id="transverse"),
]


@pytest.fixture(scope="module", params=ORIENTATIONS)
def reconstructed(request, tmp_path_factory):
    """One file carrying both requests, run through KITEx and KITE-tools."""
    pytest.importorskip("kite")
    import kite
    from kite import custom

    if not KITE_TOOLS.exists():
        pytest.skip("needs a built KITE-tools")

    built_in_direction, beta = request.param
    work = tmp_path_factory.mktemp("custom_optical_reconstructed_" + built_in_direction)
    h5 = work / "both.h5"
    configuration = kite.Configuration(
        divisions=[2, 2], length=[LENGTH, LENGTH],
        boundaries=["periodic", "periodic"], is_complex=True,
        precision=0, spectrum_range=[-10, 10], seed_h=SEED, seed_v=SEED)
    calculation = kite.Calculation(configuration)
    calculation.conductivity_optical(
        direction=built_in_direction, num_points=200, num_moments=MOMENTS,
        num_random=4, num_disorder=1, temperature=0.05)
    calculation.conductivity_optical_custom(
        vertex_a=custom.Vertex(MOMENTS, [[1.0, "vx"]]), direction=beta,
        num_points=200, num_random=4, num_disorder=1, temperature=0.05)
    kite.config_system(_haldane(), configuration, calculation, filename=str(h5))

    env = {"OMP_NUM_THREADS": "1", "PATH": "/usr/bin:/bin"}
    for binary in (KITEX, KITE_TOOLS):
        subprocess.run([str(binary), "both.h5"], cwd=work, check=True,
                       capture_output=True, env=env)
    return work


def test_both_readers_write_their_own_file(reconstructed):
    """They run in one pass, so a shared output name would lose one of them."""
    produced = {p.name for p in reconstructed.glob("*.dat")}
    assert {"optcond.dat", "custom_optical.dat"} <= produced, (
        f"expected both optical outputs, got {sorted(produced)}")


def test_the_custom_moments_are_not_also_reported_as_a_plain_custom_request(
        reconstructed):
    """The optical pairing owns both custom slots when it is present.

    Lambda and Gamma are stored under CustomOne and CustomTwo, which is where a
    plain custom_one/custom_two request also puts them. Without a guard those
    readers fire too and write the same moments out a second time under a
    different meaning -- a Kubo-Bastin response over Fermi energy, from moments
    that were assembled for a frequency sweep.
    """
    produced = {p.name for p in reconstructed.glob("*.dat")}
    assert not ({"custom_one.dat", "custom_two.dat"} & produced), (
        f"the plain custom readers claimed the optical pairing's moments: "
        f"{sorted(produced)}")


@pytest.mark.parametrize("column,part", [(1, "real"), (2, "imaginary")])
def test_the_reconstructed_conductivity_matches_the_built_in(
        reconstructed, column, part):
    """Above the velocity-gauge region the two curves are the same curve."""
    built_in = np.loadtxt(reconstructed / "optcond.dat")
    from_custom = np.loadtxt(reconstructed / "custom_optical.dat")

    assert np.allclose(built_in[:, 0], from_custom[:, 0]), (
        "the two readers disagree on the frequency axis itself")

    window = built_in[:, 0] >= TRUSTED_FROM
    assert window.sum() > 50, "too few points left to compare"
    difference = (np.linalg.norm(built_in[window, column] - from_custom[window, column])
                  / np.linalg.norm(built_in[window, column]))

    assert difference < 0.10, (
        f"the {part} part reconstructed from the custom operators differs from "
        f"the built-in one by {difference:.2e} above omega = {TRUSTED_FROM}. "
        "The two draw independent random vectors, so some difference is "
        "expected, but not this much: when this was written it was 1.8e-2 "
        "(real) / 3.3e-2 (imaginary) longitudinal, and 1.4e-2 / 2.8e-2 "
        "transverse."
    )
