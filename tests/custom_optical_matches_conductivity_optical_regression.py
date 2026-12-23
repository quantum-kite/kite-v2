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
