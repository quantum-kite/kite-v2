"""The optical conductivity against truth that did not come from this code.

Every other check on the custom-operator optical path compares KITE to KITE:
`custom_optical_matches_conductivity_optical_regression.py` asks the custom
reconstruction to reproduce the built-in one, and the legacy directories compare
against stored reference files. Both are necessary and neither is sufficient.
A comparison between two paths of the same program cannot tell you both are
wrong the same way, and a stored reference cannot tell you it was generated with
the defect already in it -- which is not a hypothetical here: a clean-graphene
Lambda sat 4.6% below its exact value while two regression directories passed,
because their reference files had been produced with the bug in place.

This file is the other kind. Both checks below are anchored on something outside
the program.

A1 -- the universal conductivity of graphene
--------------------------------------------
For the Dirac cone, Re sigma_xx = pi*e^2/2h, i.e. pi/4 = 0.78540 in e^2/h per
spin. It is exact, it is longitudinal, and it exercises Lambda and Gamma
together, which the Kane-Mele case cannot: Kane-Mele is blind to Lambda by time
reversal, so the diamagnetic half of this capability has nothing else checking
it.

The assertion is NOT against pi/4. The tight-binding model is not the continuum
Dirac model, and its departure is monotonic and one-signed -- +1.1% at 0.3t
rising to +4.3% at 0.6t. Anchored on pi/4 the test would need a 5% tolerance
just to absorb the model's own correction, before spending anything on KPM, and
a systematic one-signed offset would hide inside what looked like numerical
slack. So the reference is the exact diagonalisation of the *same* tight-binding
model, tabulated in LATTICE_REFERENCE below. pi/4 stays in the prose, where it
belongs, as the physics.

A4 -- the charge Hall conductivity of Kane-Mele vanishes
--------------------------------------------------------
The shipped Kane-Mele model is block-diagonal in s_z with intrinsic SOC only; no
Rashba, no exchange, no Zeeman. The down block is the exact time reverse of the
up block, so sigma^charge_xy(omega) is identically zero while sigma^{s_z}_xy is
of order 1. A sign error, an operator ordering error, or a broken cancellation
between the blocks gives O(1) where zero is required.

In a KPM run this is NOT exact zero. The two spin blocks cancel in expectation,
not per random vector: the stochastic trace draws independent components on the
up and down sites. So the bound is the noise floor, and rather than hardcode one
the test normalises against sigma^{s_z}_xy from the same run, which makes it
self-scaling with the probe.

What this file does not cover
------------------------------
* Below omega = 0.3t the low-frequency velocity-gauge cancellation is not
  converged, and the window excludes it. It is excluded because it is not
  converged -- NOT because the residual there has been shown to be benign. It
  has not. Measured on clean runs, it grew from -1.08 to -7.02 when the moment
  count doubled, which matches neither the converging signature of a correct
  Lambda nor the settling signature of a wrong one.
* The sign of sigma^{s_z}_xy is not asserted. Establishing it needs a Chern
  number computed with an explicitly stated orientation convention, and that is
  a second convention trap of exactly the kind that produced the first one.
* A1 is a single-channel check at num_velocities = 2, where parity and mod 4
  coincide. It is not coverage of the mod-4 generalisation.

Provenance
----------
The physics above -- that Re sigma_xx is positive by dissipation and the sign is
therefore assertable, that the Kane-Mele charge Hall vanishes by time reversal
but only in expectation under a stochastic trace, and the window and reference
choice -- is the judgement of `cmt-physicist`, 23/12/2026, which also found that
the exact-diagonalisation scripts behind these numbers carried a global sign
error. They did not disagree with KITE; they were negated. The tell was an
np.abs() needed to make the f-sum rule close. Corrected, the signed sum rule
closes at 2.987199 against 2.990801.

LATTICE_REFERENCE was regenerated here, not copied from that report, with the
corrected scripts in 01-docs/02-contratos/desenho-optica-scripts/ at N=601.
N=301 is not converged and differs by up to 2%.
"""

import importlib.util
import subprocess
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
KITEX = REPO / "build" / "KITEx"
KITE_TOOLS = REPO / "build" / "KITE-tools"

pytestmark = pytest.mark.skipif(
    not (KITEX.exists() and KITE_TOOLS.exists()),
    reason="needs a built KITEx and KITE-tools")

# examples/dos_graphene.py works in eV with t = 2.8; the anchors are in units of t.
HOPPING_EV = 2.8

# Re sigma_xx of the clean honeycomb model in e^2/h, by exact diagonalisation at
# N = 601 k-points, eta = 0.01. pi/4 = 0.78540 is the Dirac-cone limit; the
# excess is the lattice correction and is real, not error.
LATTICE_REFERENCE = {
    0.30: 0.79405,
    0.35: 0.79712,
    0.40: 0.80026,
    0.45: 0.80390,
    0.50: 0.80839,
    0.55: 0.81331,
    0.60: 0.81889,
}

# Worst per-point deviation measured over four seeds at this configuration was
# 6.2%. The bound is set at 15% -- a factor 2.4 -- because the thread count
# enters both random seeds (RULES#9), so another machine will not reproduce
# these draws. A wrong normalisation or a missing Lambda does not land inside
# a 15% band; it lands outside by a factor or changes the sign.
POINT_TOLERANCE = 0.15
MEAN_TOLERANCE = 0.06

# The low-frequency half of the window is where Lambda earns its keep, because
# the diamagnetic term enters as Lambda/omega. Measured by mutation: zeroing the
# stored Lambda after KITEx computed it, and re-running only the reader, moves
# these four points by -14.9%, -10.1%, -10.1% and -9.7%, i.e. the mean by 11%.
# Over four seeds with Lambda present the same mean stayed within 3.4%. The
# bound sits between, closer to the mutation than one would like -- say so
# rather than imply more. Note that a *wrong* Lambda is far louder than an
# absent one: it produces a pole going as i*dLambda/omega, not a 10% shift.
LOW_FREQUENCY_POINTS = (0.30, 0.35, 0.40, 0.45)
LOW_FREQUENCY_TOLERANCE = 0.07

SEED = 20261223
DISORDER_WIDTH_EV = 0.4   # standard deviation, not half-width -- RULES and Random.cpp


def _graphene():
    spec = importlib.util.spec_from_file_location(
        "gr", REPO / "examples" / "dos_graphene.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _kane_mele():
    spec = importlib.util.spec_from_file_location(
        "km", REPO / "examples" / "kane_mele_spin_hall.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _run(work, h5):
    subprocess.run([str(KITEX), str(h5)], cwd=work, check=True, capture_output=True)
    subprocess.run([str(KITE_TOOLS), str(h5)], cwd=work, check=True, capture_output=True)
    data = np.loadtxt(work / "custom_optical.dat")
    return data[:, 0], data[:, 1], data[:, 2]


@pytest.fixture(scope="module")
def graphene_longitudinal(tmp_path_factory):
    """Re sigma_xx of weakly disordered graphene, through the custom path.

    A little disorder is deliberate. A clean KPM spectrum rings, and raising the
    moment count resolves more of the ringing before it resolves the physics --
    measured here, the scatter over the window got worse going from 256 to 512
    moments on a clean lattice. With a small width the plateau sits still.
    """
    import kite
    from kite import custom

    work = tmp_path_factory.mktemp("anchor_a1")
    h5 = work / "graphene.h5"
    graphene = _graphene()
    lattice = graphene.graphene_lattice()

    disorder = kite.Disorder(lattice)
    for sublattice in ("A", "B"):
        disorder.add_disorder(sublattice, "Uniform", 0.0, DISORDER_WIDTH_EV)

    configuration = kite.Configuration(
        divisions=[2, 2], length=[128, 128],
        boundaries=["periodic", "periodic"], is_complex=True, precision=1,
        spectrum_range=[-3.3 * HOPPING_EV, 3.3 * HOPPING_EV],
        seed_h=SEED, seed_v=SEED)
    calculation = kite.Calculation(configuration)
    calculation.conductivity_optical_custom(
        vertex_a=custom.Vertex(256, [[1.0, "vx"]]), direction="x",
        num_points=400, num_random=16, num_disorder=1, temperature=0.01)
    kite.config_system(lattice, configuration, calculation,
                       disorder=disorder, filename=str(h5))
    return _run(work, h5)


def _at(omega_over_t, frequencies, values):
    index = int(np.argmin(abs(frequencies - omega_over_t * HOPPING_EV)))
    return values[index]


def test_the_absorption_is_positive_across_the_window(graphene_longitudinal):
    """Re sigma_xx > 0, with no tolerance at all.

    Passive matter cannot absorb negative power: P = Re sigma_xx |E|^2 / 2 >= 0.
    The statement survives every convention that could be argued about here --
    sigma goes as e^2, so the carrier charge sign cannot flip it, and this is the
    diagonal response, so reversing v, or r, or the order of the commutator,
    leaves it alone. That makes this assertion free and exact, and it is the one
    that catches a global prefactor error. Writing A1 in absolute value would
    have thrown it away.
    """
    frequencies, real_part, _ = graphene_longitudinal
    window = ((frequencies > 0.3 * HOPPING_EV) & (frequencies < 0.6 * HOPPING_EV))
    assert window.sum() > 10, "the window did not land on the frequency grid"
    assert (real_part[window] > 0).all(), (
        "Re sigma_xx went negative inside the window, which is absorption of "
        f"negative power: min {real_part[window].min():.5f}")


@pytest.mark.parametrize("omega_over_t", sorted(LATTICE_REFERENCE))
def test_the_conductivity_matches_the_exact_lattice_value(
        graphene_longitudinal, omega_over_t):
    """Against exact diagonalisation of the same model, not against pi/4."""
    frequencies, real_part, _ = graphene_longitudinal
    expected = LATTICE_REFERENCE[omega_over_t]
    measured = _at(omega_over_t, frequencies, real_part)
    deviation = abs(measured - expected) / expected
    assert deviation < POINT_TOLERANCE, (
        f"at omega = {omega_over_t}t the custom optical path gives "
        f"{measured:.5f} against an exact {expected:.5f}, off by "
        f"{100 * deviation:.1f}% (bound {100 * POINT_TOLERANCE:.0f}%)")


def _mean_deviation(frequencies, real_part, points):
    measured = np.mean([_at(w, frequencies, real_part) for w in points])
    expected = np.mean([LATTICE_REFERENCE[w] for w in points])
    return measured, expected, abs(measured - expected) / expected


def test_the_window_average_matches_the_exact_lattice_average(graphene_longitudinal):
    """The plateau as a whole, where the stochastic error partly averages out.

    Tighter than the per-point bound on purpose: a one-signed systematic offset
    survives averaging and a stochastic one does not, so this is the assertion
    that a wrong normalisation has to get past.
    """
    frequencies, real_part, _ = graphene_longitudinal
    measured, expected, deviation = _mean_deviation(
        frequencies, real_part, sorted(LATTICE_REFERENCE))
    assert deviation < MEAN_TOLERANCE, (
        f"window average {measured:.5f} against exact {expected:.5f}, off by "
        f"{100 * deviation:.1f}% (bound {100 * MEAN_TOLERANCE:.0f}%)")


def test_the_low_frequency_half_still_matches(graphene_longitudinal):
    """The assertion that actually depends on the diamagnetic term.

    Everything else in this file would survive the Lambda being absent: with it
    zeroed, the per-point deviations at 0.5t to 0.6t are only 3 to 7%, inside the
    per-point bound, and the conductivity stays positive throughout. It is here,
    where Lambda/omega is largest, that its absence shows.
    """
    frequencies, real_part, _ = graphene_longitudinal
    measured, expected, deviation = _mean_deviation(
        frequencies, real_part, LOW_FREQUENCY_POINTS)
    assert deviation < LOW_FREQUENCY_TOLERANCE, (
        f"low-frequency average {measured:.5f} against exact {expected:.5f}, "
        f"off by {100 * deviation:.1f}% (bound "
        f"{100 * LOW_FREQUENCY_TOLERANCE:.0f}%). Zeroing Lambda alone moves "
        "this by 11%.")


def _kane_mele_optical(work, vertex_terms, tag):
    import kite
    from kite import custom

    h5 = work / f"km_{tag}.h5"
    lattice = _kane_mele().kane_mele(1.0, 0.15)
    configuration = kite.Configuration(
        divisions=[2, 2], length=[64, 64],
        boundaries=["periodic", "periodic"], is_complex=True, precision=1,
        spectrum_range=[-4.5, 4.5], seed_h=SEED, seed_v=SEED)
    calculation = kite.Calculation(configuration)
    for label, index in [("Aup", 0), ("Bup", 1), ("Adn", 2), ("Bdn", 3)]:
        calculation.add_orbital_index(label, index)
    for label, value in [("Aup", 0.5), ("Bup", 0.5), ("Adn", -0.5), ("Bdn", -0.5)]:
        calculation.add_orbital_coupling(label, label, value, "l0")
    calculation.conductivity_optical_custom(
        vertex_a=custom.Vertex(256, vertex_terms), direction="y",
        num_points=400, num_random=4, num_disorder=1, temperature=0.01)
    kite.config_system(lattice, configuration, calculation, filename=str(h5))
    return _run(work, h5)


@pytest.fixture(scope="module")
def kane_mele_hall(tmp_path_factory):
    """The charge Hall and the spin Hall of the same model, same parameters."""
    work = tmp_path_factory.mktemp("anchor_a4")
    charge = _kane_mele_optical(work, [[1.0, "vx"]], "charge")
    spin = _kane_mele_optical(
        work, [[0.5, "vx.l0"], [0.5, "l0.vx"]], "spin")
    return charge, spin


def test_the_charge_hall_vanishes_where_the_spin_hall_does_not(kane_mele_hall):
    """Time reversal kills sigma^charge_xy and leaves sigma^{s_z}_xy of order 1.

    Measured at these parameters: the charge channel peaks at 0.006 inside the
    gap while the spin channel is 1.18, a ratio of 0.005. The bound is 0.05, ten
    times that, and a broken cancellation between the two spin blocks does not
    produce a small number -- it produces the spin Hall itself.
    """
    (frequencies, charge_real, _), (_, spin_real, _) = kane_mele_hall
    half_gap = 3 * np.sqrt(3) * 0.15
    window = (frequencies > 0.3) & (frequencies < half_gap)
    assert window.sum() > 10, "the gap window did not land on the frequency grid"

    charge_peak = np.abs(charge_real[window]).max()
    spin_peak = np.abs(spin_real[window]).max()
    assert spin_peak > 0.5, (
        f"the spin Hall is {spin_peak:.5f} inside the gap, so this run cannot "
        "say anything about the charge channel vanishing")
    assert charge_peak < 0.05 * spin_peak, (
        f"the charge Hall reaches {charge_peak:.5f} against a spin Hall of "
        f"{spin_peak:.5f}; time reversal requires it to vanish")
