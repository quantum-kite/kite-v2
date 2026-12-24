"""The optical conductivity of graphene, against a value KITE did not produce.

Every other check on this path compares KITE to KITE: the custom reconstruction
against the built-in one, or a run against a stored reference file. Neither can
see a defect that was already there when the reference was made -- which is not
hypothetical: a clean-graphene Lambda sat 4.6% below its exact value while two
regression directories passed, because their references carried the bug.

So this file computes the answer twice, independently. `exact_sigma_xx` is a
direct diagonalisation of the same honeycomb model on a k-grid, in numpy, with
no KITE in it. KITE runs the same model through KPM. They have to agree.

For the Dirac cone Re sigma_xx = pi/4 in e^2/h per spin. The tight-binding model
departs from that by a few percent, one-signed and growing with frequency, which
is why the comparison is against the lattice calculation and not against pi/4.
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

HOPPING = 2.8           # eV, as examples/dos_graphene.py defines graphene
BROADENING = 0.01       # eV, matching KITE-tools' own default scale
FREQUENCIES = (0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60)   # units of t
TOLERANCE = 0.15


def exact_sigma_xx(frequencies, n_kpoints=240, eta=BROADENING, h=1e-3):
    """Re sigma_xx of the honeycomb lattice by diagonalisation, in e^2/h per spin.

    At n_kpoints=240 this is within 1.6% of its own converged value and takes
    about two seconds, which is the trade this test wants: an independent
    number, cheap enough to recompute every run instead of being stored.
    """
    a1, a2 = np.array([1.0, 0.0]), np.array([0.5, 0.5 * np.sqrt(3)])
    delta = np.array([0.0, 1 / np.sqrt(3)])          # tau_B - tau_A
    reciprocal = 2 * np.pi * np.linalg.inv(np.array([a1, a2]).T)
    cell_area = abs(a1[0] * a2[1] - a1[1] * a2[0])
    neighbours = [(0, 0), (1, -1), (0, -1)]

    def hamiltonian(k):
        f = sum(-np.exp(1j * k @ (m * a1 + n * a2 + delta)) for m, n in neighbours)
        return np.array([[0, f], [np.conj(f), 0]])

    omega = np.asarray(frequencies, dtype=float)
    shift = np.array([h, 0.0])
    total = np.zeros(len(omega), complex)
    for i in range(n_kpoints):
        for j in range(n_kpoints):
            k = ((i + 0.5) / n_kpoints) * reciprocal[0] \
                + ((j + 0.5) / n_kpoints) * reciprocal[1]
            energies, states = np.linalg.eigh(hamiltonian(k))
            velocity = states.conj().T @ (
                (hamiltonian(k + shift) - hamiltonian(k - shift)) / (2 * h)) @ states
            gap = energies[0] - energies[1]
            if abs(gap) < 1e-9:
                continue
            weight = velocity[0, 1] * velocity[1, 0]
            total += -1j * (weight / (gap * (gap + omega + 1j * eta))
                            - weight / (gap * (gap - omega - 1j * eta)))
    return (total / n_kpoints ** 2 * 2 * np.pi / cell_area).real


def kite_sigma_xx(frequencies, tmp_path):
    """The same quantity through the custom-operator optical path."""
    import kite
    from kite import custom

    spec = importlib.util.spec_from_file_location(
        "graphene", REPO / "examples" / "dos_graphene.py")
    graphene = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(graphene)
    lattice = graphene.graphene_lattice()

    # A little disorder on purpose: a clean KPM spectrum rings, and the Drude
    # weight at omega -> 0 becomes a delta function the expansion cannot resolve.
    disorder = kite.Disorder(lattice)
    for sublattice in ("A", "B"):
        disorder.add_disorder(sublattice, "Uniform", 0.0, 0.4)

    configuration = kite.Configuration(
        divisions=[2, 2], length=[128, 128],
        boundaries=["periodic", "periodic"], is_complex=True, precision=1,
        spectrum_range=[-3.3 * HOPPING, 3.3 * HOPPING],
        seed_h=20261223, seed_v=20261223)
    calculation = kite.Calculation(configuration)
    calculation.conductivity_optical_custom(
        vertex_a=custom.Vertex(256, [[1.0, "vx"]]), direction="x",
        num_points=400, num_random=16, num_disorder=1, temperature=0.01)

    h5 = tmp_path / "graphene.h5"
    kite.config_system(lattice, configuration, calculation,
                       disorder=disorder, filename=str(h5))
    subprocess.run([str(KITEX), str(h5)], cwd=tmp_path, check=True, capture_output=True)
    # -F 0 pins the Fermi energy at the Dirac point. Without it KITE-tools
    # applies its own default of 0.2 eV, which opens a Pauli-blocked gap below
    # 2*E_F and would move the comparison window for a reason unrelated to this
    # code.
    subprocess.run([str(KITE_TOOLS), str(h5), "--CondOpt", "-F", "0"],
                   cwd=tmp_path, check=True, capture_output=True)

    data = np.loadtxt(tmp_path / "custom_optical.dat")
    grid, real_part = data[:, 0], data[:, 1]
    return np.array([real_part[int(np.argmin(abs(grid - w * HOPPING)))]
                     for w in frequencies])


def test_the_optical_conductivity_matches_an_independent_calculation(tmp_path):
    """KPM against diagonalisation, on the same model, at the same frequencies."""
    expected = exact_sigma_xx(FREQUENCIES)
    measured = kite_sigma_xx(FREQUENCIES, tmp_path)

    for omega, want, got in zip(FREQUENCIES, expected, measured):
        # Positive by dissipation: passive matter cannot absorb negative power.
        # No tolerance on this one -- no sign convention in play can flip it.
        assert got > 0, f"Re sigma_xx = {got:.5f} at omega = {omega}t, which absorbs " \
                        "negative power"
        deviation = abs(got - want) / want
        assert deviation < TOLERANCE, (
            f"at omega = {omega}t KITE gives {got:.5f} against an independent "
            f"{want:.5f}, off by {100 * deviation:.1f}%")
