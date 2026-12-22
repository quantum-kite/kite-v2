"""A dropped energy shift is invisible unless spectrum_range is asymmetric.

KITE rescales the Hamiltonian to the Chebyshev interval as (H - shift)/scale.
Every entry point that takes an energy must apply the SAME affine map to it.
Omitting the shift evaluates at E + shift instead of E -- and is completely
invisible whenever spectrum_range is symmetric about zero, because shift is then
zero. That is how it reached production in `SimulationLDoS.cpp` once before (the
comment at `:90-99` records it) and how the same omission later reached `custom_singleshot_two`.

The check here is convention-independent: it does not need to know the right
answer, only that **two valid rescalings of one model must agree**. Both
spectrum_ranges are chosen with the SAME WIDTH, so `energy_scale` is identical
and the rescaled broadenings and resolution are identical too; only `shift`
differs. Any disagreement is therefore the shift alone.

It compares the *position* of a spectral feature rather than its amplitude.
`seed_h` does not seed the random-vector stream, so two runs of the same input
file differ by a few percent and an amplitude assertion would either flake or be
too loose to catch anything. An energy offset moves the feature; noise does not.

Retired cases
-------------
Two cases were retired on 2026-12-21. They required that no KITEx driver read
/EnergyShift, a convention introduced by 60cfac7 and reverted by 93ccf56. The
four drivers named read it by design: SimulationLDoS.cpp:100 subtracts the
shift because not subtracting it was a real defect, fixed in 59bfbcb and
invisible whenever spectrum_range is symmetric. What survives is the round
trip itself, which is the property that matters: two spectrum ranges of equal
width must put the same feature at the same energy.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
KITEX = REPO / "build" / "KITEx"

pytestmark = pytest.mark.skipif(not KITEX.exists(), reason="needs a built KITEx")

#: Square lattice with a NON-ZERO on-site energy, so the spectrum is not
#: symmetric about zero and the shift is not trivially zero for both ranges.
_BUILD = '''
import sys, numpy as np, kite
from kite import lattice as latt
from kite import custom
lo, hi, out = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
lattice = latt.Lattice(a1=[1, 0], a2=[0, 1])
lattice.add_sublattices(['A', [0, 0], 1.0])
lattice.add_hoppings([[-1, 0], 'A', 'A', -1.0], [[0, -1], 'A', 'A', -1.0])
configuration = kite.Configuration(
    divisions=[1, 1], length=[64, 64], boundaries=["periodic"] * 2,
    is_complex=True, precision=1, spectrum_range=[lo, hi])
calculation = kite.Calculation(configuration)
A = custom.Vertex(64, [[1.0, "vx"]])
B = custom.Vertex(64, [[1.0, "vx"]])
calculation.custom_singleshot_two(
    stream_=[A, B], num_random_=8, num_disorder_=1, gamma_=0.1, sigma_=0.1,
    energies_=np.linspace(0.2, 1.8, 9))
kite.config_system(lattice, configuration, calculation, filename=out)
'''

ENERGIES = np.linspace(0.2, 1.8, 9)


def _sweep(tmp_path, lo, hi, name):
    import h5py

    subprocess.run([sys.executable, "-c", _BUILD, str(lo), str(hi), name],
                   cwd=str(tmp_path), capture_output=True, check=True)
    subprocess.run([str(KITEX), name], cwd=str(tmp_path),
                   capture_output=True, check=True)
    with h5py.File(tmp_path / name, "r") as handle:
        return np.real(np.asarray(
            handle["/Calculation/CustomSingleTwo/Result"])).ravel()


def test_two_spectrum_ranges_of_equal_width_put_the_feature_at_the_same_energy(tmp_path):
    """Same width, so only the shift differs; the peak must not move."""
    symmetric = _sweep(tmp_path, -6, 6, "sym.h5")     # scale 6, shift 0
    asymmetric = _sweep(tmp_path, -5, 7, "asym.h5")   # scale 6, shift 1

    peak_sym = ENERGIES[np.argmax(np.abs(symmetric))]
    peak_asym = ENERGIES[np.argmax(np.abs(asymmetric))]
    step = ENERGIES[1] - ENERGIES[0]

    assert abs(peak_sym - peak_asym) <= step, (
        f"the feature sits at E={peak_sym:.2f} with spectrum_range=[-6,6] but at "
        f"E={peak_asym:.2f} with [-5,7]. Both ranges have the same width, so "
        f"energy_scale and every rescaled broadening are identical and only the "
        f"shift differs -- a displacement of {peak_asym - peak_sym:+.2f} against a "
        f"shift of 1.0 means the shift is being applied to one and not the other")

