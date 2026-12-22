"""The one reference that is zero is asserted to be zero, and said why.

Three of `test006_KITEx_hb`'s four comparisons used to be zero on both sides,
so they passed whatever KITE did. They were not one case, and treating them as
one is how they stayed that way:

* `Gamma1yyy` and `Gamma2yyy` were zero only because the directory ran with
  `SEED=ones`. That replaces the probe with the uniform vector, and on a
  honeycomb the three nearest-neighbour bond vectors sum to zero, so v^y
  annihilates it and every Gamma built by acting with a velocity on the probe
  collapses. A property of the probe, not of hBN. Seeded, they carry their real
  values near 0.26, and the directory now runs seeded.

* `Gamma3yyy` is a real zero and stays one. Not by point-group symmetry --
  with this lattice the C3v mirror is normal to x, which forbids xxx and
  *allows* yyy, so yyy is the component that should be there. It vanishes
  because `Src/Tools/Gamma3D.cpp` stores, for three equal directions, the
  totally antisymmetric combination under permutation of the moment indices,
  and for this clean time-reversal-symmetric lattice that combination is zero
  for every random vector rather than merely on average. KITE-tools says the
  same in `tools/Src/OptCond_2order/conductivity_2order.cpp`, where fetching
  Gamma3 is skipped for hBN as "identically zero".

  It is a CLEAN-LIMIT result. On-site disorder makes it genuinely non-zero
  straight away. If disorder is ever added to this directory, this assertion
  has to go rather than be loosened.

The reference holds float32, so an exact zero is stored as the float32 floor of
one -- a few times 1e-9, not 0.0. That is what is checked: small enough to be a
numerical zero, against a model whose norms are of order 0.26.
"""

import pathlib

import numpy as np
import pytest

h5py = pytest.importorskip("h5py")

TESTS = pathlib.Path(__file__).resolve().parent
NONLINEAR = "/Calculation/conductivity_optical_nonlinear/"

#: (directory, dataset) -> (ceiling, why it is zero). The ceiling is what
#: separates a numerical zero from a real value here: the other arrays in the
#: same file have norms around 0.26, so 1e-6 is four orders below anything
#: physical and three above the float32 floor.
EXPECTED_ZERO = {
    ("test006_KITEx_hb", NONLINEAR + "Gamma3yyy"): (
        1e-6,
        "Gamma3D.cpp stores the permutation-antisymmetric combination, which "
        "vanishes per random vector for this clean time-reversal-symmetric "
        "lattice",
    ),
}

#: The comparisons in the same directory that must NOT be zero. Without them
#: the directory would assert nothing. Gamma1 and Gamma2 are the ones the
#: reseeding recovered.
LOAD_BEARING = [
    ("test006_KITEx_hb", NONLINEAR + "Gamma0yyy"),
    ("test006_KITEx_hb", NONLINEAR + "Gamma1yyy"),
    ("test006_KITEx_hb", NONLINEAR + "Gamma2yyy"),
]

#: Below this a comparison is not distinguishing anything from zero.
MEANINGFUL = 1e-6


def _norm(directory, dataset):
    reference = TESTS / directory / "configREF.h5"
    if not reference.exists():
        pytest.skip(f"{directory} has no configREF.h5")
    with h5py.File(reference, "r") as handle:
        if dataset not in handle:
            pytest.fail(f"{directory}: {dataset} is gone from configREF.h5")
        return float(np.linalg.norm(
            np.array(handle[dataset]).astype(complex).ravel()))


@pytest.mark.parametrize("key", sorted(EXPECTED_ZERO),
                         ids=lambda k: k[1].rsplit("/", 1)[-1])
def test_the_zero_reference_is_still_zero(key):
    ceiling, reason = EXPECTED_ZERO[key]
    directory, dataset = key
    norm = _norm(directory, dataset)
    assert norm < ceiling, (
        f"{directory}{dataset} has norm {norm:g}, above {ceiling:g}, but it is "
        f"recorded as an exact zero because {reason}. Either the model, the "
        "probe or the velocity convention changed -- or disorder was added to "
        "this directory, in which case the zero is no longer expected and this "
        "entry should be removed rather than relaxed.")


@pytest.mark.parametrize("key", LOAD_BEARING,
                         ids=lambda k: k[1].rsplit("/", 1)[-1])
def test_the_other_comparisons_assert_something(key):
    directory, dataset = key
    norm = _norm(directory, dataset)
    assert norm > MEANINGFUL, (
        f"{directory}{dataset} has norm {norm:g}. It is being compared against "
        "something indistinguishable from zero, so it reports success whatever "
        "KITE produces -- which is what reseeding this directory fixed.")


def test_no_comparison_has_quietly_become_vacuous():
    """A new zero-against-zero comparison must not appear unannounced."""
    found = []
    for reference in sorted(TESTS.glob("*/configREF.h5")):
        with h5py.File(reference, "r") as handle:
            if "/Calculation" not in handle:
                continue

            def visit(name, obj, directory=reference.parent.name):
                if not isinstance(obj, h5py.Dataset) or obj.size <= 1:
                    return
                try:
                    values = np.array(obj).astype(complex).ravel()
                except (TypeError, ValueError):
                    return
                if np.linalg.norm(values) == 0.0:
                    found.append((directory, "/Calculation/" + name))

            handle["/Calculation"].visititems(visit)

    # PreserveDisorder is a stored configuration flag, not a comparison.
    unexplained = sorted(key for key in found
                         if key not in EXPECTED_ZERO
                         and not key[1].endswith("PreserveDisorder"))
    assert not unexplained, (
        "these references are identically zero and not recorded as such, so "
        "whatever compares them passes unconditionally: "
        + ", ".join(f"{d}{s}" for d, s in unexplained)
        + ". Record them in EXPECTED_ZERO with the reason, or fix the fixture.")
