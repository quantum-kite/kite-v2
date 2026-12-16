""" Kane-Mele spin Hall effect: disorder washout of the quantized plateau

    ##########################################################################
    #                         Copyright 2020/2026, KITE                      #
    #                         Home page: quantum-kite.com                    #
    ##########################################################################

    Same lattice and the same custom_two spin Hall calculation as
    examples/kane_mele_spin_hall.py, with onsite (Anderson) disorder of
    strength W added on all 4 sublattices and swept.

    The clean bulk gap is E_g = 6*sqrt(3)*t2 ~ 1.56 t, so the plateau runs
    over |mu| < 3*sqrt(3)*t2 ~ 0.78 t. It stays quantized while disorder is
    well below the gap and is gone by W = 2 t.

    The stochastic trace error scales as 1/sqrt(num_random * D) (see
    docs/documentation/optimization.md), so system size and sample count trade
    against each other. This runs 128x128 unit cells (4 orbitals = 65536 sites)
    with 10 samples per curve, about 20 s per curve. num_random_=1, which this
    example used to ship with, is not enough and leaves the curves dominated by
    sampling noise.
    Do not over-interpret small wiggles in these curves as physical structure.

    Units: energy in units of hopping |t| = 1, length in nm.
    Last updated: 16/12/2026
"""

__all__ = ["main", "plot"]

import kite
import numpy as np
from kite import custom

from kane_mele_spin_hall import kane_mele


def main(W, t=1.0, t2=0.15, moments=256, num_random=5, num_disorder=2,
         output_file=None):
    """Prepare the input file for KITEx (spin Hall via custom_two) with
    onsite disorder of uniform width W (in units of t) on all 4
    sublattices.
    """
    lattice = kane_mele(t, t2)

    nx = ny = 2
    lx = ly = 128

    # spectrum_range must bound the ACTUAL spectrum, clean bandwidth plus
    # disorder spread, or the Chebyshev recursion diverges and the run still
    # exits 0. Uniform(0, W) draws onsite energies on [-sqrt(3)W, +sqrt(3)W],
    # so the worst case is 3.0 + sqrt(3)*W, taken with a 20% margin. W = 0
    # reduces to [-4, 4], matching examples/kane_mele_spin_hall.py.
    clean_bandwidth = 3.0
    half_range = max(4.0, np.ceil(1.2 * (clean_bandwidth + np.sqrt(3) * W) * 2) / 2)

    configuration = kite.Configuration(
        divisions=[nx, ny],
        length=[lx, ly],
        boundaries=['periodic', 'periodic'],
        is_complex=True,
        precision=1,
        spectrum_range=[-half_range, half_range],
    )

    calculation = kite.Calculation(configuration)

    # Register EVERY sublattice (idx = add order = alias_id).
    for lbl, idx in [('Aup', 0), ('Bup', 1), ('Adn', 2), ('Bdn', 3)]:
        calculation.add_orbital_index(lbl, idx)

    # s_z = (1/2) sigma_z: +1/2 on spin up, -1/2 on spin down.
    calculation.add_orbital_coupling('Aup', 'Aup',  0.5, 'l0')
    calculation.add_orbital_coupling('Bup', 'Bup',  0.5, 'l0')
    calculation.add_orbital_coupling('Adn', 'Adn', -0.5, 'l0')
    calculation.add_orbital_coupling('Bdn', 'Bdn', -0.5, 'l0')

    # A = (1/2){v_x, s_z} spin current ; B = v_y charge velocity
    A = custom.Vertex(moments, [[0.5, "vx.l0"], [0.5, "l0.vx"]])
    B = custom.Vertex(moments, [[1.0, "vy"]])

    calculation.custom_two(
        stream_=[A, B],
        num_random_=num_random,
        num_disorder_=num_disorder,
        num_points_=1000,
        temperature_=0.01,
    )

    # W == 0 must pass no Disorder object at all: an empty Disorder() is
    # truthy but has empty arrays, which crashes config_system's
    # `disorder._orbital > -1` check.
    disorder = None
    if W > 0:
        disorder = kite.Disorder(lattice)
        for sub in ['Aup', 'Bup', 'Adn', 'Bdn']:
            # 2nd argument is the RMS, not the box half-width
            # (Src/Tools/Random.cpp, KPMRandom<T>::uniform).
            disorder.add_disorder(sub, 'Uniform', 0.0, W)

    if output_file is None:
        output_file = f"kane_mele_spin_hall_disorder_W{W:g}-output.h5"

    kite.config_system(lattice, configuration, calculation,
                        disorder=disorder, filename=output_file)

    # Run:   ../build/KITEx <output_file>
    # There is NO KITE-tools step for custom_two -- reuse
    # kane_mele_spin_hall_process.spin_hall() for the Kubo-Bastin energy
    # integral, exactly as in the clean example.
    return output_file


def plot(files, out_png):
    """Plot sigma^{s_z}_xy(mu) for the sweep. `files` is [(label, h5), ...]."""
    import matplotlib.pyplot as plt
    from kane_mele_spin_hall_process import spin_hall

    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.size': 11, 'axes.grid': False,
        'axes.labelsize': 12, 'axes.spines.top': True, 'axes.spines.right': True,
        'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.top': True, 'ytick.right': True,
        'legend.frameon': False, 'legend.fontsize': 10, 'lines.linewidth': 1.6,
    })
    styles = [('0.45', '--'), ('#825f87', '-'), ('#7bb274', '-'), ('#3778bf', '-')]

    mus = np.linspace(-2.0, 2.0, 401)
    fig, ax = plt.subplots(figsize=(6.0, 4.4), dpi=150)
    for (label, path), (color, ls) in zip(files, styles):
        ax.plot(mus, spin_hall(path, mus)[1], color=color, ls=ls, label=label)
    ax.set_xlim(-2, 2)
    ax.set_ylim(-0.2, 1.2)
    ax.set_xlabel(r'$\mu$ (t)')
    ax.set_ylabel(r'$\sigma^{s_z}_{xy}$ ($e^2/h$)')
    ax.legend(loc='upper left')
    fig.tight_layout()
    fig.savefig(out_png)
    plt.close(fig)
    return out_png


if __name__ == "__main__":
    # 10 samples per curve. The clean run takes them all as random vectors,
    # because with no disorder there is nothing to average between realizations.
    for W in (0.0, 0.5, 1.0, 2.0):
        if W == 0.0:
            main(W, num_random=10, num_disorder=1)
        else:
            main(W, num_random=5, num_disorder=2)

    # Then run ../build/KITEx on each file, and:
    #   plot([("W = 0 (clean)", "kane_mele_spin_hall_disorder_W0-output.h5"),
    #         ("W = 0.5 t",     "kane_mele_spin_hall_disorder_W0.5-output.h5"),
    #         ("W = 1 t",       "kane_mele_spin_hall_disorder_W1-output.h5"),
    #         ("W = 2 t",       "kane_mele_spin_hall_disorder_W2-output.h5")],
    #        "kane_mele_spin_hall.png")
