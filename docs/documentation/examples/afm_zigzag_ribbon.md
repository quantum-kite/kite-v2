## Néel-gapped bearded/Klein ribbon: operator-weighted LDOS and spin-resolved DOS

A worked example of `#!python ldos_map(operators=[...])` and per-spin `#!python custom_one()`
on a bearded/Klein-terminated graphene ribbon with a fixed (not self-consistently solved)
staggered on-site mass — opposite sign per sublattice, opposite sign per spin. It exercises three
related API features together: operator-weighted local spectral density, structural vacancy
disorder, and spin-resolved total DOS.

### The model

`#!python examples/afm_zigzag_ribbon.py`'s `#!python afm_zigzag_lattice()` builds a 4-sublattice
honeycomb lattice (`Aup, Bup, Adn, Bdn`) with on-site energies $+\Delta$ on `Aup`/`Bdn` and
$-\Delta$ on `Bup`/`Adn` ($\Delta=0.3\,t$ here), periodic along $\mathbf a_1$ and open along
$\mathbf a_2$. Its three nearest-neighbor bond offsets — $(0,0)$, $(1,-1)$, $(0,-1)$ in unit-cell
coordinates — point both of a bulk A atom's non-intracell bonds toward the same row, so cutting
the open boundary leaves a boundary A atom with coordination 1 rather than 2. The edge is
therefore a **bearded/Klein-type termination**, not an ordinary zigzag edge, despite an
otherwise-honeycomb bulk.

That termination still supports two near-flat edge bands close to $E=\pm\Delta$, each localized on
one sublattice at one edge and (because the mass flips sign between spins) on one spin as well.

### Mapping the local spectral density: `ldos_map(operators=[...])`

`#!python ldos_map()` normally computes a single, plain quantity: the local density of states at
every site, at one target energy, via a stochastic (random-vector) KPM estimate. Its
`#!python operators=` parameter generalizes this to $\rho_O(r,E)=-\tfrac1\pi\text{Im}\,
\text{Tr}[O\cdot G(r,r,E)]$ — the same map, but weighted at every site by a Hermitian on-site
operator $O$ instead of the identity, so instead of "how many states" you get "what expectation
value of $O$ do the states at this site/energy carry." Passing `#!python operators=None` (the
default) reproduces the plain LDOS map unchanged.

Requesting **multiple operator labels** together (as `l0` and `l1` are here) is cheap: all the
requested labels are evaluated from the *same* random-vector propagation, so a second or third
label does not add another stochastic run.

### Reproducibility: `seed_h`

With `vacancy_concentration > 0` the vacancy positions are random, and by default KITE draws that
randomness from the operating system without recording it anywhere — two runs of the script put
the vacancies at different sites, and neither can be regenerated later.
`#!python kite.Configuration()`'s `seed_h` parameter (`987654321` in this script) fixes that: the
value is written into the exported HDF5 file as `/Seed0` and read back by `KITEx`, so re-running
`KITEx` on the same file lands the vacancies on the same sites again — which is what makes the
clean-vs-vacancy comparison a controlled one rather than a comparison against a fresh random
defect pattern. `#!python seed_h=0`, KITE's own default, means "do not seed". The companion
`seed_v`, which seeds the random probe vectors, is left at its default here. Both parameters are
described in [the API reference][configuration].

The plain map and the operator map are separate calculations, each with its own draw, so their vacancies do not land on the same sites. Compare like with like.

$O$ itself is never passed as a matrix. It's built the same way `#!python custom_one()`/
`#!python custom_two()`/`#!python gaussian_wave_packet()` build *their* operators — two steps:

``` python
def register_sz_operators(calculation):
    # Step 1: give each orbital a name. This just creates a name -> index lookup
    # table on `calculation`; it does not touch the Hamiltonian.
    for lbl, idx in [('Aup', 0), ('Bup', 1), ('Adn', 2), ('Bdn', 3)]:
        calculation.add_orbital_index(lbl, idx)

    # Step 2: add_orbital_coupling(start, last, c, label) sets one matrix entry
    # O[last, start] = c in the operator registered under `label` (note the
    # reversed row/col order relative to the argument order -- invisible for
    # a diagonal entry like these, where start == last, but matters for an
    # off-diagonal operator). Call it once per nonzero entry; unset entries
    # default to zero.
    calculation.add_orbital_coupling('Aup', 'Aup', 0.5, 'l0')   # -> l0 = diag(+0.5, 0, -0.5, 0)
    calculation.add_orbital_coupling('Adn', 'Adn', -0.5, 'l0')  #    = Sz restricted to sublattice A
    calculation.add_orbital_coupling('Bup', 'Bup', 0.5, 'l1')   # -> l1 = diag(0, +0.5, 0, -0.5)
    calculation.add_orbital_coupling('Bdn', 'Bdn', -0.5, 'l1')  #    = Sz restricted to sublattice B
    return ['l0', 'l1']  # hand the label list straight to ldos_map's operators=
```

The labels are kept separate because one combined $S_z$, uniform across both sublattices, would
sum their opposite edge polarizations at every site and hide the pattern this example is about:
`l0` covers sublattice A only, `l1` sublattice B only, each zero on the other.

With that registration done, the actual call is the same `#!python ldos_map()` you'd write for a
plain map, plus the label list:

``` python
operators = register_sz_operators(calculation)          # -> ['l0', 'l1']
calculation.ldos_map(energy_=energy, sigma_=sigma, vectors_=vectors, operators=operators)
```

`energy_`/`sigma_`/`vectors_` mean exactly what they mean for a plain `#!python ldos_map()` call
(target energy, Gaussian broadening width, number of random vectors) — `operators=` doesn't
change any of that, it only adds extra output. After the run, KITEx writes one array per label:
`/Calculation/ldos_map/Map_Operators/l0` and `.../l1` in the output HDF5 file, each one value per
unit cell (reshape to `(ly, lx)` to recover the 2D grid — see `afm_zigzag_ribbon_process.py`).
Comparing a clean run (`vacancy_concentration=0.0`) against a ~5% vacancy run (both spin channels
removed at the same site, via two `#!python add_vacancy()` calls on one shared
`#!python kite.StructuralDisorder` instance) shows how a defect locally disturbs the edge spin
pattern:

<figure>
    <img src="../../../assets/images/custom_vertex_operators/afm_zigzag_ribbon.png" style="width: 40em;" />
    <figcaption>The spin-weighted spectral density $\rho_{S_z}(R,E{=}0.05t)$ (circles: sublattice
    A; squares: sublattice B) at every site, clean (left) vs. 5% vacancy concentration (right).
    Signed, symmetric-log color scale shared across both panels — not an equilibrium spin density,
    which would need occupation weighting and integration over energy. $\Delta = 0.3\,t$, three
    periods shown along $x$; the vacancy panel is a single disorder realization, so its crosses
    move from run to run.</figcaption>
</figure>

The default `energy=0.05`, `sigma=0.1` probes broadened in-gap spectral weight, below the edge-band
energy $\Delta=0.3$ rather than on it. $E=\Delta$ is both the ideal edge-state energy *and* the bulk
band edge (the bulk bands begin at $|E|=\Delta$) — so a Gaussian window
centered there also overlaps bulk states, making a single-disorder-realization comparison less
visually selective.

### Mapping the global spin balance: `custom_one()` with spin projectors

`#!python ldos_map` is a *local* probe (one value per unit cell) — it doesn't by itself tell you
whether the two edges' opposite polarizations cancel when you add up the *whole* ribbon.
`afm_zigzag_dos.py` answers that different question with a different tool:
`#!python calculation.custom_one()` computes $\text{Tr}[A\cdot T_n(\tilde H)]$ — a single number
per Chebyshev moment $n$, summed over the *entire* system, which reconstructs into
$\text{Tr}[A\,\delta(E-H)]$: the **total, energy-resolved density of states weighted by operator
$A$** (no $r$ dependence at all, unlike `ldos_map`).

!!! warning "`#!python custom_one_local()` expects a vertex diagonal in the orbital basis"

    $S_z$ is one, and so are the projectors below. For off-diagonal or velocity vertices use
    [`#!python custom_one()`][calculation-custom_one] or
    [`#!python custom_two()`][calculation-custom_two] instead.

Here $A$ is deliberately the **projector** onto one spin (weight 1 on that spin's two
sublattices, 0 on the other), not $S_z$: $\text{Tr}[S_z\,\delta(E-H)]$ would only give you
spin-up-minus-spin-down (their *difference*), whereas registering each spin's projector
separately lets you compare spin-up DOS against spin-down DOS *directly*, side by side:

``` python
def register_spin_projector(calculation, spin):
    for lbl, idx in [('Aup', 0), ('Bup', 1), ('Adn', 2), ('Bdn', 3)]:
        calculation.add_orbital_index(lbl, idx)
    if spin == "up":
        calculation.add_orbital_coupling('Aup', 'Aup', 1.0, 'l0')   # -> l0 = diag(1,0,0,0)
        calculation.add_orbital_coupling('Bup', 'Bup', 1.0, 'l0')   #    + diag(0,1,0,0)
    else:                                                            #    = P_up
        calculation.add_orbital_coupling('Adn', 'Adn', 1.0, 'l0')   # -> l0 = P_down instead
        calculation.add_orbital_coupling('Bdn', 'Bdn', 1.0, 'l0')
    return ['l0']
```

Calling it looks like this — `#!python custom.Vertex` packages the registered label (with a
coefficient, here `1.0`) into the "vertex" `#!python custom_one()` expects, and `num_moments`
here plays the same role as it does for `#!python ldos()`/`#!python dos()` (Chebyshev expansion
order, i.e. energy resolution):

``` python
from kite import custom

vertex = custom.Vertex(num_moments, [[1.0, "l0"]])
calculation.custom_one(stream_=vertex, num_random_=num_random, num_disorder_=num_disorder)
```

`#!python calculation.dos()` is also called in the same script, unrelated to the operator — it's
just the ordinary, un-weighted total DOS, kept alongside as a reference curve. Because the Python
exporter's HDF5 writer only ever serializes the *first* registered `#!python custom_one()` vertex
(`calculation._custom_one[0]`, regardless of how many times you call `custom_one()`), spin-up and
spin-down are run as two separate KITEx jobs (two calls to `register_spin_projector`, two output
files), each producing its own `.h5`/`.dat` output — `afm_zigzag_dos_process.py` then loads all
four `.dat` files (clean/vacancy × up/down) and plots them together.

<figure>
    <img src="../../../assets/images/custom_vertex_operators/afm_zigzag_dos.png" style="width: 40em;" />
    <figcaption>Spin-up vs. spin-down total DOS, clean (left) vs. 5% vacancy (right). Clean: the
    two curves agree within stochastic uncertainty — exact model-level cancellation of the
    opposite edge polarizations, not bit-for-bit agreement of the plotted finite-sample estimate.
    Vacancy: they visibly split, by much more than that stochastic residual.</figcaption>
</figure>

### Running it

``` bash
# 1. Real-space Sz map: clean vs. 5% vacancy
python afm_zigzag_ribbon.py 0.0   # -> afm_zigzag_ribbon_clean-output.h5
python afm_zigzag_ribbon.py 0.05  # -> afm_zigzag_ribbon_vac5-output.h5
../build/KITEx afm_zigzag_ribbon_clean-output.h5
../build/KITEx afm_zigzag_ribbon_vac5-output.h5
python afm_zigzag_ribbon_process.py afm_zigzag_ribbon_clean-output.h5 afm_zigzag_ribbon_vac5-output.h5

# 2. Spin-resolved total DOS: clean vs. 5% vacancy, up vs. down (4 runs)
python afm_zigzag_dos.py up 0.0
python afm_zigzag_dos.py down 0.0
python afm_zigzag_dos.py up 0.05
python afm_zigzag_dos.py down 0.05
../build/KITEx afm_zigzag_dos_clean_up-output.h5
# ... (repeat KITEx for the other three .h5 files)
../build/KITE-tools afm_zigzag_dos_clean_up-output.h5 --DOS -N dos.dat \
    --CustomOne -E -4 4 1000 -N custom_clean_up.dat
# ... (repeat KITE-tools for the other three, matching custom_<tag>.dat names)
python afm_zigzag_dos_process.py
```

`afm_zigzag_bands.py` is a standalone, plain-numpy exact diagonalization of the same lattice
(bulk and ribbon bands) — no KITEx run needed — useful as a quick independent check of the
gap and edge-band energies before spending time on a full KPM run.

!!! example

    Run [the full script family][afm-ribbon-example] yourself, and try a larger `ly` (more ribbon
    width) or a different `vacancy_concentration` to see how the edge signal and its disorder
    sensitivity scale.

[afm-ribbon-example]: https://github.com/quantum-kite/kite-v2/blob/master/examples/afm_zigzag_ribbon.py
[configuration]: ../../api/kite.md#configuration
[calculation-custom_one]: ../../api/kite.md#calculation-custom_one
[calculation-custom_two]: ../../api/kite.md#calculation-custom_two
