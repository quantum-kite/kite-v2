## Orbital magnetization: a real-space spectral approach with a rank-one vertex

The [custom-vertex spin Hall page][custom-vertex-example] shows KITE's **rank-two** machinery
([`#!python custom_two()`][calculation-custom_two]), which evaluates a *two-operator* Kubo-Bastin correlator
$\mathrm{Tr}[T_m(\hat H)\,B\,T_n(\hat H)\,A]$. This page uses the complementary **rank-one** method,
[`#!python custom_one()`][calculation-custom_one], to compute a genuinely different kind of quantity: an
**energy-resolved spectral function of a single operator**, which upon integration up to the Fermi level yields
a ground-state expectation value. The operator here is the **orbital magnetic moment**, and the example
reproduces, at laptop scale, the real-space spectral approach to orbital magnetization of Vidarte *et al.*[^1]

### What orbital magnetization is, and why it is subtle

The orbital magnetization $\mathbf M$ is the magnetic moment per unit volume arising from the *orbital* (as
opposed to spin) motion of the electrons. Classically a magnetic moment is
$\mathbf m=\tfrac12\,\mathbf r\times(-e)\dot{\mathbf r}$, so the natural quantum operator for its $z$-component
is built from the position $\hat{\mathbf r}$ and the velocity $\hat{\mathbf v}=\dot{\hat{\mathbf r}}$. The
subtlety that makes orbital magnetization a decades-long theoretical problem is that $\hat{\mathbf r}$ is
**unbounded and ill-defined under periodic boundary conditions** — you cannot simply take a bulk Bloch-state
expectation value of $\hat r$. The modern theory of orbital magnetization resolves this in $\mathbf k$-space
(Xiao, Shi & Niu[^4]; Thonhauser, Ceresoli, Vanderbilt & Resta[^5]); the approach used here[^1] instead works
**directly in real space** with open boundaries, where $\hat r$ *is* well-defined, and expands the resulting
spectral function in Chebyshev polynomials — precisely what KITE's KPM engine is built for. The reference
defines

$$
\hat M_z \;=\; -\frac{ie}{2\hbar c\,\mathcal A}\,\big(\hat x\hat H\hat y-\hat y\hat H\hat x\big),
$$

with $e>0$ the elementary charge (the electron's own charge $-e$ is already the explicit minus sign) and
$\mathcal A$ the sample area — the commutator form quoted in the reference's abstract.

### Building the operator: the rank-one vertex, derived

`#!python examples/haldane_orbital_magnetization.py` defines the vertex as the **raw** commutator, with plain
real coefficients:

``` python
A = custom.Vertex(M, [[1.0, "rx.vy"],
                      [-1.0, "ry.vx"]])
```

Recall that operator strings apply **right-to-left**, so `#!python "rx.vy"` $=\hat r_x\hat v_y$ (with
$\hat v_y$ acting first). This vertex evaluates to exactly

$$
A \;=\; \hat x\hat H\hat y-\hat y\hat H\hat x,
$$

i.e. $A$ **is** the operator combination inside $\hat M_z$ above, with no extra coefficient — the whole
physical prefactor $-ie/(2\hbar c\mathcal A)$ is applied later, in post-processing (see below), not baked into
the vertex.

!!! Info "Why there's no `#!python i` in the vertex, and why that's correct"

    KITE's raw `#!python "vx"`/`#!python "vy"` DSL token is $[\hat H,\hat r]$ — missing the $i/\hbar$ factor of
    the textbook Hermitian velocity operator (a deliberate KITE convention, see
    [`#!bash KITE-tools --CustomOne`][kite-tools-customone]). $A$ above is built from **one** ("v" token per
    term, an odd count), so $\mathrm{Tr}[T_n(\hat H)A]$ comes out purely **imaginary**, not real — the genuine
    physical signal, not noise. `#!python custom_one()` auto-detects this parity directly from the vertex
    string (`#!python NumVelocities`) and `#!bash --CustomOne` uses it to reconstruct the correct (imaginary)
    component automatically — you do not need to insert a compensating `#!python i` yourself.

### How `custom_one` differs from `custom_two`

| | `#!python custom_one()` (this page) | `#!python custom_two()` ([spin Hall page][custom-vertex-example]) |
|---|---|---|
| operators | **one** vertex $A$ | **two** vertices $A$, $B$ |
| Chebyshev family | **single** | **double** (nested) |
| output | moment **vector** $\mu_n=\mathrm{Tr}[T_n(\hat H)\,A]$ | moment **matrix** $\Gamma_{mn}=\mathrm{Tr}[T_m(\hat H)\,B\,T_n(\hat H)\,A]$ |
| yields | an operator-weighted **spectral density** $\to$ ground-state expectation value | a **two-point response** (conductivity, spin Hall, …) |

Under the hood ([`#!python Src/Simulation/Custom/SimulationRankOne.cpp`][sim-rank-one]), `#!python custom_one()`
seeds a random vector $|r\rangle$, applies $A$ to it, then runs a single Chebyshev recursion generating
$T_n(\hat H)\,A|r\rangle$ and accumulates $\langle r|T_n(\hat H)\,A|r\rangle$ as the stochastic estimate of
$\mu_n=\mathrm{Tr}[T_n(\hat H)\,A]$.

### From moments to spectral density and magnetization

Unlike `#!python custom_two()`, `#!python custom_one()` **does** have a KITE-tools post-processing step:
[`#!bash KITE-tools --CustomOne`][kite-tools-customone] reconstructs the raw energy-resolved trace $S_{\rm
raw}(E)$ from the moments with the same Jackson-kernel machinery as `#!bash --DOS`, including the
$1/E_{\rm scale}$ Jacobian and the real/imaginary rotation this vertex's odd velocity count requires.

Two remaining normalization factors turn $S_{\rm raw}(E)$ into the actual physical density
$S(E)=\mathrm{Tr}[\hat M_z\,\delta(E-\hat H)]$ (both applied in
`#!python process_haldane_orbital_magnetization.py`):

1. **Per-orbital → per-area.** KITE's stochastic trace is normalized per total degree of freedom (verified
   directly: `#!bash --DOS` integrates to exactly $1$ over the whole spectrum, not the number of orbitals per
   cell). Converting to a genuine per-unit-area density multiplies by
   $N_{\rm orbitals}/\mathcal A_{\rm cell}$ (read directly from the output file's `#!bash NOrbitals` and
   `#!bash LattVectors`) — the per-cell factors cancel between the extensive trace and the extensive sample
   area, leaving this fixed ratio.
2. **Hopping-value rescaling.** KITE's `#!python "vx"`/`#!python "vy"` are built directly from the hopping
   values *as exported to the HDF5* — which `#!python python/kite/__init__.py` divides by `#!bash EnergyScale`
   before KITEx runs. So the vertex KITE actually evaluates is $A_{\rm computed}=A_{\rm physical}/E_{\rm
   scale}$, and reconstructing the physical density requires multiplying by $E_{\rm scale}$ to compensate.

With $e=\hbar=c=1$: $S(E) = 0.5\,E_{\rm scale}\,(N_{\rm orbitals}/\mathcal A_{\rm cell})\,S_{\rm raw}(E)$. Its
running integral $M(E_F)=\int_{-\infty}^{E_F}S(E)\,dE$ is the orbital magnetization up to Fermi level $E_F$.

### The Haldane model and why this phase is topological

The example uses the Haldane model[^3] — a **single-spin** Chern insulator — not the spin-doubled Kane-Mele
construction of the [spin Hall page][custom-vertex-example]. On the honeycomb lattice with two sublattices A/B,
nearest-neighbour hopping is $-t$ and the next-nearest-neighbour hopping carries a complex Haldane phase, $+\phi$
on the A–A bonds and $-\phi$ on the B–B bonds, with $t_2=t/3$, $\phi=\pi/2$, $\delta=0$ (no Semenoff mass).
At $\phi=+\pi/2$ the stored amplitude is $+i\,t_2$ on A–A over the bonds $[1,0]$, $[0,-1]$, $[-1,1]$ — the
*conjugate* of the assignment on the [Haldane page][haldane-example], which is why the Chern number quoted
below is $C=-1$ here and $+1$ there. Neither page is wrong; they build mirror-image crystals.

**The bulk gap is $|E|<1$, not $\sqrt3$.** The local Dirac-point mass is $3\sqrt3\,t_2\sin\phi=\sqrt3\approx1.73$,
but the lattice model's actual (smaller) *indirect* band gap — verified numerically to 10 significant figures
via [`#!python kite.visualize.hamiltonian_k`][kite-visualize] and independently via a
Fukui-Hatsugai-Suzuki lattice Chern-number calculation (converged, gap never closes from a $20\times20$ to
$120\times120$ k-mesh) — is exactly $|E|<1$ (the gap magnitude is an eigenvalue-only quantity, unaffected
by the convention correction below). Both calculations agree the filled/valence band has **Chern
number $C=-1$** for this bond-phase assignment and KITE's row=`#!python from_sub`/col=`#!python to_sub`,
$e^{+i\mathbf k\cdot\mathbf r}$ hopping convention (see
[`#!python hamiltonian_k`][kite-visualize]'s own docstring for that convention).

**Boundaries are OPEN, and this is mandatory:** the position operator entering the vertex is only well-defined
without periodic wrapping. A direct and physically important consequence is that the finite open sample hosts
**chiral edge states** that traverse the bulk gap and carry orbital magnetization — so, unlike the density of
states, the orbital-magnetization spectral density is generically **nonzero inside the bulk gap**.

**A small amount of Anderson disorder helps convergence.** `#!python haldane_orbital_magnetization.py` adds
weak uniform on-site disorder ($W=0.05$, well below the gap) on both sublattices and averages over several
disorder realizations — this converges the stochastic trace considerably faster than a fully clean, large
`#!python num_random_` run would on its own (matching the same lesson learned for the
[Kane-Mele disorder example][custom-vertex-example]). Note that the Haldane model has no particle-hole
symmetry, so the density of states — and hence the stochastic-trace convergence rate — genuinely differs
between $E>0$ and $E<0$; a `#!python num_random_` too low for the harder side shows up as visibly more
residual noise in $S(E)$ on that side, even though the two sides use the same disorder and moment count.

### Verified result

At $L=128$, $M=256$ moments, $R=800$ random vectors, $4$ disorder realizations, the full `#!python KITEx` run
takes about four and a half minutes on a laptop.

<figure>
    <img src="../../../assets/images/orbital_magnetization/haldane_orbital_magnetization.png" style="width: 34em;" />
    <figcaption>Top: energy-resolved orbital-magnetization spectral density S(E), in physical units. Bottom:
    its running integral M(E_F) (solid), against the k-space modern-theory prediction (dotted) evaluated
    across the full plotted energy range, not just the bulk gap (shaded).</figcaption>
</figure>

The upper panel shows bulk-band weight for $|E|\gtrsim1$, sharp resonance dips right at the gap edges, and a
roughly constant in-gap density from the finite-system **edge states**. The lower panel compares this
real-space result against the k-space modern theory of orbital magnetization[^4]<sup>,</sup>[^5] (Berry
curvature and orbital moment of each band, integrated over the Brillouin zone) evaluated at every $E_F$ across
the full spectrum — not restricted to the gap. The two agree closely across the entire range, including the
bulk-band region and the resonance features near the gap edges: the root-mean-square deviation between the two
curves is **~1% of the peak magnetization**. Inside the gap, $M(E_F)$ rises **linearly**; a fit restricted to
$|E|<0.8$ gives $\left.dM/dE_F\right|_{\rm fit}=0.157$, compared to the exact topological (Streda-relation)
prediction $-C/(2\pi)=0.1592$ for $C=-1$ — agreement to **~1%**.

!!! example

    Get more familiar with KITE: run [`#!python examples/haldane_orbital_magnetization.py`][haldane-om-example]
    and its post-processing yourself, and try tuning $\phi$ away from $\pi/2$ or turning on a Semenoff mass
    $\delta$ toward the transition at $\delta=\sqrt3$ — the in-gap slope of $M(E_F)$ should collapse as the
    phase becomes trivial.

[^1]: K. J. U. Vidarte, H. P. Veiga, J. M. Viana Parente Lopes, R. Cardias, A. Ferreira, T. P. Cysne, and T. G. Rappoport, "Real-Space Spectral Approach to Orbital Magnetization," [Phys. Rev. B, doi:10.1103/bhg8-c3rw](https://journals.aps.org/prb/abstract/10.1103/bhg8-c3rw) ([arXiv:2512.01575](https://arxiv.org/abs/2512.01575)).
[^3]: F. D. M. Haldane, [Phys. Rev. Lett. **61**, 2015 (1988)](https://doi.org/10.1103/PhysRevLett.61.2015).
[^4]: D. Xiao, J. Shi, and Q. Niu, [Phys. Rev. Lett. **95**, 137204 (2005)](https://doi.org/10.1103/PhysRevLett.95.137204).
[^5]: T. Thonhauser, D. Ceresoli, D. Vanderbilt, and R. Resta, [Phys. Rev. Lett. **95**, 137205 (2005)](https://doi.org/10.1103/PhysRevLett.95.137205).

[calculation-custom_one]: ../../api/kite.md#calculation-custom_one
[calculation-custom_two]: ../../api/kite.md#calculation-custom_two
[custom-vertex-example]: custom_vertex_operators.md
[haldane-example]: haldane.md
[haldane-om-example]: https://github.com/quantum-kite/kite-v2/tree/master/examples/haldane_orbital_magnetization.py
[sim-rank-one]: https://github.com/quantum-kite/kite-v2/tree/master/Src/Simulation/Custom/SimulationRankOne.cpp
[kite-tools-customone]: ../../api/kite-tools.md#kite-tools-customone
[kite-visualize]: ../../api/kite.md#kitevisualize
