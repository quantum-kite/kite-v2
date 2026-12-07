!!! Info

    This file describes the contents of the [`#!bash kite/examples/`][examples-folder-github]-folder.

## KITE Scripts
This folder contains various scripts with examples showing the functionalities of the KITE library. To execute a script, run

``` bash
python3 example.py
../build/KITEx example-output.h5
../build/KITE-tools example-output.h5
```

These Python scripts return a HDF5-file. These files can then be passed to the KITEx-executable to perform the core calculation.
Finally, the raw output data can be analyzed using the KITE-tools-executable.
Depending on the type of calculation, various output files will be created in the folder where the code was executed from.

!!! Info
    A few flagship examples get a full step-by-step write-up elsewhere in these docs, under
    **In Depth Examples**: [Graphene][graphene-example], [Haldane][haldane-example],
    [Phosphorene][phosphorene-example], [Optical Conductivity][optical-conductivity-example], and
    [Spectral Function (ARPES)][spectral-function-example]. They are only listed briefly below, with a
    link to the deeper write-up, to avoid duplicating that material.

## `examples/*.py`

These are pure-KITE scripts (using `kite.lattice.Lattice`, `python/kite/lattice.py`) — no pybinding dependency required.

**Lattice inspection (no KITEx/KITE-tools at all)**

| Script | What it demonstrates |
| --- | --- |
| `band_structure_graphene.py` | Tight-binding band structure of graphene computed directly from the lattice's own hoppings (`kite.visualize.hamiltonian_k`/`compute_bands`/`plot_bands`) — pure numpy, no KPM/Chebyshev run at all. A fast sanity check for a lattice definition (wrong sign/hopping/vector) before paying for an expensive KITEx run; verified against graphene's textbook E(Γ)=±3t, E(M)=±t, E(K)=0. |
| `lattice_visualization_demo.py` | The runnable script behind the [getting-started tutorial][lattice-tutorial]: builds a simple square lattice, plots its unit cell/Brillouin zone/k-path (`kite.visualize.plot_unit_cell`/`plot_brillouin_zone`/`make_path`), and computes its band structure (E(Γ)=-4t, E(X)=0, E(S)=+4t). |

**Density of states (DOS)**

| Script | What it demonstrates |
| --- | --- |
| `dos_graphene.py` | DOS of monolayer graphene. See the [in-depth Graphene write-up][graphene-example]. |
| `dos_checkerboard_lattice.py` | DOS of a 2D checkerboard-patterned (A/B site-colored) square lattice with only A-B nearest-neighbor hopping; note this gives a nodal-line Dirac-like dispersion, not the flat band associated with the (different) flat-band checkerboard/pyrochlore-derived lattice sometimes meant by the same name. |
| `dos_cube.py` | DOS of a simple cubic lattice (3D). |
| `dos_cubic_lattice_twisted_bc.py` | DOS of a simple cubic lattice with random twisted boundary conditions. |
| `dos_square_lattice.py` | DOS of a square lattice, automatic energy rescaling. |
| `dos_square_lattice_disorder.py` | DOS of a square lattice with on-site (`kite.Disorder`) disorder. |
| `dos_square_lattice_twisted_bc.py` | DOS of a square lattice with twisted boundary conditions. |
| `dos_t_symmetric_cubic_weyl_sm.py` | DOS of a time-reversal-symmetric cubic Weyl semimetal (two orbitals per site) with Anderson disorder [Pixley, Goswami & Das Sarma, PRB 93, 085103 (2016)]. |
| `dos_fu_kane_mele_model.py` | DOS of the Fu-Kane-Mele topological insulator on the diamond lattice [Fu, Kane & Mele, PRL 98, 106803 (2007)]. |
| `dos_vacancies.py` | Honeycomb lattice with structural vacancy disorder (`kite.StructuralDisorder`) at two different concentrations, one per sublattice. |
| `dos_dccond_square_lattice.py` | DOS and Hall (`xy`) DC conductivity of a square lattice threaded by a real, Peierls-substituted magnetic field (`kite.Modification(magnetic_field=...)`) — a lattice Landau-level / Hofstadter-type calculation, not a zero-field demo. |
| `dos_dccond_haldane.py` | DOS and DC (xy) conductivity of the Haldane model, with uniform on-site disorder on both sublattices. |

**Optical / DC conductivity**

| Script | What it demonstrates |
| --- | --- |
| `hbn_optcond2_vacancies.py` | **Second-order (nonlinear)** optical conductivity σ<sub>xxy</sub> of hexagonal boron nitride with vacancy disorder — not the ordinary linear σ<sub>ab</sub>(ω) computed elsewhere in this table. The gapped honeycomb (hBN) lattice is essential, not incidental: its onsite A/B potential breaks inversion symmetry, which is required for this third-rank response to be nonzero at all. See the docstring in the script itself for what its `special=1` flag actually skips in the C++ core. |
| `optcond_t_symmetric_cubic_weyl_sm.py` | Linear optical conductivity (\(\sigma_{xx}\)) of the T-symmetric cubic Weyl semimetal; a heavily-parallelized example. See also the [Optical Conductivity write-up][optical-conductivity-example]. |
| `dccond_graphene_magnetic_field.py` | DOS and Hall (`xy`) DC conductivity of graphene threaded by a real, Peierls-substituted magnetic field (`kite.Modification(magnetic_field=...)`) — a Landau-level / Hofstadter-type calculation on 128×128 unit cells with periodic boundaries and weak uniform on-site disorder on both sublattices. The lattice is dimensionless (`a = t = 1`), unlike `dos_graphene.py`; the quantity that carries the physics is the flux per unit cell, here 10/128 of a flux quantum. Post-process with `../build/KITE-tools ... --DOS --CondDC -F -4 4 400`. |
| `dccond_phosphorene.py` | Single-shot DC conductivity (`xx`/`yy`) of bilayer phosphorene. See the [in-depth Phosphorene write-up][phosphorene-example]. |
| `weyl_lt.py` | The same Weyl-semimetal optical-conductivity calculation as `optcond_t_symmetric_cubic_weyl_sm.py`, built using KITE's own `kite.lattice.Lattice` API rather than pybinding — compare directly against `pybinding/weyl_pb.py`. |

**Local density of states (LDOS) and spectral function (ARPES)**

| Script | What it demonstrates |
| --- | --- |
| `ldos_graphene.py` | Local density of states of graphene around a near-decoupled resonant impurity (a site with its 3 nearest-neighbor hoppings zeroed out and a strong onsite potential shift) — maps the resulting sublattice-polarized impurity-resonance LDOS pattern on a 10x10-unit-cell grid around the defect. |
| `arpes_bilayer.py` | One-particle spectral function (ARPES-like) of bilayer graphene with Rashba spin-orbit coupling, with uniform on-site disorder applied identically across all 8 sublattices. See [Disorder: adding the same disorder to several sublattices at once][disorder-list-shortcut] for how this script's disorder setup can be simplified. |
| `arpes_cubic.py` | One-particle spectral function of a simple cubic lattice with on-site disorder. |
| `arpes_tmd.py` | One-particle spectral function of a monolayer transition-metal dichalcogenide (3-band `dz2`/`dxy`/`dx2-y2` model), built from `kite.repository.group6_tmd.monolayer_3band()`. See the [in-depth Spectral Function write-up][spectral-function-example]. |
| `altermagnet_arpes.py` | Spin-resolved ARPES on a minimal 2D d-wave altermagnet (square lattice, Néel exchange + sublattice-swapped anisotropic NNN hopping): spin-up and spin-down Fermi pockets come out exactly 90°-rotated copies of each other, the defining altermagnet signature (zero net moment, non-relativistic spin splitting). Post-process with `process_altermagnet_arpes.py`. See the [in-depth write-up][altermagnet-example], including the full Bloch Hamiltonian. |
| `piflux_ldos_map.py` | Real-space local-density-of-states map (`calculation.ldos_map`) around a single vacancy in a π-flux (Dirac) square lattice, at the Dirac-point energy. Post-process with `process_piflux_ldos.py`. See the [in-depth write-up][markov-maps-example]. |
| `weyl_spectral_map.py` | Momentum-space spectral-function map (`calculation.spectral_map`) of a 3D Weyl semimetal, showing the Weyl-node iso-energy ring contours. Post-process with `process_weyl_spectral.py`. See the [in-depth write-up][markov-maps-example]. |
| `ldos_spin_operator_validation.py` | Cross-validates `calculation.ldos()`/`ldos_map()`'s `operators=` parameter (the operator-weighted local spectral density Tr[O·Im G(r,r,E)], e.g. spin-resolved LDOS) on the `altermagnet_arpes.py` lattice: runs both the exact and stochastic methods for the same Sz operator and checks they agree, plus a single-orbital-projector regression check against the plain (non-operator) LDOS/map. Post-process with `ldos_spin_operator_validation_process.py`. |
| `afm_zigzag_bands.py` | Standalone plain-numpy exact diagonalization (no KITEx) of a bearded/Klein-terminated graphene ribbon with a fixed staggered Néel mass: bulk bands (Gamma-K-M-Gamma) and ribbon bands, showing the bulk gap and the near-flat edge bands close to E=&plusmn;&Delta;. A quick, cheap check of the model before running the KPM examples below. |
| `afm_zigzag_ribbon.py` | Real-space Sz map (`ldos_map(operators=[...])`, one operator per sublattice) of the same Néel-gapped bearded/Klein ribbon, clean vs. ~5% vacancy concentration (both spin channels removed at the same site). Post-process with `afm_zigzag_ribbon_process.py`. See the [in-depth write-up][afm-ribbon-example]. |
| `afm_zigzag_dos.py` | Spin-resolved *total* DOS (`custom_one()` with spin projectors, not Sz) of the same ribbon, clean vs. ~5% vacancy, spin up vs. down as four separate KITEx runs. Post-process with `afm_zigzag_dos_process.py`. See the [in-depth write-up][afm-ribbon-example]. |
| `rashba_zeeman_spin_texture.py` | Real-space spin-density texture (Sx, Sy, Sz, via `ldos_map(operators=[...])`) around a single vacancy in a Rashba+Zeeman honeycomb lattice (the Qiao et al. PRB 82, 161414(R) (2010) QAHE model, reusing `rashba_edelstein_graphene.py`'s lattice). Shows a statistically-significant, tightly localized in-plane (Sx,Sy) texture from Rashba spin-momentum-locked scattering off the defect, against a broad uniform Sz background from the Zeeman term. Post-process with `rashba_zeeman_spin_texture_process.py` (arrow/quiver + color-map figure, significance-gated to avoid plotting stochastic noise as signal). |

**Custom two-operator (Vertex) correlation functions**

| Script | What it demonstrates |
| --- | --- |
| `kane_mele_spin_hall.py` | The Kane-Mele model's quantized spin Hall conductivity, computed via `custom.Vertex` + `calculation.custom_two` (spin current vertex `A = (1/2){v_x, s_z}`, `s_z` built from `add_orbital_index`/`add_orbital_coupling`). Shows a genuinely flat plateau at σ ≈ −2.02 across the bulk gap. Post-process with `kane_mele_spin_hall_process.py`. See the [in-depth write-up][custom-vertex-example]. |
| `kane_mele_spin_hall_disorder.py` | Extension of `kane_mele_spin_hall.py`: sweeps onsite Anderson disorder strength and shows the spin Hall plateau eroding once disorder approaches/exceeds the bulk gap scale. See the [in-depth write-up][custom-vertex-example]. |
| `rashba_edelstein_graphene.py` | The Rashba-Edelstein effect on the same spin-doubled honeycomb lattice, computed via `custom.Vertex` + `calculation.custom_two` with a **bare spin-density** vertex `A = s_x` (no velocity symmetrization) and `B = v_y`. Turning on Rashba SOC (inversion-breaking) gives a clear plateau; a Kane-Mele-only control (inversion-symmetric) stays near zero. Post-process with `rashba_edelstein_graphene_process.py`. See the [in-depth write-up][rashba-edelstein-example]. |

**Custom one-operator (Vertex) spectral functions**

| Script | What it demonstrates |
| --- | --- |
| `haldane_orbital_magnetization.py` | Orbital magnetization of the Haldane Chern insulator (C=-1 for the stored Haldane phase orientation and KITE's hopping/ARPES convention) via `custom.Vertex` + `calculation.custom_one` (rank-one trace `Tr[Tn(H)·A]`, `A = x·H·y − y·H·x`). The reconstructed magnetization slope across the bulk gap matches the exact k-space (Streda-relation) prediction `-C/(2π)` to ~1%. Post-process with `../build/KITE-tools ... --CustomOne` then `process_haldane_orbital_magnetization.py`. See the [in-depth write-up][orbital-mag-example]. |

**Real-time wave-packet propagation**

| Script | What it demonstrates |
| --- | --- |
| `spin_precession_simple.py` | The simplest possible introduction to `calculation.gaussian_wave_packet()`: textbook Larmor precession of a spin-1/2 in a uniform transverse field (a toy on-site coupling, not a simulated electromagnetic field — see the script's docstring), on a plain square lattice with no other physics. Matches the exact analytic solution to machine precision (~1e-13) over more than one full period, with zero dephasing (the coupling is k-independent). Post-process with `spin_precession_simple_process.py`. See the [in-depth write-up][time-evolution-example]. |

**Custom local potential**

| Directory | What it demonstrates |
| --- | --- |
| `custom_local_potential/` | A worked example of KITE's custom local (site- and orbital-dependent) potential mechanism. See the [dedicated write-up][custom-local-potential-example] for the full explanation. |

**Utility / plotting helper scripts**

The folder also contains a handful of non-calculation helper scripts that are not examples in their own
right: `process_cond.py`, `process_statistics.py`, `process_arpes.py` and `process_single_shot.py`
(post-processing helpers used by some of the scripts above — `process_arpes.py` reads the spectral
function written by the `arpes_*.py` scripts, `process_single_shot.py` the single-shot DC
conductivity, which needs no KITE-tools pass), plus
`myaux.py`, `kite_style.py`, and `kite.mplstyle` (shared plotting/style helpers).

One further script is a test companion rather than an example: `graphene_custom_two_xx_check.py`
runs plain graphene through both `conductivity_dc(direction='xx')` and the generic
`custom_two([vx, vx])` machinery in a single KITEx run, so the two reconstructions of the same
longitudinal conductivity come from an identical Hamiltonian. It is deliberately small and cheap —
it exists to support `tests/custom_two_same_vertex_sign_regression.py`, not to produce a
publication-quality curve.

## `examples/pybinding/*.py`

The scripts in this subfolder still depend on [Pybinding](https://docs.pybinding.site/), which is now an
optional extra for KITE (`pip install -e ".[pybinding]"`), not a core dependency. See
[`examples/pybinding/README.md`][pybinding-readme-github] for the up-to-date, detailed rationale; in short:

| Script | Why it still needs pybinding |
| --- | --- |
| `dos_mixed_disorder.py`, `dos_on_site_disorder.py`, `dos_optcond_gaussian_disorder.py` | Use `pybinding.repository.graphene`, a built-in lattice template, instead of defining the lattice by hand. |
| `dos_twisted_bilayer.py` | Uses pybinding's own `Model`/`kpm`/`translational_symmetry` workflow directly, not just lattice construction — a fundamentally different workflow from KITE's. |
| `weyl_pb.py` | Builds its lattice with `pb.Lattice(...)` for direct comparison against the equivalent top-level `weyl_lt.py`, which uses KITE's own lattice API instead. |

`run_all_examples.py` in this folder runs and cleans up all of the pybinding-dependent examples above.

## `examples/paper/`

This folder reproduces the figures from KITE's own paper (`rsos.191809.pdf`), organized into one
subdirectory per paper section. A one-line summary of each is enough here; see
[Examples from KITE's Paper][paper-examples-page] for more, and browse each subdirectory's `Input`/`Output`
folders directly for the full scripts.

| Subdirectory | Summary |
| --- | --- |
| `Section_4_A_twisted_bilayer` | DOS of twisted bilayer graphene, relaxed and unrelaxed, at several energy resolutions. |
| `Section_4_B_topology` | Quantum anomalous Hall effect: optical and DC conductivity of a Kane-Mele honeycomb lattice with Rashba SOC, exchange terms, and Gaussian disorder. |
| `Section_4_D_electronic_structure_I` | ARPES (one-particle spectral function) of bilayer graphene with Rashba SOC and vacancy disorder. |
| `Section_4_D_electronic_structure_II` | Local density of states (LDOS) of the Haldane model with vacancy disorder. |
| `Section_4_E_spintronics` | Time-evolution of a Gaussian wave-packet in a Kane-Mele/Rashba honeycomb lattice, with and without magnetic (Anderson) disorder. |
| `Section_4_F_Magnetic_Field` | DOS of bilayer phosphorene in a magnetic field, at large system sizes. |
| `Section_4_G_molecules` | DOS of individual polycyclic aromatic hydrocarbon molecules (benzene through pentacene/oligoacenes) with on-site disorder. |
| `Section_6_benchmarks` | Performance benchmarking scripts (DOS of graphene with nearest- and next-nearest-neighbor hoppings) used to generate the paper's scaling/benchmark plots. |

## Running everything at once

`run_all_examples.py` only exists under `examples/pybinding/` (there is no top-level runner for the
`kite.lattice`-based scripts elsewhere in this folder) and only covers that subfolder's
pybinding-dependent scripts. From `examples/pybinding/`, all of them can be generated automatically by
running

``` bash
python3 run_all_examples.py
```

After running this command, all the pybinding-dependent examples will be executed. This can take
several minutes. Besides the output files, like *name-dos.dat*, plots will be given for the *DOS*,
*optical conductivity* and *DC conductivity*.

To clean up the folder after running all the examples, execute the following commands (still from
`examples/pybinding/`)

``` bash
python3
>>> import run_all_examples
>>> run_all_examples.clean()
>>> exit()
```

[examples-folder-github]: https://github.com/quantum-kite/kite-v2/tree/master/examples
[pybinding-readme-github]: https://github.com/quantum-kite/kite-v2/tree/master/examples/pybinding
[paper-examples-page]: paper.md
[custom-local-potential-example]: custom_local_potential.md
[disorder-list-shortcut]: ../disorder.md#adding-the-same-disorder-to-several-sublattices-at-once
[lattice-tutorial]: ../tb_model.md
[markov-maps-example]: ../examples/markov_local_maps.md
[custom-vertex-example]: ../examples/custom_vertex_operators.md
[orbital-mag-example]: ../examples/orbital_magnetization.md
[rashba-edelstein-example]: ../examples/rashba_edelstein.md
[time-evolution-example]: ../examples/time_evolution.md
[altermagnet-example]: ../examples/altermagnet_arpes.md
[graphene-example]: ../examples/graphene.md
[haldane-example]: ../examples/haldane.md
[phosphorene-example]: ../examples/phosphorene.md
[optical-conductivity-example]: ../examples/optical_conductivity.md
[spectral-function-example]: ../examples/spectral_function.md
[afm-ribbon-example]: ../examples/afm_zigzag_ribbon.md
