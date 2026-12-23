# Changelog

All notable changes to KITE are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and KITE uses
[semantic versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `#!python Calculation.conductivity_optical_custom(vertex_a, direction, ...)` computes the
  optical (AC) conductivity describing the response of a measured operator to a field along
  a Cartesian direction. Taking the operator to be a spin current gives the optical spin Hall
  conductivity. KITE-tools writes the result to `#!bash custom_optical.dat`.

  The optical conductivity needs a diamagnetic term as well as a paramagnetic one, and that
  term is fixed once the operator and the direction are chosen rather than being a free
  input — so the function takes the measured operator and a direction, and builds it. Its
  job is to cancel the frequency-independent part of the paramagnetic term, so a wrong one
  would leave a spurious 1/ω divergence rather than a small error.

  Asking for the velocity operator and the matching direction reproduces the existing
  `#!python conductivity_optical()`, and the two agree: both the moments and the
  reconstructed conductivity match to within the difference expected from the independent
  random vectors each draws, in the longitudinal and the transverse orientation alike.

  Read the result away from ω → 0. The two terms are individually large and must cancel
  under a 1/ω prefactor, so a finite Chebyshev expansion leaves a residual that does not
  cancel and the curve near the origin is unreliable. This is a property of the formulation;
  the remedy is more moments, and a low-frequency value should be checked for convergence
  rather than trusted from one run.

### Fixed

- A `#!python kite.custom.Vertex` created without an operator list was born holding the
  operators of the previous one, and the two shared a list from then on. The constructor
  declared `#!python stream_ = []`, and a list written as a default argument is built once,
  when the `#!bash def` runs, rather than per call. The two vertices of a
  `#!python custom_two` are A and B of Tr[T_n A T_m B], so a contaminated B changes the
  operator whose trace KITE computes, with no error raised anywhere. The parity check in
  `#!python _count_velocity_operators` is the one thing placed to notice, and it only fires
  when the mixed terms carry different velocity counts — two vertices built as `#!python "vx"`
  and `#!python "vy"` both count one, so it stays silent and the run completes on the wrong
  operator. The examples that ship with KITE pass their operator list to the constructor and
  were never affected; the exposure was to anyone using `#!python add_operator`, which is the
  route the class itself offers.

- Three of the four comparisons in the second-order optical conductivity regression
  asserted nothing. The directory ran with the uniform probe, and on a honeycomb the
  three nearest-neighbour bond vectors sum to zero, so the velocity operator annihilates
  that probe and every quantity built from it collapsed — zero against zero, passing
  whatever KITE produced. It now runs seeded, and two of the three carry their real
  values. The third is a true zero, for a different and now recorded reason, and is
  asserted as one. The directory's tolerance was also absolute where the data is float32:
  it sat exactly on the run-to-run floor, so the verdict depended on which run you got.
  It is relative now, with an absolute floor for the array that is genuinely zero.

- The diamagnetic term of the optical conductivity was biased low by a boundary effect.
  `#!cpp Velocity()` reads its source vector's halo, but the one-vertex driver exchanged
  the halo of the *destination* instead and never of the source — alone among the three,
  since the two- and three-vertex drivers both do it correctly. Every hopping whose far
  end lay outside the local domain therefore multiplied a zero, dropping one term per
  bond leaving the non-ghost region. The deficit was an exact count of those bonds, so it
  behaved as a surface term: 4.6% on a 64x64 lattice over four domains, 1.2% at 128x128.
  It affected `#!python conductivity_optical`'s `#!bash Lambda` and
  `#!python conductivity_optical_nonlinear`'s `#!bash Gamma0`; the DC conductivity goes
  through a different driver and was never affected. On the clean graphene fixture
  `#!bash Lambda_0` now reads -0.483870950 against an exact -0.48387096, where it used to
  be 4.6% short. Two stored references encoded the old numbers and have been regenerated.

- A vertex written with several direction indices in one token counted as one velocity
  operator instead of several. `#!python "vxy"` is the double commutator [[H, x], y] and
  the C++ counts it as two, but the Python counted tokens rather than indices, so a
  vertex built that way recorded the wrong parity. The parity decides whether the
  physically meaningful part of the trace is the real or the imaginary one, so an odd
  count misread as even kept the wrong half.

- `#!python custom_one_local` kept the wrong half of its moments for a velocity-carrying
  vertex. The velocity count was never written to the file for the local variants, so the
  reader always took the real part. For a vertex built from an odd number of velocity
  commutators — anti-Hermitian, since KITE's raw `#!python "v"` is a commutator with no
  factor of i — the real part is the commutator rather than the anticommutator, and such a
  vertex passed through the projection intact instead of being handled. The count is now
  written and used, as it already was for `#!python custom_one`. Files written before this
  carry no such dataset and are read exactly as before.

- A malformed input file is refused instead of corrupting memory. The HDF5 reader filled
  the caller's buffer from whatever extent the file declared, never comparing it against
  the destination, so a file whose scalar was really a vector — a truncated download, or
  one written by a different version of KITE — wrote past the end of a stack variable. It
  now names the dataset, says how many elements it holds and how many were expected, and
  stops. In the same family, `#!bash --CustomTwo` used to size its moment matrix from a
  `#!bash NumMoments` read out of the file without checking it against the shape of the
  `#!bash Gamma` it then read into: a file that disagreed with itself printed `Complete`,
  exited 0, and wrote a peak of 37.1 where the right answer is 44.7 — an error larger than
  the signal.

- KITEx compiles with warnings enabled. The warning hook in the build had been empty since
  it was added, so the binary was built with none at all. Turning `#!bash -Wall -Wextra` on
  found two of the defects fixed in this release: nine arrays allocated with `#!cpp new[]`
  and freed with scalar `#!cpp delete`, and a member read before its constructor had run.
  Four classes of warning are errors; the rest are reported, since the tree still produces
  around 820 of them, almost all unused parameters in generic code.

- The magnetic-field conductivity example suggested a command that integrated on too
  coarse an energy grid. `#!bash KITE-tools` defaults to 513 points for the Kubo-Bastin
  energy integration, and at `#!python num_moments=512` over a band of width 7.92 that is
  a step equal to the finest Chebyshev oscillation the expansion still carries, so the
  integration samples it at its Nyquist rate and aliases. The visible effect was a rigid
  offset: the Hall curve lost its oddness in the Fermi level and the plateau read
  0.91 $e^2/h$ per spin instead of the quantised 1. The example now suggests
  `#!bash -E 1025`; keep it above twice `#!python num_moments`.

- The Kane-Mele disorder example ran one random vector, so its curves showed sampling
  noise rather than disorder. It now runs a larger lattice with ten samples per curve,
  in about 80 seconds, and carries the plotting code that produces the figure on its
  documentation page.

- Example figures follow the style of the published ones again: no grid, plain titles,
  a full box. Two of them no longer burn a paragraph of explanation into the image.

- KITEx now stops when the Chebyshev recursion diverges, which means the rescaled
  spectrum is not contained in $[-1, 1]$ and `#!python spectrum_range` does not cover the
  model as configured. The run used to finish, exit 0 and write moments of order 1e85
  against a physical bound of 1.

- The pure-Rashba figure on the Rashba-Edelstein page showed $\chi_{yx}$ at twice its size.
  It was generated before the two-velocity normalisation was corrected, and has been
  regenerated from a fresh run.

- A hopping address that decodes outside the lattice is refused with a diagnostic. A
  destination cell written as a negative number used to pass the check and crash KITEx
  with a segmentation fault while reading past the orbital table.

- Several physics statements on the antiferromagnetic zigzag ribbon page, and the
  quantization argument on the custom-vertex page: the Kane-Mele spin Hall plateau is
  pinned by $s_z$ conservation, which makes each spin block a Chern insulator, not by
  time-reversal symmetry alone. A Rashba term leaves the phase intact and unpins the value.

- `#!bash --CondDC` and the other readers no longer turn a NaN that came from the input
  file into a plausible occupation of one half; only the genuine zero-temperature case at
  the Fermi energy is substituted.

- Four more models that KITEx cannot represent, or read wrongly. A hopping whose address
  overflows into the orbital field is refused instead of silently naming a different bond.
  Direction code 6 resolves to `#!bash yz`, not `#!bash yx`. The custom local potential flag
  defaults to zero rather than to whatever was in memory. The energy shift is applied in
  `#!python custom_singleshot_two` and in the Gaussian wave-packet propagator, which had
  been dropping it.

- `#!bash cmake` now fails at configure time when the toolchain has no OpenMP, and when
  HDF5 is absent, instead of at link time with an unresolved-symbol error that names
  neither.

- `#!bash --CustomTwo` reported every two-velocity response at twice the right size, and
  with the wrong sign whenever the two vertices differed. It now agrees with
  `#!bash --CondDC` on the same trace, which is the reader anchored to the quantized
  Haldane plateau. There were two causes. The normalisation carried a factor of 2 that
  `#!bash --CondDC`'s does not. And the overall sign came from a runtime test of whether
  the moment matrix was more than half imaginary — a stochastic quantity — which returned
  one sign for a longitudinal pair and the other for a Hall pair. A quantized Kane-Mele
  plateau now reads +1, and the output file says so in its header, which it previously had
  not written at all. `#!python examples/kane_mele_spin_hall_process.py` and
  `#!python examples/rashba_edelstein_graphene_process.py` carried the matching pair of
  errors and were corrected with it.

- Six KITE-tools readers used a parameter other than the one asked for.
  `#!bash --CondOpt2` without `#!bash -R` used its own sentinel, -8.8888, as the frequency
  ratio instead of the built-in 1. `#!bash --CondOpt1` ignored the temperature in the file
  and used the 0.001 eV default. `#!bash --ARPES` and `#!bash --CustomTwo` read their
  temperature and Fermi range as if already rescaled, and `#!bash --CustomTwo` divided its
  temperature by the energy scale a second time. At zero temperature the readers returned
  NaN at the chemical potential rather than the limit. Every reader now also says whether
  the energy grid resolves the temperature asked for, and marks a value `(default)` only
  when it really is one.

- `#!bash examples/dos_vacancies.py` ignored its own hopping parameter.
  `#!python honeycomb_lattice()` takes `#!python t` as an argument and then overwrote it
  with 2.8 eV, contradicting both its own signature and the module docstring's statement
  that energies are in units of |t| = 1. With automatic scaling that put the exported
  energy scale at 16.8 where the documented unit was 1, so every energy a reader compared
  against the page was out by that factor.

- Four model definitions that KITE cannot represent were accepted at export and produced a
  file that ran cleanly and described a different system. A hopping whose
  `#!python relative_index` reaches past the first-neighbour unit cell is now refused: the
  destination cell is stored as D base-3 digits, so a component of 2 does not reach a
  further cell — it carries into the digit above, which for the last direction is the
  orbital field, and the result is a valid file, a clean run and the spectrum of a
  different Hamiltonian. A one-dimensional lattice is now refused, because KITEx
  specializes its Chebyshev vector for 2D and 3D only and a 1D system runs to completion
  returning identically zero moments; the message gives the decoupled-copies construction
  to use instead, which is cheaper than one chain rather than dearer. A
  `#!python gaussian_wave_packet` spinor whose length does not match the orbitals per unit
  cell is now refused, since KITEx reads a fixed stride and a mismatched row silently seeds
  the wrong orbitals. A `#!python Disorder()` that was constructed but never given an
  `#!python add_disorder()` call is now named as such, instead of raising a
  `#!python TypeError` that mentions neither the object nor the omission.

- `#!python ldos_map` and `#!python spectral_map` are now refused on a real Hamiltonian.
  Both drivers seed a random-phase vector, so KITEx compiles them only for a complex scalar
  type; with `#!python is_complex=False` the run printed `#!bash Calculating LDoS.`, exited
  successfully, and wrote no map dataset at all.

- `#!bash tests/start_tests.sh` reported success whatever the numbers did. Every
  `#!bash tests/*/test.py` prints its verdict — `#!bash OK`, `#!bash Problem` or
  `#!bash ERROR` — and then exits 0 in all three cases, and the driver neither captured
  those verdicts nor aggregated them, so a run in which every single directory failed still
  ended successfully. That is why the suite had been kept out of CI: wired in as it stood,
  it would have added a green light rather than a check. The driver now exits non-zero on a
  `#!bash Problem`, on an `#!bash ERROR`, on a directory that prints no verdict at all, and
  on a run that reaches no directory — the last two because a suite that executes nothing is
  the easiest kind to mistake for one that passed. It also checks up front that
  `#!bash python` resolves, since every test is invoked by that name: without it, every
  directory failed to start, none printed a verdict, and the whole run finished in fourteen
  seconds reporting success.

- `#!python kite.visualize.hamiltonian_k()` refused a two-dimensional lattice written with an
  explicit third component. Declaring `#!python a1=[x, y, 0]` rather than `#!python a1=[x, y]`
  is a form the rest of KITE accepts, and several shipped models use it, but the preview
  Hamiltonian zero-padded only the sublattice offset and never the bond vector, so it raised
  `#!python ValueError` instead of returning `#!python H(k)`. It took
  `#!python kite.bounds.estimate_bounds()` down with it, which is the function that keeps a
  user off a too-narrow `#!python spectrum_range` — the setting that makes the recursion
  diverge while the run still exits 0. Either declaration now gives the same `#!python H(k)`.

- The documentation catalogue and its cross-references. Five shipped scripts were missing from
  `examples/README.md` — which is also the *Additional examples* page, through a symlink — so
  they were invisible to anyone browsing the documentation: `dccond_graphene_magnetic_field.py`
  now has a catalogue entry, `spin_precession_simple_process.py` is named on the row of the
  example it post-processes, and `process_arpes.py`, `process_single_shot.py` and the test
  companion `graphene_custom_two_xx_check.py` are described in the helper-script section. Four
  reference-style links resolved to nothing and rendered as raw bracket text while the strict
  build stayed green (`api/kite.md`, `documentation/calculation.md`, `documentation/disorder.md`),
  and the spectral-function page sent readers to a personal fork for a script that ships here.

- `#!python calculation.custom_one_local()` seeded the wrong site. The index it built for the
  starting ket used the local, ghost-padded extent of the first direction as the orbital
  stride, where the global cell count was wanted, so on a lattice with more than one orbital
  per cell it returned sublattice A's moments for B, and at any position other than the
  origin it returned zeros. A zeroth moment of 0 cannot occur — it is 1 by normalisation,
  whatever the Hamiltonian — so the output was recognisably impossible rather than merely
  wrong, but nothing said so. It is correct now for every position and orbital, in 1D, 2D and
  3D, with or without domain decomposition, and agrees digit for digit with
  `#!python calculation.ldos()` at the same site for an identity vertex.

- `#!bash --LDOSmap` and `#!bash --SpectralMap` announced an energy and a broadening that
  were not the ones asked for, too large by the factor `EnergyScale`. The energy and sigma of
  those calculations are inputs: `#!python kite` writes them to the file in eV and KITEx
  converts them as it reads, so the readers were applying the inverse of a conversion that
  had not happened. A script asking for `#!python sigma_=1e-2` on a model with
  `EnergyScale = 3.1` was told `#!bash sigma = 0.031 eV`. Only the label was affected; every
  computed value was and remains correct.

- `num_moments` is checked against the step the C++ accumulation actually takes, in both
  Python and KITEx. Nothing checked it correctly before: the C++ guards tested that the
  count was *even*, while five of the calculations advance in blocks of `MEMORY` (16 by
  default), so a count such as 200 — even, but `200 % 16 == 8` — passed every guard and the
  last block read and wrote past the end of the matrix. Whether that faulted depended on
  where the allocation happened to land, so `conductivity_dc` could print `Done.`, exit 0
  and hand back numbers computed partly from memory it did not own. `arpes` accepted an odd
  count and exited 0 the same way; `dos` aborted with a signal instead of an error.

  Both layers now cover all ten calculations that carry a moment count, under whichever of
  the two rules applies — even for `dos`, `ldos`, `arpes`, `custom_one` and
  `custom_one_local`; a multiple of `MEMORY` for the three conductivities, `custom_two` and
  `custom_two_local`. `#!python kite` refuses before writing the file and names the
  calculation, the value given and the nearest counts that work. KITEx checks the file again
  as it opens it, which is what catches an HDF5 written by hand, and does so before starting
  its threads — the previous check ran inside the parallel region, where exiting raced with
  the HDF5 teardown in the other threads and turned the same bad input into a segfault in
  eleven runs out of twelve and a clean error in the twelfth.

- `import kite` printed `SyntaxWarning: invalid escape sequence '\\i'` on every import. A
  docstring documenting the `twisted` boundary option used the mathematical `\\in` without an
  `r` prefix. The docstring is now raw; its text is unchanged. Python has said this warning
  becomes a `SyntaxError`, so the package would eventually have failed to import.

- The example sweep's own guard stopped running. `verdict()` in
  `tests/run_all_examples.py` grew a fourth return value when deferred failures were
  introduced, and `tests/sweep_exit_status_regression.py` kept unpacking three, so five
  of its cases raised before asserting anything. The gate was widened in the same change
  that disabled the check on it. The exit decision now lives in one function,
  `exit_status`, which both the sweep and its guard call, so neither restates the rule.

- `examples/ldos_graphene.py` asked for a spectral range of `[-2.8, 2.8]` eV while using
  `t = 2.8` eV. Graphene's bandwidth is ±3t = ±8.4 eV, so the range was too narrow by a
  factor of three, the Chebyshev recursion diverged, and the example wrote local densities
  of order 1e41 while still exiting 0. The range now brackets the spectrum with margin.
- `tools/tests/next7/config.py` could not run at all: `Calculation.arpes` takes a required
  `weight` argument, one entry per orbital, and the script passed none.
- `examples/spin_precession_simple_process.py` failed to read its own output under NumPy 2.
  `timestep` is stored as a length-1 array, and converting one of those to a Python scalar
  has been an error since NumPy 2.
- `tests/run_all_examples.py` crashed while reporting an example that had timed out,
  instead of reporting it: the timeout carries undecoded output buffers even when the
  subprocess call asked for text.
- The build routes that are not CMake — the plain `makefile` and `compile_script.sh` — did
  not build the Gaussian wave-packet propagation, so the same source produced binaries
  with different capabilities depending on how it was compiled.

### Added

- Continuous integration now runs the per-directory regression suite,
  `#!bash tests/start_tests.sh`, in a job of its own. It is the only thing in CI that checks
  a physical result rather than that the code builds and runs: 23 directories that each
  generate an HDF5 file, run KITEx — and KITE-tools where it applies — and compare the
  result against a checked-in reference. Roughly 80 seconds of comparisons on top of the
  build, in parallel with the existing jobs.

- `#!python Calculation.gaussian_wave_packet` accepts `timestep_physical` as an alternative
  to `timestep`. The first is in physical time, the second in the rescaled units KITEx
  propagates with; give exactly one. With `timestep_physical` the physical step is the one
  you asked for whatever `spectrum_range` is — including when KITE estimates the bounds
  itself, where the rescaled value could not have been computed in advance. The output file
  carries both. A step that is zero, negative or not finite is now refused at export: the
  whole chain used to accept one and run to completion on it.

- Continuous integration now builds and runs KITE through the Ubuntu `apt` recipe of
  the installation page, in a job named `build-and-test-apt`. That route was the only
  set of dependency instructions on the page that nothing exercised: the Ubuntu job
  already there installs through conda, which says nothing about `apt`.

### Changed

- The installation page is organised for someone installing KITE for the first time,
  rather than for someone working out why an install failed. It now runs: download, pick
  a route, dependencies, build, check it worked, Docker, common issues. Conda comes first
  of the routes, being the one that needs no dependency hunting and the one covered on
  both platforms. The list of dependencies says plainly that the route installs them, so
  it reads as what KITE needs rather than as a step to carry out. Common issues are keyed
  on the symptom a reader arrives with — CMake not finding HDF5, or a link step failing
  on missing `#!cpp H5::` symbols — instead of on the subsystem at fault.

- Two statements on the installation page had outlived what they described, and both told
  a first-time reader that KITE is less tested than it is. The page said `#!bash pytest tests/`
  collects seven cases of the directory because the project does not override pytest's
  default pattern, and that not all of them pass: the pattern has since been overridden,
  the whole directory is collected, and it passes. It also said continuous integration runs
  only a subset and that a green check mark says nothing about the suite, which stopped
  being true when the per-directory regression job was added. Both are corrected.

- How to run the test suite, and what continuous integration covers, moved to a section
  of their own at the end, which opens by saying that nothing in it is needed to use KITE.
  The material is for someone contributing to KITE, and it sat in the middle of the
  instructions for someone trying to install it.

- Native Windows is still unsupported through Docker, and the page still says so, but it
  no longer argues the case by listing the C++ constructs the Microsoft compiler rejects.
  The conda section no longer explains at length why it does not clash with Homebrew or
  MacPorts, keeping the check that actually catches the mistake.

- The documentation site no longer loads Mermaid. No page contains a Mermaid diagram, so
  a 2017 copy of the library was being fetched from a third-party CDN, without an
  integrity hash, on every page, and never called.

- `#!python spectrum_range` is written correctly on the optimization page. The page gave
  the window as the midpoint plus or minus half the energy scale, while the code takes the
  scale to be the half-width, so the two disagreed by a factor of two.

- `#!bash pytest tests/` collects the whole suite. There was no pytest configuration, so
  collection fell back to the default `#!bash test_*.py` glob, which almost no file here
  matches: the documented way to run the suite gathered 7 tests out of more than 1200 and
  reported green. The suite now also runs on every push, so a false green cannot survive a
  commit. Tests that had outlived the code they were written for — several of them guarding
  documentation prose that was deliberately removed — have been retired rather than left
  red.

- The automatic energy scale, used whenever `#!python spectrum_range` is not given, now
  comes from the model rather than from a rule of thumb. It was
  `#!python max_onsite + 6*max_hopping`, which assumes every site has six neighbours and
  ignores disorder entirely: for graphene it returned twice the true half-bandwidth, halving
  the resolution at a given `#!python num_moments`, while for a simple cubic lattice it put
  the band edge exactly on ±1, where the Chebyshev reconstruction weight diverges. KITE now
  diagonalises the Bloch Hamiltonian the lattice already defines and adds the disorder
  contributions on top. If the band-edge scan cannot run, it falls back to a Gershgorin row
  sum, which still accounts for the disorder and still carries the headroom — never to a
  bound that quietly drops either, since a too-narrow range diverges the recursion and the
  run still exits 0.

- The headroom left between the estimated spectrum and ±1 is 10%, not 1%. The two failure
  modes are asymmetric: padding too much costs resolution linearly, while padding too little
  puts eigenvalues outside the interval where the recursion is defined, and that failure is
  silent. A little Anderson disorder the caller forgot to pass is enough to cross a 1%
  margin, the clean band edges are exact only on the scan grid, and the Gaussian tail cut is
  a probability rather than a bound. Taken with the change above, the default is still
  substantially tighter than before: for graphene the exported scale goes from 6.0 to 3.3.

- The lattice vectors are stored single precision. Geometry does not need double: the
  vectors set bond directions and the unit-cell area, which single precision carries to
  about seven significant figures, far finer than any model parameter a user supplies, and
  the hoppings keep their own precision through `#!python Configuration(precision=...)`.
  KITEx reads the field into a double and HDF5 widens on read, so nothing downstream
  changes; the measured cost on the quantity most sensitive to the bond vectors — the
  diamagnetic term of the optical conductivity, built from products of their components —
  is a relative 3.6e-8 on graphene.

- The documentation site is now built with [Zensical](https://zensical.org/) rather than
  MkDocs and Material for MkDocs. Material for MkDocs is in maintenance mode and reaches
  end of life on 2027-05-05; Zensical is its successor, from the same team. The two builds
  were compared page by page before the switch: 49 of the 50 pages come out identical
  character for character, every equation, stylesheet and Markdown extension survives, and
  the one page that differed — the landing page, whose navigation menu is built by a theme
  override of ours — has been rewritten against what Zensical exposes. Nothing changes for
  readers of the site. For anyone building it locally the command is now
  `#!bash zensical build --strict`, after `#!bash pip install ".[docs]"`; the existing
  `#!bash mkdocs.yml` is still the configuration, as Zensical reads it directly.

- The three Weyl optical-conductivity examples (`weyl_lt.py`,
  `optcond_t_symmetric_cubic_weyl_sm.py` and the `pybinding` variant) ran for over half an
  hour each at their published size. They now use a lattice and moment count that finish in
  seconds on a laptop, and each carries a comment saying these are reduced parameters, which
  two to raise to see the physics, and in what order — `num_moments` dominates, because the
  cost is quadratic in it.
- Four configuration scripts that are shipped as examples or test inputs now build their
  lattices with KITE's own `Lattice` class instead of a third-party modelling package, so
  running them needs nothing beyond KITE's stated dependencies.

- `tests/run_all_examples.py` deleted each example's working directory without checking
  what `--outdir` pointed at, so a mistyped path would have removed directories under it.
  It now marks its own output root and refuses any directory holding content it did not
  create. It also wrote absolute paths into each `run.log`, putting the name of whoever
  ran it into a file that `--outdir` can place anywhere; the repository and home prefixes
  are now replaced before the log is written.

### Removed

- The `#!python probing_point` argument of `#!python gaussian_wave_packet()`, and the
  `#!bash ProbingPoint` dataset it wrote. It selected the site whose complex amplitude
  KITEx reports as `#!bash Id` — the value at one thread's domain centre, an artifact of
  how the lattice is split across threads rather than a property of the wave packet.
  Nothing in KITEx or KITE-tools ever read the parameter back, while the API reference told
  the reader it was where "the wavepacket will be checked at different timesteps". The
  `#!bash Id` dataset itself is still written and is simply no longer steered.

- `examples/cond_sum.py` and `examples/process_conductivities.py`, two Python helpers that
  summed and post-processed conductivity output. `KITE-tools` performs both, so the scripts
  duplicated the shipped path in a second, unverified implementation.

- `KITE-tools --info` printed nothing. It is advertised in `--help` as reporting the
  compilation details, and the parser accepted it, but the function behind it had its
  whole body commented out while the generated header it needs was being built and was
  already on the include path. It now prints the machine, operating system and
  configuration date, in both the long and short forms.

### Documentation

- The installation page is organised by route. Each package manager is now a section a
  reader can follow end to end without assembling steps from three places, and the MacPorts
  recipe is the one that was tested on a machine from a clean start.

- `#!python custom_one_local()` states that its vertex must be diagonal in the orbital
  basis, which is the real restriction — the page used to say Hermitian, which is weaker and
  let a vertex through that the reader produces wrong numbers with. Every column of
  `#!bash custom_one_local.dat` is named, and the `#!bash custom_one` entry no longer
  announces a quantity it does not output.

- The antiferromagnetic ribbon example page is the length of what the reader actually runs.
  The prose that had been duplicating the script's own narration is gone.

- The `#!python special` argument of `#!python conductivity_optical_nonlinear()` is no
  longer shown to the reader. It selects a materials-specific path that computes two of the
  four Chebyshev objects instead of all four — a simplification for one class of model, not
  a numerical one — so a reader who meets it in an API table has no way to judge when it
  applies. The argument keeps working, because scripts in the wild pass it; what it no
  longer does is invite a user to set it. `#!bash examples/hbn_optcond2_vacancies.py`
  now computes the general case.

- The API reference and the `#!python gaussian_wave_packet()` docstring said only that
  `#!python spinor` holds "Spinors for each of the k vectors", never which basis those
  amplitudes are in. They now say it is an amplitude per orbital of the unit cell, seeded as
  given with no projection onto the eigenstates of H(k) — so unless it is an eigenvector the
  packet starts with weight in several bands, which is what makes the shipped precession
  example precess.

- The installation page now has a step-by-step Windows section written for someone who has
  never used Docker: installing Docker Desktop with WSL2, building the image once, and
  running a calculation end to end. The only Windows command the page previously gave was
  `#!bash docker run -it -v $(pwd):...`, which is POSIX shell syntax and does not work in
  PowerShell; it is `${PWD}` there, or `%cd%` in `cmd`.

- `arpes` said its `k_vector` was given with respect to the reciprocal lattice vectors. It is
  the opposite: you give the path in Cartesian units and the results come back in the same
  units. The example page already said so; the API table and the Python docstring did not. The
  neighbouring `gaussian_wave_packet` does take reciprocal-lattice units, so the two were
  described identically while differing.
- The `spectral_map` entry claimed its FFT performs a Bloch transform including intra-cell
  sublattice phases. That clause is gone; the description of what is computed is unchanged.
- The broadening note now says that the conductivities which do not take `eta` in Python use a
  default set in KITE-tools, which prints the value and accepts `-S` to change it.

- The API reference gave `#!python eta` in `singleshot_conductivity_dc` the type `int`.
  It is a float — a small imaginary broadening, typically of order 0.01 — and the same
  quantity is correctly called a float where it appears as `gamma_`. An integer value
  would be far outside the useful range.

- The header of `examples/ldos_graphene.py` described the example as building a
  near-decoupled resonant impurity with severed bonds, producing a sublattice-polarised
  LDOS pattern. The script does not do that: the bond entries add to the clean hopping
  rather than replacing it, so a value of `-0.0` changes nothing, and the output is
  spatially flat to within 2%. The header now states what the example is — local density
  of states with structural disorder — and nothing more. No behaviour changed.

- The KITE-tools output table said `dos.dat` carries a third column with the imaginary part
  of the density of states, and that single-shot DC conductivity carries one too. Neither
  does: both files have two columns, and the single-shot file is `singleshot_condDC.dat`,
  not a name derived from the HDF5 file. Verified against output the examples produced, not
  only against the source. The other three entries claiming an imaginary part are correct.

- `docs/installation.md` names CMake as the main build route and describes the two
  alternatives, each with what it does and does not cover; it also gains a section on how
  to run the verification suite and a statement of what continuous integration actually
  checks, which is narrower than the suite.
- The minimum GCC version in the dependency list was still 4.8.1, which has not been
  sufficient since the code moved to C++17. It now says 8.0.0 or newer.
- `docs/documentation/settings.md` says what a too-narrow `spectrum_range` actually does:
  both binaries print their usual completion message and exit 0, and the output file is
  filled with `nan`. Nothing in the run reports the failure.
- `docs/api/kite.md` states what a KITEx run is reproducible from — the two seeds **and**
  `divisions`, because each seed is mixed with the OpenMP thread index. Quoting a seed
  alone does not let anyone reproduce a figure.
- `make_pybinding_model` is documented at the import path it actually has.
- The five post-processing keywords that `KITE-tools` accepts but no page mentioned are
  now documented, with the options each one takes.
- The `Calculation` reference points at the method that derives the expansion order for
  the two map functions, which take no `num_moments` of their own.

## [1.1.0]

Earlier releases are not covered by this file.
