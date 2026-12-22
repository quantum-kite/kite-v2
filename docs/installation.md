KITE is written in C++ with code optimized for large systems and optimal multithreading performance.
Lattices are specified from Python and turned into the configuration (HDF5) file that [KITEx] reads.
The default, dependency-free way to do this is KITE's own `#!python kite.lattice.Lattice` class
(see [`#!python kite.py`][kitepython]); [Pybinding][pybinding] is also supported as an optional interface
for users who already have lattices defined that way — install it with `#!bash pip install "quantum-kite[pybinding]"`.

The KITE team endeavours to assist researchers run KITE on UNIX-based systems, such as GNU/Linux and Mac OS X.
Thus, feel free to contact any of our team members if you have any queries (contacts can be found at the bottom of the landing page). 

In what follows, we provide detailed installation instructions and additional tips for both Linux and MAC users. 

## Pick your route

Find your platform in the table and follow **only** that section. No route is a prerequisite
for another, and none of them needs a step from any of the others.

| You are on | Follow | What it is |
|---|---|---|
| Ubuntu or Debian | [§2.1][ubuntu_section] | `apt` provides everything KITE needs |
| macOS with Homebrew | [§2.2][homebrew_section] | general recipe, tested on several Macs |
| macOS with MacPorts | [§2.3][macports_recipe] | the exact commands of a build verified end to end |
| Linux or macOS, wanting reproducibility | [§2.4][conda_section] | one environment file; CI-verified on both |
| Windows, or no wish to hunt dependencies | [§6][docker_section] | the only supported route on Windows |

Whichever route you take, it continues at [§3][kitex_kitetools] to build and
[§4][test_kite] to check the build. If something fails, [§5][common_issues] lists the
causes that come up in practice.

## 1. Download KITE

First download the source code from our official repository on GitHub [repository][repository]:

``` bash
git clone https://github.com/quantum-kite/kite-v2.git
```

!!! info

    On macOS, `#!bash git` comes with the Xcode command-line tools
    (`#!bash xcode-select --install`), and your package manager installs it too.


## 2. Get dependencies

* [HDF5][hdf5] (version 1.8.13 or newer, built with the C++ and high-level APIs)
* [FFTW3][fftw3] (float and double precision — long double is not required, see [Section 5.2][fftw3_common_issue])
* [CMake][cmake] (version 3.9 or newer)
* [gcc][gcc] (version 8.0.0 or newer — the first release with the C++17 support this codebase requires; see the note below)
* [h5py][h5py]
* [Pybinding][pybinding] (optional, only if you want to use pybinding-based lattices instead of KITE's native `#!python kite.lattice.Lattice`)

(See detailed instructions below. If you'd rather skip dependency-hunting entirely, jump to
[Section 2.4 (conda)][conda_section] or [Using Docker][docker_section].)

!!! info "Eigen3 is bundled — no separate install needed"

    [Eigen3][eigen3] used to be a common source of cross-machine build issues (different versions/paths
    across `apt`, Homebrew, MacPorts, or a manually unzipped copy). As of this version, a pruned copy of
    Eigen 3.4.0 ships with KITE under `#!bash third_party/eigen3/`, and the build uses it by default — you
    do not need to install Eigen3 yourself. If you specifically want to use your own system Eigen3 instead
    (e.g. to pick up a newer version), pass `#!bash -DUSE_SYSTEM_EIGEN=ON` to `#!bash cmake` in [Section 3][kitex_kitetools].

The compiler **must** support *C++17* (or newer) features and [*OpenMP*][openmp] parallelization.
With gcc, that means **version 8.0.0 or newer**. To check your version:

``` bash
g++ --version
```

### 2.1 For Ubuntu users

Hierarchical Data Format (*HDF5*) is used to store the inputs/outputs of the program:

``` bash
sudo apt-get install h5utils
sudo apt-get install libhdf5-dev
```

KITE also requires FFTW3 (float and double precision):

``` bash
sudo apt-get install libfftw3-dev
```

Calculations on KITE are configured using a Python script, and CMake is required to build the C++ core:

``` bash
sudo apt-get install cmake
```

Then install KITE's Python interface and its dependencies (`#!bash numpy`, `#!bash scipy`, `#!bash h5py`) from
the repository root:

``` bash
pip install -e .
```

If you also want to use pybinding-based lattices (optional — KITE's own `#!python kite.lattice.Lattice`
needs nothing extra):

``` bash
pip install -e ".[pybinding]"
```

### 2.2 For Mac OS X users

The installation of KITE's dependencies on Apple machines is slightly more evolved. We provide below a recipe that has been tested on some Mac OS X systems, but users are encouraged to contact the KITE team shall they encounter any difficulties.  

The *Xcode* command-line tools from Apple Developer are required.  Install these using the terminal:

``` bash
xcode-select --install
```

KITE requires an open-source software package management system. This section is the Homebrew recipe, step by step. To install Homebrew, run the following command in the terminal and follow the subsequent instructions provided by software:

``` bash
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
```

Install an up-to-date C++ compiler via Homebrew:

``` bash
brew install gcc
```

Now **close** the terminal window, and open a **new terminal** window.

!!! info
    
    1.  The default directory for Homebrew is */usr/local/bin/*.
        Correct this path if Homebrew was installed in a different directory
    
    2.  In the commands below, replace **n** with the version of gcc installed by Homebrew as given by `#!bash brew info gcc`.


The hierarchical Data Format (*HDF5*) is used to store the inputs/outputs of the program. Install *HDF5* from source, _whilst enforcing the C++17 standard_, using:

``` bash
HOMEBREW_CC=gcc-n HOMEBREW_CXX=g++-n HOMEBREW_CXXFLAGS="-std=c++17" brew install hdf5 --build-from-source
```

Install CMake, Python, and FFTW3:

``` bash
brew install python Cmake git fftw
```

Calculations on KITE are configured using a Python script. KITE's own `#!python kite.lattice.Lattice`
needs nothing beyond the packages below; Pybinding is optional (see the note at the top of
[Section 2][get_dependencies]):

!!! warning "Use the Homebrew Python, in its own virtual environment"

    You **must** use the Homebrew-installed Python, not the system one — find it with
    `#!bash $(brew --prefix)/bin/python3` (this resolves correctly on both Intel Macs,
    `#!bash /usr/local/bin/python3`, and Apple Silicon, `#!bash /opt/homebrew/bin/python3`,
    rather than hardcoding one).

    Modern Homebrew Python is ["externally managed"][pep668] — a bare `#!bash pip install`
    is refused to protect Homebrew's own Python-dependent formulae from being silently
    broken. Install into a virtual environment instead (the standard fix, not a
    KITE-specific workaround):

``` bash
$(brew --prefix)/bin/python3 -m venv ~/.venvs/kite
source ~/.venvs/kite/bin/activate
python3 -m pip install -e .
```

To also install pybinding (optional):

``` bash
python3 -m pip install -e ".[pybinding]"
```

Activate this virtual environment (`#!bash source ~/.venvs/kite/bin/activate`) in every new
terminal session before running KITE's Python scripts.

Next, download the source code by the command given in section 1. When configuring with CMake in
[Section 3][kitex_kitetools], pass the Homebrew-installed compiler explicitly instead of editing
*CMakeLists.txt*:

``` bash
cmake -DCMAKE_C_COMPILER=gcc-n -DCMAKE_CXX_COMPILER=g++-n ..
```

where **n** is the gcc version installed by Homebrew (as given by `#!bash brew info gcc`).

### 2.3 Verified MacPorts recipe

!!! success "Tested end-to-end"

    The steps below are the exact commands used to build and run KITE
    successfully on a Mac (Apple Silicon, MacPorts 2.11.3) — including generating a config file, running
    [KITEx][kitex], and post-processing with [KITE-tools][kitetools]. If you use MacPorts, this is the
    route to follow.

Install a real GCC (not Apple Clang, which is what the plain `#!bash gcc`/`#!bash g++` commands actually
invoke on macOS, and which lacks the `#!bash omp.h` header needed for OpenMP):

``` bash
sudo port install gcc14
```

Install HDF5 **built with the same compiler** and with the C++ and high-level APIs enabled. This last part
matters twice over: KITE requires HDF5's C++ API (`#!bash +cxx`, plus `#!bash +hl` for the high-level API),
which many default HDF5 builds omit — and building it with `#!bash +gcc14` avoids a `libc++`/`libstdc++`
ABI mismatch between HDF5 and KITE at link time, which otherwise shows up as confusing linker errors rather
than a clear "wrong compiler" message:

``` bash
sudo port install hdf5 +cxx +hl +gcc14
```

Install FFTW3 — MacPorts splits this into separate ports per precision; KITE needs the double and float
precision ports (not `fftw-3-long`, see [Section 5.2][fftw3_common_issue]):

``` bash
sudo port install fftw-3 fftw-3-single
```

Since Eigen3 is bundled with KITE (see [Section 2][get_dependencies]), no separate Eigen install is needed.

Install KITE's Python interface (native `#!python kite.lattice.Lattice` needs nothing else; pybinding is
optional, see [Section 2][get_dependencies]):

``` bash
pip install -e .
```

When configuring with CMake (see [Section 3][kitex_kitetools] below), pass the MacPorts gcc14 compiler
explicitly instead of editing *CMakeLists.txt*:

``` bash
cmake -DCMAKE_C_COMPILER=/opt/local/bin/gcc-mp-14 -DCMAKE_CXX_COMPILER=/opt/local/bin/g++-mp-14 ..
```

`#!bash cmake ..` should report `#!bash Found HDF5` with the C++/HL components, `#!bash Found FFTW3`
(float/double), and `#!bash Found OpenMP`, and `#!bash make` should complete with only benign
deprecation warnings (safe to ignore, as noted in Section 3).

### 2.4 Using conda (recommended) { #conda_section }

!!! note "Linux/macOS only — see [Docker][docker_section] on Windows"

    This route sidesteps the dependency-hunting a package manager involves — compiler/HDF5 ABI
    mismatches, FFTW3's three separate precision packages, Eigen version drift — and is CI-verified
    on both `ubuntu-latest` and `macos-latest`. A native Windows build is not supported; use
    [Docker][docker_section], which runs unmodified there. If the sequence below fails on
    Linux or macOS, please report it.

#### 2.4.1 Installing conda itself

If you don't already have conda, the [Miniforge][miniforge] distribution is recommended — it's
conda-forge-first (matching this project's `#!bash environment.yml`) and much lighter than a full Anaconda
install. How you get it depends on what you already have on macOS.

**If you use Homebrew:**

``` bash
brew install --cask miniforge
```

Then initialize your shell (only needed once):

``` bash
conda init "$(basename "${SHELL}")"
```

and open a new terminal window.

**If you use MacPorts:**

MacPorts does not package miniforge. Use the official installer, which installs into its own
prefix (`#!bash ~/miniforge3`), separate from `#!bash /opt/local`:

``` bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh"
```

Follow the prompts (accept the license, default install location is fine). When it asks about running
`#!bash conda init`, either accept (so `#!bash conda activate` works in every new terminal) or decline
if you'd rather activate manually each session — if you decline, run
`#!bash source ~/miniforge3/bin/activate` once per terminal session before the commands below.

#### 2.4.2 Does this conflict with an existing MacPorts/Homebrew install?

No. `#!bash environment.yml` brings conda's own compiler, which sets `#!bash CC`/`#!bash CXX` on
activation, and the `#!bash -DCMAKE_PREFIX_PATH=$CONDA_PREFIX` below points CMake at the active
environment first — so conda's HDF5 and FFTW3 win over any other copy without PATH surgery.
Verified on a machine with MacPorts' `#!bash gcc14`, `#!bash hdf5` and `#!bash fftw` installed.

The real gotcha is a different one: if you declined `#!bash conda init`, you must run
`#!bash source ~/miniforge3/bin/activate kite` in **every new terminal**, or the build silently
falls back to your system tools. Check with:

``` bash
which cmake        # should be .../miniforge3/envs/kite/bin/cmake
echo $CC $CXX      # should both be set (not empty)
```

From the `#!bash kite/` directory:

``` bash
conda env create -f environment.yml
conda activate kite
pip install -e .
```

This installs a matched C/C++ compiler toolchain, HDF5, FFTW3, and Python dependencies via conda, then KITE's
own Python interface via `#!bash pip install -e .` (kept as a separate step rather than bundled into
`#!bash environment.yml` itself, since the latter would resolve `#!bash .` relative to wherever
`#!bash environment.yml` happens to be — fine here, but not inside a staged Docker build). Then configure and
build (see [Section 3][kitex_kitetools]) with:

``` bash
mkdir build && cd build
cmake -DCMAKE_PREFIX_PATH=$CONDA_PREFIX -DCMAKE_BUILD_TYPE=Release ..
make
```

No compiler flags or *CMakeLists.txt* edits needed — CMake automatically finds everything inside the active
conda environment. Pybinding is intentionally not part of `#!bash environment.yml` (see the note at the top
of [Section 2][get_dependencies]); add it yourself with `#!bash pip install pybinding` inside the activated
environment if you need it.

## 3. KITEx & KITE-tools
From within the `#!bash kite/` directory (containing *CMakeLists.txt* — the [KITE Python package][kitepython]
should already be installed via `#!bash pip install -e .`, as described in [Section 2][get_dependencies]),
run the following commands:

``` bash
mkdir build
cd build
cmake ..
make
```

!!! info

    Any warnings appearing during the compilation process can typically be ignored.

If these commands have run successfully, you will now find [KITEx][kitex] and [KITE-tools][kitetools]  in the `#!bash kite/build/` directory, which are now ready to use!


### 3.1 Other build files in the repository

**Use CMake, above** — on its own, or through [conda][conda_section] or
[Docker][docker_section], both of which drive it. It is the only route that finds HDF5, FFTW3 and
OpenMP for you.

The repository also carries a `#!bash makefile` and a `#!bash compile_script.sh`, kept for existing
users and unmaintained: neither discovers dependencies, both hardcode a compiler, and
`#!bash compile_script.sh` exits 0 even when every compilation failed. Prefer CMake.


## 4. Test KITE

To generate an input file using [KITE's python-interface][kitepython], try one of our examples in the `#!bash kite/examples/` directory:

``` bash
python dos_graphene.py
```

`#!bash dos_graphene.py` uses KITE's native, dependency-free `#!python kite.lattice.Lattice` interface, so it
needs no optional extra — running it (and every other pure-KITE script directly under `#!bash examples/`, as
opposed to `#!bash examples/pybinding/`) only requires the core install from [Section 2][get_dependencies].

It creates a file named *graphene_lattice-output.h5* that is used as an input for [KITEx][kitex]:

``` bash
../build/KITEx graphene_lattice-output.h5
```

This first example calculates the density of states (DOS) of pristine graphene.
To obtain the file with the DOS-data, you need to [post-process][kitetools] the output with  

``` bash
../build/KITE-tools graphene_lattice-output.h5
```

which generates the appropriate data file. For more details refer to the [tutorial][tutorial].


### 4.1 Running the verification suite

The example above tells you that KITE builds and runs. The suite under `#!bash tests/` is what tells you it
still computes what it used to — it is also how a defect gets demonstrated, so it is worth knowing how to
run before you need it. It needs the core install from [Section 2][get_dependencies] plus `#!bash pytest`
(already in `#!bash environment.yml`), and binaries in `#!bash build/`.

``` bash
pytest tests/
```

!!! warning "This collects far less than the directory holds"

    `#!bash tests/` contains 86 Python files, but only `#!bash tests/test_standalone_regressions.py` matches
    pytest's default `#!bash test_*.py` collection pattern, and the project does not override it. So the
    command above collects **7 cases**, which between them drive a handful of the regression scripts. A
    green `#!bash pytest tests/` is therefore a much weaker statement than the size of the directory
    suggests — do not read it as "the suite passes".

    The rest are run directly, one file at a time, either way round:

    ``` bash
    python tests/sigma_y_regression.py
    pytest tests/no_pybinding_dependency_regression.py
    ```

    Not all of them pass today. Several encode expectations that are themselves under review, so a red file
    is a thing to read rather than a defect to fix; start from the docstring at the top of the file, which
    in each case states what the test asserts and why.

`#!bash tests/start_tests.sh` drives the older per-directory cases, which compare freshly generated HDF5
against checked-in `#!bash *REF.h5` fixtures. It runs in CI (see below), and it is the only thing there
that checks a physical result rather than that the code builds and runs.

``` bash
cd tests
./start_tests.sh
```

It prints a verdict per directory, ends with a count, and **exits non-zero if anything failed** — including
a directory that printed no verdict at all, which is what a crashed interpreter or an emptied test looks
like. Two directories report `#!bash NOT RUN` with the reason: neither can run against this repository, and
the driver says so out loud rather than passing over them. Each test is invoked as `#!bash python`, so the
environment of [Section 2][get_dependencies] has to be active; the driver checks for that before it runs
anything.

### 4.2 What continuous integration covers

Every push builds KITE on Linux and macOS by each of the routes above, rebuilds this site, and
runs a subset of the regression directories. It does **not** run the whole of `#!bash tests/`,
so a green check mark on a pull request is not a statement about the full suite — run it
yourself, as in [Section 4.1][verification_suite], after building.

## 5. Common issues

### 5.1 Using your own Eigen3 instead of the bundled copy

Eigen3 ships with KITE (`#!bash third_party/eigen3/`), so `#!bash cmake ..` should never fail to find it. If
you need a different Eigen3 version for some reason, pass `#!bash -DUSE_SYSTEM_EIGEN=ON` when configuring
(`#!bash cmake -DUSE_SYSTEM_EIGEN=ON ..`); this falls back to CMake's `#!bash find_package(Eigen3)`, in which
case CMake must be able to locate your own [Eigen3][eigen3] install.

### 5.2 FFTW3 "not found", or only some precisions found

KITE links FFTW3's float and double precision libraries — **not** long double, which is intentionally not
required (see below). Some package managers split even these two into separate packages instead of a
single install — notably MacPorts (`#!bash fftw-3`, `#!bash fftw-3-single`, see
[Section 2.3][macports_recipe]) and Debian/Ubuntu, where a plain `#!bash apt-get install libfftw3-dev` is
normally enough, but double-check if `#!bash cmake ..` reports a missing precision.

**Long double is not supported for FFT/spectral calculations, on purpose.** conda-forge's `#!bash fftw`
package (used by [Section 2.4][conda_section]) only ships float and double by default — long double isn't
a default build there, and it's a niche precision requirement in practice — so KITE doesn't require it.
Long-double precision is still fully supported everywhere else in KITE (Hamiltonian, general KPM, etc.);
this is specific to the FFT-based spectral feature. If you genuinely need long-double FFT precision, see
["FFTW3 precision limits"][fftw3_precision_limits] in the code structure docs for what rebuilding that
combination yourself would involve.

### 5.3 `pybinding` fails to build from source

`pybinding` (both on PyPI and conda-forge) is frozen at version 0.9.5 and only ships as a source
distribution for some platform/Python combinations — building its C++ extension can fail depending on your
compiler setup. Since `pybinding` is an optional extra (see the note at the top of
[Section 2][get_dependencies]), you don't need it at all to use KITE — the native
`#!python kite.lattice.Lattice` interface (used by `#!bash dos_graphene.py`, `#!bash weyl_lt.py`, and
others in `#!bash examples/`) needs no compiled dependency and always installs cleanly.

## 6. Using Docker

If you'd rather not install any dependencies at all, a `#!bash Dockerfile` is provided that builds a
complete, ready-to-use KITE environment (compiler toolchain, HDF5, FFTW3, and the `#!python kite` Python
package, all via the same [conda-forge environment][conda_section] used in Section 2.4):

``` bash
docker build -t kite .
```

Then run it, mounting your working directory so files you create persist outside the container:

``` bash
docker run -it -v $(pwd):/home/kite/work kite
```

This drops you into a shell inside the container with `#!bash KITEx`, `#!bash KITE-tools`, and
`#!python import kite` all ready to use — no further setup needed. Pybinding is not included in the image by
default (see [Section 2][get_dependencies]); install it yourself inside a running container with
`#!bash pip install pybinding` if you need it.

### 6.1 On Windows, step by step

Docker is the supported route on Windows, and this section assumes you have never used Docker.
You will not install a compiler, HDF5 or FFTW3: the image already contains them.

**1. Install Docker Desktop.** Download it from [docker.com][docker_desktop] and run the installer.
It will ask to enable WSL2 (Windows Subsystem for Linux) — accept; KITE's image is a Linux image and
WSL2 is what runs it. Reboot if prompted, then start Docker Desktop and wait for its whale icon to
report *Engine running*. Leave it running for everything below.

**2. Get the source.** Either `#!bash git clone https://github.com/quantum-kite/kite-v2.git`, or
download the ZIP from the repository page and extract it.

**3. Open a terminal in that folder.** In File Explorer, right-click the `#!bash kite-v2` folder and
choose *Open in Terminal* (PowerShell). Check you are in the right place — this must list a file
called `#!bash Dockerfile`:

``` powershell
dir Dockerfile
```

**4. Build the image.** Once, and it takes roughly ten minutes the first time:

``` powershell
docker build -t kite .
```

The final step of the build runs an example and a `#!bash KITEx` calculation inside the image, so if
this command finishes without error, KITE itself already works.

**5. Start a container**, with the current folder shared into it so your files survive. The path
syntax differs from Linux and macOS — PowerShell uses `#!powershell ${PWD}`, not `#!bash $(pwd)`:

``` powershell
docker run -it -v ${PWD}:/home/kite/work kite
```

If you use the older `#!bash cmd` prompt rather than PowerShell, it is `#!bash %cd%` instead.

Your prompt changes to the container's. You are now in `#!bash /home/kite/work`, which **is** the
Windows folder you started from: files you create here appear there, and survive after you exit.

**6. Check it works.** Inside the container:

``` bash
python -c "import kite; print(kite.__file__)"
KITEx --help
```

Then run a real calculation end to end, from the examples that ship with the source:

``` bash
cd /home/kite/work/examples
python dos_graphene.py
KITEx graphene_lattice-output.h5
KITE-tools graphene_lattice-output.h5
```

That writes `#!bash dos.dat` next to the script — and because the folder is shared, you can open it
in Windows with any plotting tool while the container is still running.

Type `#!bash exit` to leave. Start again any time with the `#!bash docker run` line from step 5; you
do not rebuild the image.

[repository]: https://github.com/quantum-kite/kite-v2
[eigen3]: https://eigen.tuxfamily.org/
[cmake]: https://cmake.org/
[gcc]: https://gcc.gnu.org/
[h5py]: https://www.h5py.org/
[fftw3]: https://www.fftw.org/
[calculation-gaussian_wave_packet]: api/kite.md#calculation-gaussian_wave_packet
[hdf5]: https://github.com/HDFGroup/
[openmp]: https://gcc.gnu.org/onlinedocs/libgomp/
[homebrew]: https://brew.sh/
[pep668]: https://peps.python.org/pep-0668/
[miniforge]: https://github.com/conda-forge/miniforge
[ports]: https://www.macports.org 
[pybinding]: https://docs.pybinding.site/en/stable/install/quick.html
[tutorial]: documentation/index.md
[kitepython]: api/kite.md
[kitex]: api/kitex.md
[kitetools]: api/kite-tools.md
[kitex_kitetools]: #3-kitex-kite-tools
[test_kite]: #4-test-kite
[get_dependencies]: #2-get-dependencies
[conda_section]: #conda_section
[ubuntu_section]: #21-for-ubuntu-users
[verification_suite]: #41-running-the-verification-suite
[docker_section]: #6-using-docker
[docker_desktop]: https://www.docker.com/products/docker-desktop/
[homebrew_section]: #22-for-mac-os-x-users
[macports_recipe]: #23-verified-macports-recipe
[fftw3_common_issue]: #52-fftw3-not-found-or-only-some-precisions-found
[common_issues]: #5-common-issues
[fftw3_precision_limits]: documentation/code_structure.md#fftw3-precision-limits


