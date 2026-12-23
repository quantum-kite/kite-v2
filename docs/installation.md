KITE is written in C++ with code optimized for large systems and optimal multithreading performance.
Lattices are specified from Python and turned into the configuration (HDF5) file that [KITEx] reads.

The KITE team endeavours to assist researchers run KITE on UNIX-based systems, such as GNU/Linux and Mac OS X.
Thus, feel free to contact any of our team members if you have any queries (contacts can be found at the bottom of the landing page).

## 1. Download KITE

First download the source code from our official repository on GitHub [repository][repository]:

``` bash
git clone https://github.com/quantum-kite/kite-v2.git
```

!!! info

    On macOS, `#!bash git` comes with the Xcode command-line tools
    (`#!bash xcode-select --install`), and your package manager installs it too.

## Pick your route

Find your platform in the table and follow **only** that section. No route is a prerequisite
for another, and none of them needs a step from any of the others.

| You are on | Follow | What it is |
|---|---|---|
| conda (Linux or macOS) | [§2.1][conda_section] | one environment file; CI-verified on both |
| Ubuntu or Debian | [§2.2][ubuntu_section] | `apt` provides everything KITE needs |
| macOS with Homebrew | [§2.3][homebrew_section] | general recipe, tested on several Macs |
| macOS with MacPorts | [§2.4][macports_recipe] | the exact commands of a build verified end to end |
| Windows, or no wish to hunt dependencies | [§5][docker_section] | the only supported route on Windows |

Whichever route you take, it continues at [§3][kitex_kitetools] to build and
[§4][test_kite] to check the build. If something fails, [§6][common_issues] lists the
causes that come up in practice.

## 2. Get dependencies

**The route you picked installs all of these for you.** The list is here so you know what KITE
needs, not as a step to carry out:

* [HDF5][hdf5] (version 1.8.13 or newer, built with the C++ and high-level APIs)
* [FFTW3][fftw3] (float and double precision — long double is not required)
* [CMake][cmake] (version 3.9 or newer)
* [gcc][gcc] (version 8.0.0 or newer — the first release with the C++17 support this codebase requires)
* [h5py][h5py]

[Eigen3][eigen3] is **not** in that list: a copy of Eigen 3.4.0 ships with KITE under
`#!bash third_party/eigen3/` and the build uses it by default.

[Pybinding][pybinding] is optional. KITE's own `#!python kite.lattice.Lattice`
(see [`#!python kite.py`][kitepython]) needs nothing extra and is what the examples use; install
pybinding only if you already have lattices defined that way.

The compiler **must** support *C++17* (or newer) features and [*OpenMP*][openmp] parallelization.
Check your version with `#!bash g++ --version`.

### 2.1 Using conda (recommended)

This is the shortest route, and the one we test on every push.
It installs a matched C/C++ compiler toolchain, HDF5 and FFTW3 inside the environment,
so none of the mismatches in [§6][common_issues] can happen.

!!! note "Linux and macOS only"

    A native Windows build is not supported. On Windows use [Docker][docker_section], which runs
    unmodified there.

If you don't have conda, install [Miniforge][miniforge] — it is conda-forge-first, matching this
project's `#!bash environment.yml`, and much lighter than Anaconda:

``` bash
brew install --cask miniforge
```

Without Homebrew, use the official installer, which installs into its own `#!bash ~/miniforge3`:

``` bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash "Miniforge3-$(uname)-$(uname -m).sh"
```

Accept the prompt to run `#!bash conda init`, then open a new terminal. Now, from the
`#!bash kite/` directory:

``` bash
conda env create -f environment.yml
conda activate kite
pip install -e .
```

Then build:

``` bash
mkdir build && cd build
cmake -DCMAKE_PREFIX_PATH=$CONDA_PREFIX -DCMAKE_BUILD_TYPE=Release ..
make
```

No compiler flags and no *CMakeLists.txt* edits: CMake finds everything inside the active
environment. Continue at [§4][test_kite].

!!! tip "If the build picks up the wrong tools"

    Everything above depends on the environment being active. Check with:

    ``` bash
    which cmake        # should be .../envs/kite/bin/cmake
    ```

### 2.2 For Ubuntu users

``` bash
sudo apt-get install libhdf5-dev h5utils libfftw3-dev cmake
```

Then install KITE's Python interface from the repository root:

``` bash
pip install -e .
```

Continue at [§3][kitex_kitetools].

### 2.3 For Mac OS X users

This is the Homebrew recipe. Install the Xcode command-line tools first:

``` bash
xcode-select --install
```

If you don't have Homebrew, install it with the command on [brew.sh][homebrew]. Then install an
up-to-date compiler:

``` bash
brew install gcc
```

**Close the terminal and open a new one.** In the commands below, replace **n** with the gcc
version Homebrew installed (`#!bash brew info gcc`).

HDF5 must be built with that same compiler, enforcing C++17:

``` bash
HOMEBREW_CC=gcc-n HOMEBREW_CXX=g++-n HOMEBREW_CXXFLAGS="-std=c++17" brew install hdf5 --build-from-source
```

Then the rest:

``` bash
brew install python cmake git fftw
```

Install KITE's Python interface into a virtual environment — Homebrew's Python is
["externally managed"][pep668] and refuses a bare `#!bash pip install`:

``` bash
$(brew --prefix)/bin/python3 -m venv ~/.venvs/kite
source ~/.venvs/kite/bin/activate
python3 -m pip install -e .
```

Activate it (`#!bash source ~/.venvs/kite/bin/activate`) in every new terminal session.

When configuring with CMake in [§3][kitex_kitetools], pass the Homebrew compiler explicitly
instead of editing *CMakeLists.txt*:

``` bash
cmake -DCMAKE_C_COMPILER=gcc-n -DCMAKE_CXX_COMPILER=g++-n ..
```

### 2.4 Verified MacPorts recipe

!!! success "Tested end-to-end"

    The steps below are the exact commands used to build and run KITE successfully on a Mac
    (Apple Silicon, MacPorts 2.11.3) — including generating a config file, running
    [KITEx][kitex], and post-processing with [KITE-tools][kitetools].

Install a real GCC. The plain `#!bash gcc`/`#!bash g++` commands on macOS invoke Apple Clang,
which lacks the `#!bash omp.h` header needed for OpenMP:

``` bash
sudo port install gcc14
```

Install HDF5 **built with that same compiler**, with the C++ and high-level APIs:

``` bash
sudo port install hdf5 +cxx +hl +gcc14
```

!!! warning "Why `#!bash +gcc14` matters"

    HDF5 built by a different compiler gives a `libc++`/`libstdc++` ABI mismatch, which shows up
    as confusing linker errors rather than a clear "wrong compiler" message.

MacPorts splits FFTW3 into one port per precision; KITE needs double and float:

``` bash
sudo port install fftw-3 fftw-3-single
```

Install KITE's Python interface:

``` bash
pip install -e .
```

When configuring with CMake in [§3][kitex_kitetools], pass the MacPorts compiler explicitly
instead of editing *CMakeLists.txt*:

``` bash
cmake -DCMAKE_C_COMPILER=/opt/local/bin/gcc-mp-14 -DCMAKE_CXX_COMPILER=/opt/local/bin/g++-mp-14 ..
```

`#!bash cmake ..` should report `#!bash Found HDF5` with the C++/HL components,
`#!bash Found FFTW3` (float/double), and `#!bash Found OpenMP`.

## 3. KITEx & KITE-tools

From within the `#!bash kite/` directory (the one containing *CMakeLists.txt*):

``` bash
mkdir build
cd build
cmake ..
make
```

!!! info

    Any warnings appearing during the compilation process can typically be ignored.

You will now find [KITEx][kitex] and [KITE-tools][kitetools] in `#!bash kite/build/`.

### 3.1 Other build files in the repository

**Use CMake, above** — on its own, or through [conda][conda_section] or
[Docker][docker_section], both of which drive it. It is the only route that finds HDF5, FFTW3 and
OpenMP for you.

The repository also carries a `#!bash makefile` and a `#!bash compile_script.sh`, kept for existing
users and unmaintained: neither discovers dependencies, both hardcode a compiler, and
`#!bash compile_script.sh` exits 0 even when every compilation failed. Prefer CMake.

## 4. Test KITE

Run one of the examples in `#!bash kite/examples/` to generate an input file:

``` bash
python dos_graphene.py
```

It creates *graphene_lattice-output.h5*, which [KITEx][kitex] reads:

``` bash
../build/KITEx graphene_lattice-output.h5
```

This calculates the density of states of pristine graphene. [Post-process][kitetools] it to get
the data file:

``` bash
../build/KITE-tools graphene_lattice-output.h5
```

That writes `#!bash dos.dat` next to the script. If you got here, your installation works — for
what to do with it, go to the [tutorial][tutorial].

## 5. Using Docker

If you'd rather not install any dependencies at all, a `#!bash Dockerfile` builds a complete,
ready-to-use KITE environment — compiler toolchain, HDF5, FFTW3 and the `#!python kite` Python
package, all via the same [conda-forge environment][conda_section] as §2.1:

``` bash
docker build -t kite .
```

Then run it, mounting your working directory so files you create persist outside the container:

``` bash
docker run -it -v $(pwd):/home/kite/work kite
```

That drops you into a shell with `#!bash KITEx`, `#!bash KITE-tools` and `#!python import kite`
ready to use.

### 5.1 On Windows, step by step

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
cd /home/kite/work/examples
python dos_graphene.py
KITEx graphene_lattice-output.h5
KITE-tools graphene_lattice-output.h5
```

That writes `#!bash dos.dat` next to the script — and because the folder is shared, you can open it
in Windows with any plotting tool while the container is still running.

Type `#!bash exit` to leave. Start again any time with the `#!bash docker run` line from step 5; you
do not rebuild the image.

## 6. Common issues

### 6.1 CMake cannot find FFTW3, or finds only some precisions

KITE needs FFTW3's **float and double** precision. Some package managers ship them as separate
packages — MacPorts splits them (`#!bash fftw-3`, `#!bash fftw-3-single`, see
[§2.4][macports_recipe]), and on Debian/Ubuntu `#!bash libfftw3-dev` normally covers both.

Long double is **not** required, and not supported for the FFT-based spectral feature. Everywhere
else in KITE long double works as usual.

### 6.2 CMake cannot find HDF5, or the link step fails with missing `#!cpp H5::` symbols

HDF5 must be built with the **same compiler** that builds KITE, and with the C++ and high-level
APIs enabled. Mixing compilers produces linker errors that name missing symbols rather than saying
"wrong compiler". [§2.4][macports_recipe] shows the fix on MacPorts; [conda][conda_section] avoids
the problem entirely.

### 6.3 `pybinding` fails to build

You don't need it. `pybinding` is an optional extra frozen at 0.9.5, and its C++ extension can fail
to build depending on your compiler. KITE's native `#!python kite.lattice.Lattice` — which every
example under `#!bash examples/` uses — needs no compiled dependency.

### 6.4 You want to use your own Eigen3

Eigen3 ships with KITE, so this should never be necessary. If you need a different version, pass
`#!bash -DUSE_SYSTEM_EIGEN=ON` when configuring; CMake must then be able to locate your own
[Eigen3][eigen3] install.

## 7. For developers

Nothing in this section is needed to use KITE.

The suite under `#!bash tests/` checks that KITE still computes what it used to. It needs the
install from [§2][get_dependencies] plus `#!bash pytest`, and the binaries in `#!bash build/`:

``` bash
pytest tests/
```

`#!bash tests/start_tests.sh` drives the older per-directory cases, which compare freshly
generated HDF5 against checked-in `#!bash *REF.h5` fixtures:

``` bash
cd tests
./start_tests.sh
```

It prints a verdict per directory, ends with a count, and exits non-zero if anything failed —
including a directory that printed no verdict at all, which is what a crashed interpreter looks
like. Two directories report `#!bash NOT RUN` with the reason.

Continuous integration runs both of these, plus the examples, on Linux and macOS by each of the
routes above, and rebuilds this site.

[repository]: https://github.com/quantum-kite/kite-v2
[eigen3]: https://eigen.tuxfamily.org/
[cmake]: https://cmake.org/
[gcc]: https://gcc.gnu.org/
[h5py]: https://www.h5py.org/
[fftw3]: https://www.fftw.org/
[hdf5]: https://github.com/HDFGroup/
[openmp]: https://gcc.gnu.org/onlinedocs/libgomp/
[homebrew]: https://brew.sh/
[pep668]: https://peps.python.org/pep-0668/
[miniforge]: https://github.com/conda-forge/miniforge
[pybinding]: https://docs.pybinding.site/en/stable/install/quick.html
[tutorial]: documentation/index.md
[kitepython]: api/kite.md
[kitex]: api/kitex.md
[kitetools]: api/kite-tools.md
[kitex_kitetools]: #3-kitex-kite-tools
[test_kite]: #4-test-kite
[get_dependencies]: #2-get-dependencies
[conda_section]: #21-using-conda-recommended
[ubuntu_section]: #22-for-ubuntu-users
[docker_section]: #5-using-docker
[docker_desktop]: https://www.docker.com/products/docker-desktop/
[homebrew_section]: #23-for-mac-os-x-users
[macports_recipe]: #24-verified-macports-recipe
[common_issues]: #6-common-issues
