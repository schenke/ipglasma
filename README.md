<picture>
  <source media="(prefers-color-scheme: dark)" srcset="doc/logo/IP-Glasma-logo-white.svg">
  <img alt="IP-Glasma" src="doc/logo/IP-Glasma-logo-black.svg" width="400">
</picture>

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25533600.svg)](https://doi.org/10.5281/zenodo.25533600)

# README

IP-Glasma initial condition with JIMWLK evolution

The full documentation, with this README, the output files (OUTPUT.md) and every class and function of the code, is at https://schenke.github.io/ipglasma/ (built from `main`).

References
* IP-Glasma 2.0: Mäntysaari, Roch, Schenke, Shen, Tribedy, Venugopalan, Zhao, [arXiv:2612.37387](https://arxiv.org/abs/2612.37387); code release 2.0.0 on Zenodo: [10.5281/zenodo.25533601](https://doi.org/10.5281/zenodo.25533601)
* Original IP-Glasma: [Schenke, Tribedy, Venugopalan, PRL 108 (2012) 252301](https://doi.org/10.1103/PhysRevLett.108.252301), [arXiv:1202.6646](https://arxiv.org/abs/1202.6646) and [Schenke, Tribedy, Venugopalan, PRC 86 (2012) 034908](https://doi.org/10.1103/PhysRevC.86.034908), [arXiv:1206.6805](https://arxiv.org/abs/1206.6805)
* JIMWLK evolution implementation: Mäntysaari, Schenke, Shen, Zhao, [Phys.Rev.Lett. 135 (2025) 2, 022302](https://doi.org/10.1103/gf4y-p5j7), [arXiv:2502.05138](https://arxiv.org/abs/2502.05138) and [Phys.Rev.C 113 (2026) 3, 034914](https://doi.org/10.1103/qsd7-zwmw), [arXiv:2511.03588](https://arxiv.org/abs/2511.03588)
* Standalone version of the JIMWLK code: https://github.com/hejajama/jimwlk

If you use IP-Glasma 2.0, please cite the IP-Glasma 2.0 paper together with the two original IP-Glasma papers, as the paper asks.

## Contents

<!-- The list below is generated: do not edit it by hand. After changing
     the headings, run python3 .github/scripts/update_readme_toc.py
     (a check on pull requests fails if the list is out of date). -->
<!-- toc -->

- [Compile](#compile)
  - [Docker](#docker)
  - [Reproducible runs](#reproducible-runs)
- [Unit tests](#unit-tests)
- [Running](#running)
  - [The example input](#the-example-input)
  - [Threads and MPI ranks](#threads-and-mpi-ranks)
- [Running on a GPU](#running-on-a-gpu)
  - [Building](#building)
  - [Running](#running-1)
  - [Precision](#precision)
  - [Testing a build](#testing-a-build)
- [Input parameters](#input-parameters)
  - [Run control](#run-control)
  - [Random seed](#random-seed)
  - [Lattice](#lattice)
  - [Initial state](#initial-state)
  - [Collision geometry](#collision-geometry)
  - [Nucleon positions](#nucleon-positions)
  - [Nuclear density profiles](#nuclear-density-profiles)
  - [Coupling](#coupling)
  - [Output](#output)
  - [JIMWLK evolution](#jimwlk-evolution)
  - [Posterior parameter sets](#posterior-parameter-sets)
- [Utilities](#utilities)

<!-- tocstop -->



## Compile
To compile IP-Glasma, run `./compile_IPGlasma.sh`. It builds the code with CMake in the directory `build/` of the repository, which it empties first and deletes afterwards, and installs the executable `ipglasma` in the repository root. If the build fails, it stops and keeps `build/`. `./compile_IPGlasma.sh noMPI` builds the code without MPI.

Dependencies
* a C++17 compiler and CMake
* FFTW 3
* GSL
* optional: MPI (used if CMake finds it) and OpenMP (not with Apple Clang)

The code can also be built with CMake directly, e.g. `cmake -B build` and `cmake --build build`; the executable is then `build/src/ipglasma`.

The build type is `Release` (`-O3`) unless another one is given with `-DCMAKE_BUILD_TYPE`, e.g. `Debug` (`-g`, no optimization) or `RelWithDebInfo` (`-O2 -g`). Further compiler flags can be added with `-DCMAKE_CXX_FLAGS`, e.g. `-DCMAKE_CXX_FLAGS=-march=native`. The code is built without fast math (`-Ofast`, `-ffast-math`), which would switch off its checks for NaN.

### Docker
`docker/Dockerfile` builds an Ubuntu image with IP-Glasma compiled (with MPI and its unit tests, which run during the build) and the nucleus configurations downloaded, in `/home/ipglasma`, from the branch `main` of the GitHub repository (`--build-arg IPGLASMA_BRANCH=devel` for another branch). It also contains [subnucleondiffraction](https://github.com/hejajama/subnucleondiffraction) in `/home/subnucleondiffraction` (branch `master`, `--build-arg SUBNUCLEONDIFFRACTION_BRANCH=...`) and the Python packages of `validations/` and `utilities/`, so that the validation scripts run in it (see [validations/README.md](validations/README.md)), and the files to run it with Singularity/Apptainer:
```
docker build -t ipglasma docker/
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/work" -w /work ipglasma ipglasma input
```
File names in the input file are relative to the working directory, so data files from the repository are given with their path in the image, e.g. `nuclearConfigurationsPath /home/ipglasma/nucleusConfigurations`. Without `-u`, the container runs as root, and its outputs in the mounted directory belong to root.

### Reproducible runs
By default, FFTW picks its FFT algorithms by timing them when the program starts, so two runs with the same seed can differ by floating-point rounding, which the evolution accumulates to about 1e-12 (relative) in dN/dy and the gluon spectrum. Quantities that count lattice cells above a threshold can differ by more: with `eccentricityCutoff 0`, the area of the cells above the cutoff in `eccentricities<id>.dat` and the averages over it depend on the sign of the rounding in the vacuum (see `eccentricityCutoff`). For bit-identical output, build with
```
cmake -B build -DIPGLASMA_DETERMINISTIC_FFT=ON
cmake --build build
```
The first run then stores the chosen FFT plans in `ipglasma_fftw_wisdom.dat` in its working directory, and later runs that find this file reuse them. Runs are only bit-identical if they use the same wisdom file, so run them in the same directory or copy the file there. Different machines or FFTW versions can still choose different plans.

## Unit tests
A [doctest](https://github.com/doctest/doctest)-based unit test suite lives under `tests/` and covers small, fast, deterministic pieces of the code (matrix algebra, RNG stream properties, input parsing, ...) rather than full lattice evolution, so it runs in a few seconds. It is off by default; build and run it with:
```
cmake -B build -Dunittest=ON
cmake --build build
ctest --test-dir build --output-on-failure
```
It also runs automatically on every push/PR to `devel`/`main` via GitHub Actions (see `.github/workflows/tests.yml`), as do the quick modes of two validation setups, `lattice_symmetries` and `dilute_limit` (`.github/workflows/validations.yml`, see [validations/README.md](validations/README.md)), which run the calculation end to end (without JIMWLK). The device layer (see [Running on a GPU](#running-on-a-gpu)) is tested there through its host backend; `.github/workflows/device.yml` also runs the unit tests with the OpenCL backend on the CPU (PoCL) and compiles the CUDA backend, since the runners have no GPU.

## Running
```
./ipglasma [input file] [events per rank]
mpirun -np <ranks> ./ipglasma [input file] [events per rank]
./ipglasma --version
```
`--version` prints the version and exits, e.g. `IP-Glasma 2.0.0 (git 2.0.0-14-g1a2b3c4-dirty)`: the version set in `CMakeLists.txt`, followed by the output of `git describe --tags --always --dirty` for the source tree it was built from, i.e. the nearest tag, the number of commits since that tag, the abbreviated commit hash, and `-dirty` if the tracked files had uncommitted changes. The git description is recorded at every build, so it follows commits without a new `cmake` configure; it is left out if the code was not built from a git checkout. The same line is printed at start-up and written to the header of `usedParameters<id>.dat`, so the outputs of a run can be traced back to the commit that produced them. The input file defaults to `input`, and the number of events per MPI rank to 1; with MPI, the run generates ranks × events per rank events. The number of events per rank also enters the names of the Wilson-line files. File names in the input file (e.g. `nucleusQsTableFileName`) are relative to the working directory, and the output files are written there, apart from the Wilson-line files (see `wilsonLinePath` and [OUTPUT.md](OUTPUT.md)).

### The example input
The input file `input` of the repository describes Pb+Pb collisions at $\sqrt{s_{NN}}$ = 5.02 TeV with JIMWLK-evolved Wilson lines, with the IP-Glasma parameters of [arXiv:2502.05138](https://arxiv.org/abs/2502.05138) (the configuration `config/arXiv_2502.05138/parameters_dict_user_IPGJIMWLK_PbPb_5020.py` of [iEBE-MUSIC](https://github.com/chunshen1987/iEBE-MUSIC/tree/arXiv2502.05138) with the defaults of its `config/parameters_dict_master.py`, tag `arXiv2502.05138`): hot-spot nucleons with $Q_s$ fluctuations, $800^2$ sites at `L` = 30 fm, JIMWLK from $x$ = 0.01 to $1.29 \times 10^{-4}$, and the initial condition for hydrodynamics ($\epsilon$, $u^\mu$ and $\pi^{\mu\nu}$, `writeHydro`) at $\tau$ = 0.4 fm. Its nuclear $Q_s$ table, `qs2Adj_vs_Tp_vs_Y_240.in`, contains all rows of the table used there, `qs2Adj_vs_Tp_vs_Y_200.in`, unchanged. With `seed -1`, every run draws a new seed, which `usedParameters<event>.dat` records. A central event takes about 2 minutes with 8 threads on a laptop (Intel Core i7-13700HX: 132 s, three quarters of it in the JIMWLK evolution) and 2.4 GiB of memory; on a node with two AMD EPYC 7643 processors, it takes 209 s with 8 threads and 103 s with 48 (`validations/performance`, measured with the gluon multiplicity and the eccentricities instead of the hydrodynamic output).

### Threads and MPI ranks
Each event runs with `OMP_NUM_THREADS` OpenMP threads. The MPI ranks generate their events independently, with their own random numbers and output files, and only wait for each other at the end of the run (to combine the HDF5 files with `writeOutputsToHDF5 1`), so a run takes as long as its slowest rank.

With several threads per event, use one thread per physical core and set
```
export OMP_WAIT_POLICY=active
export OMP_PROC_BIND=close
export OMP_PLACES=cores
```
Several steps (the Wilson lines, their random numbers and the FFTs, also those of the Coulomb gauge fixing) alternate short parallel loops with short serial sections. With the default wait policy of GCC's OpenMP runtime, idle threads soon fall asleep and have to be woken up for every loop, and their cores slow down meanwhile. For a central Pb+Pb event at 256² and `L` = 30 fm without JIMWLK (at x = 10⁻⁴, with hydro output, eccentricities and gluon multiplicity), 8 threads take 1.8–1.9 s with these settings and 2.0–2.5 s with the default policy (8 s with one thread); the results do not change. Active waiting keeps the idle cores busy during the serial sections, so do not use it when the threads of all ranks together exceed the number of cores. For single-threaded events (`OMP_NUM_THREADS=1`, as in the validation scripts) the setting makes no difference.

With several MPI ranks of several threads on one node, each rank needs its own cores. `OMP_PROC_BIND` binds the threads within the cores the rank is given, so if the MPI launcher gives several ranks the same cores (e.g. a whole socket), their threads all land on the first cores of it, while the other cores stay idle. Bind each rank to as many cores as it has threads, e.g. for 4 ranks with 8 threads each:
```
export OMP_NUM_THREADS=8
mpirun -np 4 --map-by slot:PE=8 --bind-to core ./ipglasma input   # Open MPI
srun --ntasks=4 --cpus-per-task=8 ./ipglasma input                # SLURM
```


## Running on a GPU
The four stages that take almost all of the time of an event can run on a GPU: the Wilson lines of the nuclei, the JIMWLK evolution, the time steps of the classical Yang-Mills evolution, and the Coulomb gauge fixing for the gluon multiplicity. Everything else (the nuclei, the light-cone fields, $T^{\mu\nu}$, the flow velocity, the gluon spectrum and all output) runs on the CPU as before, and the input and output files do not change.

The GPU code is the device layer in `src/device/`. Its kernels (`ipg_kernels.h`: the sheets of the Wilson lines, the JIMWLK step, the leapfrog updates, the gauge-fixing iteration, an FFT and a random number generator) are written once, in the common subset of C, CUDA C++ and OpenCL C, and compiled for three backends:

| Backend | Build option | Hardware | Precision | FFT |
|---|---|---|---|---|
| `cuda` | `-DIPGLASMA_CUDA=ON` | NVIDIA GPUs | double (default) or single | cuFFT |
| `opencl` | `-DIPGLASMA_OPENCL=ON` | the GPU of Apple M processors; any other OpenCL 1.2 device | single on Apple M (their GPUs have no double precision); double elsewhere | mixed-radix FFT of the kernels |
| `host` | always built | the CPU | double (default) or single | mixed-radix FFT of the kernels |

The `host` backend runs the same kernels on the CPU. It is slower than the normal CPU code and is there to test the device layer, and the effect of single precision, on any machine.

### Building
```
# NVIDIA (CUDA toolkit with cuFFT; CMake 3.17 or newer)
cmake -B build -DIPGLASMA_CUDA=ON
# Apple M (OpenCL is part of macOS, nothing to install)
cmake -B build -DIPGLASMA_OPENCL=ON
cmake --build build
cmake --install build
```
Both options can be on. `-DCMAKE_CUDA_ARCHITECTURES=80` selects the GPU generation (80: A100), and `-DCUDAToolkit_ROOT=...` a toolkit that is not on the path. On Perlmutter, load `cudatoolkit` before running CMake.

### Running
The device is chosen at run time with environment variables. Without `IPGLASMA_DEVICE` the code runs on the CPU as before.

| Variable | Values | |
|---|---|---|
| `IPGLASMA_DEVICE` | `cuda`, `opencl`, `host`; unset or `cpu` for the CPU code | the backend |
| `IPGLASMA_DEVICE_PRECISION` | `double`, `single` | default: double if the device has it |
| `IPGLASMA_DEVICE_STAGES` | comma separated list of `wilsonlines`, `jimwlk`, `yangmills`, `gaugefix` | the stages on the device; default: all |
| `IPGLASMA_DEVICE_NOISE` | `host` (default), `device` | where the random numbers of the color charges and of the JIMWLK noise are drawn, see below |
| `IPGLASMA_DEVICE_PROFILE` | `1` | time every kernel, FFT and copy on the device; the times go to the profile of the run (`IPGLASMA_PROFILE=1`) as `device.kernel.<name>`, `device.fft`, `device.upload`, `device.download`. The device then waits after every call, so the run is slower. `device_vs_cpu.py --kernel-timing` sets it and lists the times |
| `IPGLASMA_CUDA_DEVICE` | number | the GPU; default: the rank of the process on its node (from the MPI launcher or Slurm) modulo the number of GPUs, 0 without MPI |
| `IPGLASMA_CUDA_FFT` | `cufft` (default), `kernel` | `kernel`: the FFT of the kernels instead of cuFFT, to cross-check it |
| `IPGLASMA_OPENCL_DEVICE` | number, part of the device name, or `list` | the OpenCL device (default: the first GPU); `list` prints the devices |

```
IPGLASMA_DEVICE=cuda ./ipglasma input
IPGLASMA_DEVICE=opencl ./ipglasma input
```
The log names the device and its precision. With MPI, the ranks on a node use their GPUs in turn (rank r on the node uses GPU r modulo the number of GPUs), so with as many ranks as GPUs every rank has a GPU of its own; if the job gives every rank its own GPU (e.g. Slurm with `--gpus-per-task=1`), each rank uses that one. `IPGLASMA_CUDA_DEVICE` chooses the GPU instead.

**Lattice size.** With cuFFT, any even `size`. The FFT of the kernels (`opencl`, `host`) needs an even `size` whose prime factors are at most 32, e.g. 512, 600, 800 or 1024; the run stops at start-up otherwise.

With the random numbers on the host, the host draws the noise of a JIMWLK step while the device still copies and computes the previous one, so their times overlap, and the slower of the two sets the pace. Whether drawing them on the device (`IPGLASMA_DEVICE_NOISE=device`) saves time therefore depends on the device: at 512² on an Apple M1 Pro the JIMWLK evolution took 10–12 s either way. On an NVIDIA RTX 4070 Laptop GPU (CUDA), in a Pb+Pb event of the example input at 800² (the CPU code with 16 threads: about 165 s), the host sets the pace in both precisions: the event takes 30 s in double and 26 s in single precision with the random numbers on the host, and 22 s and 10.5 s with the random numbers on the device (the JIMWLK evolution 14.3 s and 13.7 s on the host, 8.5 s and 1.4 s on the device). For production runs on a GPU, `IPGLASMA_DEVICE_NOISE=device` is therefore recommended; its events are statistically equivalent to those of the CPU code, but not the same events for the same seed (so a comparison with the CPU, like `validations/device_vs_cpu`, needs the default `host`).

**Random numbers.** By default the Gaussian numbers of the color charges of every sheet of the Wilson lines and of the noise of every JIMWLK step are drawn on the CPU from the random numbers of the run and copied to the device. A device run then uses the random numbers exactly like a CPU run and gives the same event for the same seed, which is what the comparison with the CPU needs. The generator is serial, however, and on a fast GPU it takes longer than the step itself. `IPGLASMA_DEVICE_NOISE=device` draws them on the device instead (Threefry-2x32 with 20 rounds, a counter-based generator, with a key from the random numbers of the run, and the Box-Muller transformation). The events are then statistically equivalent, but not the events a CPU run gives for the same seeds.

**Memory.** The fields on the device take about 90 real numbers per lattice site during the JIMWLK evolution (about 110 with the noise coupling) and 160 during the Yang-Mills evolution: 0.8 GB at 800² in double precision, half of that in single precision. With the CUDA context and the cuFFT plans, a Pb+Pb event of the example input at 800² in double precision took at most 0.95 GB of an RTX 4070 (`nvidia-smi`), during the Yang-Mills evolution; every stage releases its fields, and the stages with FFTs also the buffers and plans of the FFT, before the next one. It also keeps two pinned buffers on the host of the size of its largest copy to the device, about 90 MB each at 800² in double precision.

**Gauge fixing.** The device iterates the gauge transformation $G(x)$ only, and forms the links from the original ones in every iteration. The host applies $G$, projected onto SU(3), to its fields in double precision, and then checks the residual with the criterion of the CPU code, continuing the iteration there if necessary. The gauge-fixed fields are therefore an exact gauge transformation of the fields of the evolution also when the device computes in single precision, and the gauge is fixed to the same threshold. In single precision the residual the device measures cannot fall below the rounding of its links, about $3\times10^{-15}$; the threshold is lower than that for `size` above about 1300 at `L` = 30 fm. The device then stops when its residual no longer improves and the remaining iterations run on the CPU (two in the unit test of this case).

### Precision
In double precision the device repeats the arithmetic of the CPU code up to rounding. For a Pb+Pb event of the example input at 256² (`validations/device_vs_cpu`, with the `host` and `opencl` backends in double precision), the Wilson lines after the JIMWLK evolution differ by $10^{-14}$ from those of the CPU run, dN/dy and dE/dy by $10^{-12}$, and the hydro output agrees in all printed digits.

In single precision, which is all the GPU of an Apple M processor has, every operation rounds at $6\times10^{-8}$, and the about 300 JIMWLK steps accumulate this. This rounding is not unitary, and the energy density is linear in a non-unitary error of the links, so a single-precision device moves its Wilson lines and links back towards SU(3) after every JIMWLK and Yang-Mills step (one Newton-Schulz step), and the Wilson lines and links it returns are projected onto SU(3) in double precision on the host; without this the vacuum around the nuclei gets a spurious energy density that grows with the lattice size as $a^{-4}$ relative to the fields. In the same comparison, with CUDA on an RTX 4070 in single precision, the Wilson lines differ by $3\times10^{-6}$ (256²) and $4\times10^{-6}$ (800²) from those of the CPU run, dN/dy by $8\times10^{-7}$ and $5\times10^{-5}$, dE/dy by $10^{-6}$ or less, the energy density by at most $2\times10^{-5}$ where it is above 1% of its maximum and $10^{-4}$ between 0.1% and 1%, and the flow velocity by $10^{-5}$ where the energy density is above 10% of its maximum and $7\times10^{-5}$ between 1% and 10%; the `host` backend and `opencl` give the same. In the dilute cells between 0.1% and 1% of the maximum, the Landau matching amplifies the rounding: there the flow velocity differs by $3\times10^{-5}$ at 256² but by up to $3\times10^{-2}$ at 800² (up to $10^{-1}$ before the device moved its fields back towards SU(3) after every step). Where the flow velocity of dilute cells matters, use double precision. The run prints a warning when the device computes in single precision.

### Testing a build
The unit tests (`-Dunittest=ON`, see above) compare the FFT, the JIMWLK step and the leapfrog of every backend the build has, in both precisions, with the CPU code, and skip the backends without a device on the machine. `validations/device_vs_cpu/device_vs_cpu.py` compares a whole event (see `validations/README.md`):
```
cd validations/device_vs_cpu
python3 device_vs_cpu.py --ipglasma-path ../.. --devices cuda      # or opencl
```
Run both on a new machine before production. As of this version, the `host` backend and the `opencl` backend (on PoCL, an OpenCL implementation for CPUs) have been run and compared with the CPU code in both precisions; the `cuda` backend has been compiled and linked with the CUDA toolkit 13.5 (and its kernels assembled for the A100) but not yet run on a GPU, and the `opencl` backend has not yet been run on an Apple GPU.

## Input parameters
Every parameter is listed once in `src/ParameterTable.cpp`, together with its default value (if it is optional) and its validity checks; see `src/Parameters.h` for a more detailed description of each parameter.

The input file has one `key value` pair per line:
- `#` starts a comment that runs to the end of the line, and blank lines are ignored.
- A line with only `EndOfFile` ends the input; everything after it is ignored. It is optional.
- Unknown keys, keys given twice, missing required keys and malformed values (e.g. `256.0` for an integer) are errors. All problems are reported at once before the run stops.
- A parameter marked "only used with …" below is only read, and only required, when that setting is on. Otherwise it can be left out, and if it is given, it is ignored.

Each event writes the values of all input parameters it used to `usedParameters<event>.dat`, followed by its random seed and collision geometry as comments. The file is itself a valid input file. Running it does not reproduce the same event, though: the random numbers also depend on the MPI rank and on the event's position in the run. With a posterior file, `posteriorSet` in it is the set the event used, also with `posteriorSet -1`.

### Run control
- **runEvolution**: `1` samples the collision, runs the classical Yang-Mills evolution and writes the outputs. `0` stops after the Wilson lines of the two nuclei are built (and evolved with JIMWLK, see `useJIMWLK`); with `writeWilsonLines` they are written to disk
- **maxTime**: proper time $\tau$ in fm/c at which the classical Yang-Mills evolution stops
- **timeStepsPerLatticeSpacing** (optional, default `10`): number of time steps of the Yang-Mills evolution per lattice spacing $a$; the time step is about $a$ divided by this number, adjusted so that `maxTime` is a whole number of steps. The leapfrog is of second order, so the error falls like the square of the time step. For a central Pb+Pb event at $256^2$ and `L` = 30 fm (without JIMWLK, x = $10^{-4}$), $\tau\int T^{\tau\tau}\,d^2x \approx dE/d\eta$ between $\tau = 0.05$ and $0.4$ fm/c is within 0.2% of its limit at a vanishing time step for `10`, 0.05% for `20` and 0.01% for `40`, and the gluon multiplicity at 0.4 fm/c within 0.1%, 0.03% and 0.01%. The evolution takes proportionally longer, so `20` or more is only needed when $dE/d\eta$ or the multiplicity has to be known to better than about 0.1%
- **inverseQsForMaxTime**: `1` stops the evolution at $\tau = 1/\langle Q_s \rangle$ instead of `maxTime`, with $\langle Q_s \rangle$ the larger of the two nuclei's $Q_s$ averaged over the overlap region (see `runWithQs`); with `useJIMWLK 1` that of the initial condition, before the JIMWLK evolution. Not possible with `useNucleus 0`, which does not compute $\langle Q_s \rangle$

### Random seed
- **seed**: random seed; MPI rank 0 uses it, and rank $r > 0$ a seed derived from it and $r$ (SplitMix64). `-1` draws one seed for the run from `std::random_device`, prints it and uses it in its place, also in `usedParameters<id>.dat`, so that `seed` set to it repeats the run. It also enters the names of the Wilson-line files (see `writeWilsonLines`); with `useSeedList 1`, `seed -1` enters them as `0`
- **useSeedList**: `1` reads one seed per MPI rank from the file `seedList` in the working directory (rank $r$ uses the $(r+1)$-th number); it overrides `seed`
- **colorChargeSeed** (optional, default `-1`; only used when the color charges are sampled, `readInitialWilsonLines 0`): `-1` draws the color charges, and with `useJIMWLK 1` the noise of the evolution, from the random numbers of the run, after the geometry. A value $\ge 0$ draws the color charges and the JIMWLK noise from two separate generators, seeded with this value and the event id, so that both can be varied while the geometry (nucleon positions, hot spots, impact parameter), which `seed` determines, stays the same, e.g. to measure their statistical spread at a fixed geometry. The random numbers of the run then only draw the geometry, so those of the next event do not depend on the color charges or the JIMWLK evolution, but differ from a run with `-1`. With read Wilson lines, `colorChargeSeed` is not read, and the JIMWLK noise comes from the random numbers of the run

### Lattice
- **size**: controls the size of the lattice that is `size`$^2$.
  - Recommended to be of the form $2^n$
- **L**: the total physical extent of the lattice (in fm)
  - The lattice spacing $a$ = `L`/`size` has to resolve the color-charge density $g^2\mu = Q_s/$`QsMuRatio`: the gluon multiplicity converges only for $g^2\mu a \lesssim 1$ (like $a^2$; for a constant $g^2\mu$ it is within about 4% of its limit for $g^2\mu a \lesssim 0.6$), the energy more slowly (like $a$, from the $1/k^4$ tail of the gluon spectrum up to the lattice cutoff), and the JIMWLK evolution raises $Q_s$ and with it the required resolution. Small hot spots make $g^2\mu$ large: with the `BGq 0.3` of the example input, the median $g^2\mu$ of a central Pb+Pb event at x = $10^{-4}$ (weighted with $(g^2\mu)^2$, like the multiplicity) is about 5 GeV, so $a \lesssim 0.03$ fm is needed (see `validations/numerical_parameters`). Every event prints this median of $g^2\mu a$, and a warning if it is above 1. It is that of the color charges the Wilson lines are built from: with `useJIMWLK 1` at `jimwlkInitialX`, before the evolution (about 0.5 for the example input, at x = 0.01 and $a$ = 0.0375 fm), and for Wilson lines read with `readInitialWilsonLines` that of their geometry files (with `useNucleus 0`, which has none, nothing is printed). For a Pb+Pb event at $256^2$ and `L` = 30 fm with `useJIMWLK 0` and x = $10^{-4}$:
    ```
    [Info] 110 MB [Init::init]: median g^2 mu a = 3.03707 (g^2 mu = 5.114 GeV, a = 0.117188 fm), weighted with (g^2 mu)^2
    [Warning] [Init::init]: the lattice does not resolve the color-charge density: the median g^2 mu a is 3.03707 > 1. ...
    ```
- **Ny**: number of longitudinal layers of color charges per nucleus, at least 1: each Wilson line is a product of `Ny` factors, each sampled with the color-charge density $g^2\mu^2/N_y$ (T. Lappi, Eur. Phys. J. C 55 (2008) 285)

### Initial state
- **useNucleus**
  - 1: nucleus with finite geometry
  - 0: infinite target with constant color charge density controlled by `g2muGeV`

  The boundaries of the lattice follow from this choice. With `useNucleus 0` the lattice is periodic: the Wilson lines, which come from the FFT solution of the Poisson equation, are periodic, and the forward light cone, the classical evolution, $T^{\mu\nu}$ and the interpolation of the outputs take the neighbors of a site at an edge from the opposite edge, as the gauge fixing and the FFTs of the gluon multiplicity always did. The infinite target is then translation invariant, as on the periodic lattices of the classical Yang-Mills references (e.g. T. Lappi, Phys. Rev. C 67 (2003) 054903), up to the rare restarts of the light-cone solver, whose random starting points depend on the site. Wilson lines read with `readInitialWilsonLines` and `useNucleus 0` must be periodic as well, as those IP-Glasma writes are. With `useNucleus 1` the boundaries are clamped: the neighbor across an edge is the site itself, since the nuclei, shifted by the impact parameter, are not periodic, and $T^{\mu\nu}$ is 0 on the outermost ring of cells (with $T^{\tau x}$, $T^{x\eta}$ also on the last interior column and $T^{\tau y}$, $T^{y\eta}$ on the last interior row), where its stencils would leave the lattice. The nuclei must therefore lie well inside the lattice.
- **g2muGeV** (only used with `useNucleus 0`): the constant $g^2\mu$ in GeV, positive; it is converted to lattice units with the lattice spacing $a$ = `L`/`size`, so the physical system does not depend on the lattice
- **projectile** and **target**: specify nuclei
  - Typical values: `p`, `Pb`, `Au`
  - See `src/Glauber.cpp` for all supported nuclei and details
- **sqrtS** (only used with `useFluctuatingX 1` or `usePseudoRapidity 1`): center-of-mass energy per nucleon pair $\sqrt{s}$ in GeV. It enters Bjorken $x$ with `useFluctuatingX 1` (see `xQsFactor`) and the pseudorapidity Jacobian (see `usePseudoRapidity`); it does not set `sigmaNN`
- **m**: infrared regulator in GeV of the propagator $1/(k^2+m^2)$ (see `UVDamp`); with `0`, the $k = 0$ mode is removed instead
- **UVDamp**: UV damping length in GeV⁻¹, not negative: the propagator $1/(k^2+m^2)$ that gives the gauge field of the color charges is multiplied by $e^{-|k| \cdot \mathrm{UVDamp}}$, also with `m` = 0, where the $k = 0$ mode is removed; `0` for no damping
- **removeZeroMode** (optional, default `0`): `1` removes the $k = 0$ mode of the propagator also with `m` > 0, as the code of T. Lappi for [arXiv:0711.3039](https://arxiv.org/abs/0711.3039) did (#148); with `m` = 0 it is always removed. The mode is a shift of the color potential of each layer that is constant over the lattice; since it is added before the exponentiation, it changes the Wilson lines, e.g. Q_s by 3% for `Ny 1` in the setup of that paper
- **BG**: nucleon width in GeV⁻². With `nucleonModel gaussian` the nucleon's thickness is $T \sim e^{-b^2/(2B_G)}$; with `hotspots` and `strings` it is the width of the hot-spot position distribution (see `omega`)
- **nucleonModel**: transverse structure of a nucleon
  - `gaussian`: a single Gaussian of width `BG` (optionally elongated by `protonAnisotropy`)
  - `hotspots`: `Nq` Gaussian hot spots of width `BGq`, whose positions are distributed with width `BG`
  - `strings`: three hot spots, sampled as for `hotspots`, connected by strings that meet at a junction, the point with the shortest total string length (Fermat point, computed in 3D). Each hot spot is moved to a random point on its string, between the junction and its sampled position, uniformly by default (see `stringHotSpotPower`), so the nucleon is smaller than with `hotspots` for the same `BG`. The minimum distance `dqMin` applies to the sampled hot spots (the ends of the strings), not to the moved ones. Uses the hot-spot parameters except `Nq` and `NqFluc`.

  The parameters of the other models are not read.
- **protonAnisotropy** (`gaussian`): anisotropy $\delta > -1$ of the nucleon, $T \propto \sqrt{1+\delta} e^{-(b^2 + \delta (\vec b \cdot \hat n)^2)/(2B_G)}$ with a random direction $\hat n$ per nucleon, so the nucleon is narrower along $\hat n$ for $\delta > 0$; `0` gives a round nucleon
- **BGq** (`hotspots`, `strings`): mean width $B_q$ in GeV⁻² of the hot spots, whose density profile is $T_q \sim e^{-b^2/(2B_q)}$. All hot spots of a nucleon share one width. With `BGqVar 0` it is exactly `BGq`, which must be positive; otherwise it fluctuates from nucleon to nucleon around the mean `BGq` but never falls below 0.09 GeV⁻²: it is 0.09 GeV⁻² plus a log-normal number with mean `BGq` $-$ 0.09 and variance `BGqVar`, so `BGq` must then be larger than 0.09 GeV⁻²
- **BGqVar** (`hotspots`, `strings`): variance in GeV⁻⁴ of the hot-spot width from nucleon to nucleon (see `BGq`); `0` gives every nucleon the width `BGq`
- **dqMin** (`hotspots`, `strings`): minimum distance in fm between the hot spots of a nucleon, in 3D for `omega 1` and in the transverse plane otherwise. It is kept on a best-effort basis: a hot spot keeps its sampled radius and only its direction is redrawn, up to 100 times. With `strings` it applies to the ends of the strings
- **omega** (`hotspots`, `strings`): shape and width of the distribution of the hot-spot positions; it changes both, not only 2D against 3D
  - `1` (more precisely $|\omega - 1| < 10^{-8}$): positions in 3D, each coordinate Gaussian with variance `BG`, so the transverse distribution is a Gaussian with $\langle b^2 \rangle = 2 B_G$
  - any other value: positions in the transverse plane, at a uniformly random angle and radius $b = \sqrt{2\omega x B_G}$, where $x$ follows the density $\propto Q(1/\omega, x)$ (regularized upper incomplete gamma function), so $\langle b^2 \rangle = (1+\omega) B_G$. The shape is not a Gaussian: for $\omega < 1$ the distribution is flatter and more compact, approaching a uniform disk of radius $\sqrt{2 B_G}$ for $\omega \to 0$; for $\omega > 1$ it is more peaked at the center with a longer tail. For $\omega \to 1$ it approaches the Gaussian of `omega 1`
- **stringHotSpotPower** (optional, default `0`, `strings`): power $k > -1$ of the distribution of the moved hot spots along their strings: the position $t$ on a string, from $t = 0$ at the junction to $t = 1$ at its end (the sampled hot spot), has the density $(k+1)\,t^k$, sampled as $t = u^{1/(k+1)}$ with $u$ uniform, so $\langle t \rangle = (k+1)/(k+2)$. `0` places the hot spots uniformly along the strings; $k > 0$ moves them towards the ends of the strings ($k = 1$: density $2t$, $\langle t \rangle = 2/3$; $k \to \infty$: at the sampled hot spots), and $-1 < k < 0$ towards the junction. It changes only where the hot spots sit on the strings, not the ends of the strings, whose distribution `BG` and `omega` set. Every value uses the same random numbers, so with the same seed the strings stay the same and only the hot spots move along them
- **Nq** (`hotspots`): mean number of hot spots per nucleon, at least 1; a fractional value such as 2.5 gives 2 or 3 hot spots with the corresponding probabilities (plus the fluctuation set by `NqFluc`)
- **NqFluc** (`hotspots`): mean of a Poisson-distributed number of hot spots added to the `Nq` ones: a nucleon gets `Nq` hot spots (rounded as described for `Nq`) plus a Poisson number with mean `NqFluc`, so the mean is `Nq` + `NqFluc`; e.g. `Nq 2` and `NqFluc 1` give 3 on average. `0` for no fluctuation. Every nucleon has at least one hot spot
- **shiftConstituentQuarkProtonOrigin** (`hotspots`, `strings`): whether to shift the center-of-mass to origin (1) or not (0) after sampling the hot spot positions
- **smearQs**: enable (1) or disable (0) saturation scale fluctuations: the thickness of each nucleon (`gaussian`) or each hot spot (`hotspots`, `strings`) is multiplied by a log-normal factor $e^{X}/e^{\sigma^2/2}$ with mean 1, where $X$ is Gaussian with width $\sigma$ = `smearingWidth`
- **smearingWidth** (only used with `smearQs 1`): width $\sigma$ of the saturation scale fluctuations (see `smearQs`), parameter $\sigma$ in Eq. (23) of [arXiv:1607.01711](https://arxiv.org/pdf/1607.01711)
- **QsMuRatio**: ratio $Q_s/(g^2\mu)$, positive, the same for both nuclei: a cell's color-charge density is $g^2\mu = Q_s/$`QsMuRatio`, with $Q_s$ from `nucleusQsTableFileName`
- **nucleusQsTableFileName**: file with the table of $Q_s^2$ as a function of the summed nucleon thickness $T_p$ and rapidity $y$ (e.g. `qs2Adj_vs_Tp_vs_Y_240.in` in the repository root), relative to the working directory; the file is only read with `useNucleus 1`
- **projectileX** and **targetX** (only used with `useFluctuatingX 0`): Bjorken $x$ of the projectile and of the target. Without JIMWLK and with `useFluctuatingX 0`, $Q_s^2$ of each nucleus is read from the nuclear $Q_s$ table at $y = \ln(0.01/x)$, so both must not be larger than 0.01 (the table covers $0 \le y \le 10.75$, larger values use $Q_s$ at $y = 10.75$). With `useJIMWLK 1`, the nuclei are evolved from `jimwlkInitialX` (or from `readWilsonLinesX` for read Wilson lines) to these $x$, which must then not be larger than it.
- **useFluctuatingX**: controls how to determine Bjorken $x$ when generating the initial condition; must be `0` with `useJIMWLK 1`, where $Q_s^2$ is evaluated at the fixed $x$ = `jimwlkInitialX`
  - 1: Dynamically determined $b_\perp$ dependent $x$, see `xQsFactor`
  - 0: Fixed $x$, `projectileX` and `targetX`
- **rapidity**: rapidity $y$ at which the gluon and hadron spectra are computed (`computeGluonMultiplicity`, `writeHadronSpectrum`). It does not set the $x$ of the nuclei, except with `useFluctuatingX 1` (see `xQsFactor`)
- **xQsFactor** (only used with `useFluctuatingX 1`): the factor $\beta$ in $x = \beta Q_s e^{\pm y}/\sqrt{s}$ ($+$ for the projectile, $-$ for the target), with $y$ = `rapidity`. $x$ and the local $Q_s$ are solved for self-consistently in every cell; for $x > 0.01$ the table's $Q_s^2$ at $y = 0$ is extrapolated with the factor $[(1-x)/0.99]^{5.6} (0.01/x)^{0.2}$, which vanishes at $x = 1$, so the solution lies below $x = 1$. It is found by iterating $x \to \beta Q_s(x) e^{\pm y}/\sqrt{s}$, and by bisection in $\ln x$ in the cells where the iteration jumps to $x \geq 1$, does not converge in 1000 steps (it oscillates for solutions above $x \approx 0.24$), or, at $y < 0$, stops after its first step, which takes $Q_s$ at the $x$ of the start value $Q_s$ = 1 GeV
- **usePseudoRapidity**: `1`: `rapidity` is a pseudorapidity $\eta$, and the gluon multiplicity and hadron spectrum are given per unit $\eta$ instead of $y$, with the Jacobian for a particle of mass `jacobianMass` and transverse momentum $P = 0.13 + 0.32 (\sqrt{s}/\mathrm{TeV})^{0.115}$ GeV. With `useFluctuatingX 1`, $\eta$ is converted to $y$ with the same mass and momentum for the fluctuating $x$
- **jacobianMass** (only used with `usePseudoRapidity 1`): mass in GeV in the rapidity-pseudorapidity Jacobian

### Collision geometry
With `runEvolution 1` and `useNucleus 1`, the collision is drawn before the Wilson lines are built: the nuclei (nucleon positions and substructure), the impact parameter and the reaction-plane angle are drawn together until the nucleons collide ($N_\text{part} \ge 2$, and `useFixedNpart` if set) and the event passes the criteria on the lattice (an overlap region, `minimumQs2ST`). Every configuration of the nuclei thus enters with its probability to collide, as in a Monte Carlo Glauber sample. Nuclei read with their Wilson lines (`readInitialWilsonLines`) keep their configuration, and only the impact parameter and the angle are redrawn. The run stops with an error after 100000 attempts, or after 1000 attempts rejected by the criteria on the lattice, e.g. if `bMin` is beyond the range where the nuclei overlap.

- **sigmaNN**: inelastic nucleon-nucleon cross section in mb, positive, used to decide which nucleons collide
- **gaussianWounding** (only used with `useNucleus 1`): how it is decided whether two nucleons collide
  - 0: hard sphere, they collide if their transverse distance $d$ is below $\sqrt{\sigma_{NN}/\pi}$
  - 1: they collide with the probability $p(d) = G e^{-G \pi d^2/\sigma_{NN}}$, $G = 0.92$, the Gaussian wounding profile of GLISSANDO (Eq. (13) of [arXiv:0710.5731](https://arxiv.org/abs/0710.5731)); its value of $G$ is taken from analyses of pp scattering at ISR energies (U. Amaldi and K. R. Schubert, Nucl. Phys. B 166 (1980) 301) and from A. Białas and A. Bzdak, Acta Phys. Polon. B 38 (2007) 159. Both profiles integrate to $\sigma_{NN}$
- **bMin** and **bMax** (only used with `useNucleus 1`): range of the impact parameter $b$ in fm, $0 \le$ `bMin` $\le$ `bMax`. The nuclei are shifted by whole lattice sites, so the sampled impact-parameter vector is rounded to the closest lattice vector, each component to a multiple of the lattice spacing $a$ = `L`/`size`. The collision geometry and the outputs use $b$ and $\phi_{RP}$ of that vector ($\phi_{RP} = 0$ if it is zero), so $b$ can lie up to $a/\sqrt{2}$ outside the range
- **sampleBFromLinearDistribution** (only used with `useNucleus 1`): `1` samples $b$ with a probability density $\propto b$ (uniform in the transverse plane, as for minimum-bias events), `0` uniformly in $b$
- **rotateReactionPlane** (only used with `useNucleus 1`): `1` points the impact parameter in a uniformly random direction (reaction-plane angle $\phi_{RP}$ with $0 \le \phi_{RP} < 2\pi$), `0` along $x$
- **useFixedNpart** (only used with `useNucleus 1`): not negative; if not `0`, the collision is redrawn (see above) until the event has exactly this number of participants; the value must be reachable for the nuclei
- **minimumQs2ST**: trigger on high-multiplicity events: the collision is redrawn (see the start of this section) until $Q_{s,\min}^2 S_T$ exceeds this value (a non-negative number; `0` for no trigger). $Q_{s,\min}^2 S_T$ is the sum over all lattice cells of the smaller of the two nuclei's $Q_s^2$ times the cell area

### Nucleon positions
- **nucleonPositionsFromFile**: `1` takes each nucleus' nucleon positions from a randomly chosen configuration in the files in `nuclearConfigurationsPath` (see `lightNucleusOption`) and assigns the protons randomly; species without a file are sampled as with `0`. `0` samples them: a proton is a single nucleon, a deuteron's neutron-proton separation $r$ is drawn in 3D from the Hulthén wave function $\psi(r) \propto (e^{-ar} - e^{-br})/r$ ($a$ = 0.228 fm⁻¹, $b$ = 1.18 fm⁻¹), in a random direction, with the nucleons at $\pm r/2$, and heavier nuclei from the density profile of their species (see [Nuclear density profiles](#nuclear-density-profiles))
- **nuclearConfigurationsPath** (optional, default `./nucleusConfigurations`, only used with `useNucleus 1`, `readInitialWilsonLines 0`, and `nucleonPositionsFromFile 1` or a nonzero polarization): directory of the configuration files; running `download_nucleusTables.sh` inside `nucleusConfigurations/` downloads them there, from a fixed commit of the [configuration repository](https://bitbucket.org/wayne_state_nuclear_theory/glaubernucleusconfigs), whose README gives their sources, and checks them against `SHA256SUMS`
- **lightNucleusOption** (only used with `useNucleus 1`, `readInitialWilsonLines 0`, and `nucleonPositionsFromFile 1` or a nonzero polarization): which configuration file `nucleonPositionsFromFile 1` uses. The file is chosen by the mass number $A$:
  - $A = 3$: `0` ³He, `1` triton (with one proton)
  - $A = 12$ (C): `0` variational Monte Carlo (VMC), `1` alpha clusters
  - $A = 16$ (O): `0` VMC, `1` alpha clusters, `2`/`3` clustered/uniform PGCM, `4`/`5` NLEFT with positive/negative weights
  - $A = 20$ (Ne): `0` or `2` clustered PGCM, `3` uniform PGCM, `4`/`5` NLEFT with positive/negative weights
  - $A = 40$: `0` VMC, `4` NLEFT (Ar files, also used for Ca)
  - d, ⁴He, Ne22, Au and Pb have one file each (for the deuteron see `polarizationProjectileJz`) and ignore this parameter. For the species above, a value that is not listed is rejected when reading the input
- **polarizationProjectile** and **polarizationTarget**: orientation of the nucleus, applied after its nucleon positions are sampled or read
  - 0: random orientation
  - 1: longitudinal: the nucleus' $z$ axis (the symmetry axis of a deformed Woods-Saxon nucleus) stays along the beam, with a random rotation about it
  - 2: transverse: the $z$ axis is turned to the $+y$ direction
- **polarizationProjectileJz** and **polarizationTargetJz** (only used with `useNucleus 1`, `readInitialWilsonLines 0`, and a nonzero `polarizationProjectile` or `polarizationTarget`, respectively): for a deuteron read from file (`nucleonPositionsFromFile 1`), $|J_z| = 1$ (any value within $10^{-8}$ of 1) uses the $J_z = \pm 1$ configurations and any other value the $J_z = 0$ ones. With polarization `0` they are not used: each event takes $J_z = 0$ with probability 1/3 and $J_z = \pm 1$ otherwise
- **useSmoothNucleus**: test option: `1` replaces the nucleons by the smooth thickness of each nucleus' density profile (without deformation, nucleons or hot spots; for the deuteron the nucleon density, whose radius is half the neutron-proton separation of the Hulthén wave function); $N_\text{part}$ and $N_\text{coll}$ are set to 2, and the `NpartList`/`NcollList` files are not written
- **nucleiToAverage**: number $n$ of nuclei to average over, at least 1, `1` for normal runs. With $n > 1$, $n$ projectile and $n$ target nuclei are sampled (or read from file) and oriented independently, and every nucleon's thickness is divided by $n$, which gives a smoother thickness. $N_\text{part}$, $N_\text{coll}$ and the `NpartList`/`NcollList` files then count the nucleons of all $n$ nuclei, colliding every projectile with every target nucleon, so they are roughly $n N_\text{part}$ and $n^2 N_\text{coll}$; `useFixedNpart` refers to these totals. Not allowed for collisions with a proton

### Nuclear density profiles
Without configuration files, the nucleons of a nucleus with $A > 2$ are sampled from the radial density profile of its species, the profile the nuclear thickness integrals use too. `src/Glauber.cpp` has the built-in profile and parameters of each species:

| Profile | $\rho(r) \propto$ | Species |
|---|---|---|
| 3-parameter Fermi, a Woods-Saxon for $w = 0$ | $(1 + w r^2/R^2) / (1 + e^{(r-R)/a})$ | O and Ca ($w \neq 0$); Ne, Ne22, Al, Ar, Fe, Cu, Ru, Zr, Xe, W, Pt, Au, Pb, U ($w = 0$) |
| 3-parameter Gauss | $(1 + w r^2/R^2) / (1 + e^{(r^2-R^2)/a^2})$ | S |
| harmonic oscillator | $(1 + w r^2/a^2) e^{-r^2/a^2}$ | C |

He3 and He4 have no built-in profile, so they need configuration files (`nucleonPositionsFromFile 1`) or Woods-Saxon parameters from the input (`useInputWSParams 1`); a smooth He3 or He4 nucleus (`useSmoothNucleus 1`) needs the input parameters. A deformed nucleus is sampled from the 3-parameter Fermi profile with the angle-dependent radius $R(\theta, \phi) = R [1 + \beta_2 (\cos(\gamma) Y_{20} + \sin(\gamma) Y_{22}) + \beta_3 Y_{30} + \beta_4 Y_{40}]$. These species are deformed by default:

| Species | $\beta_2$ | $\beta_3$ | $\beta_4$ | $\gamma$ |
|---|---|---|---|---|
| O | −0.01 | −0.258 | −0.122 | 0 |
| Cu | 0.162 | 0 | −0.006 | 0 |
| Ru | 0.158 | 0 | 0 | 0 |
| Xe | 0.207 | 0 | 0 | 26.93° (0.4700 rad) |
| Au | −0.13 | 0 | −0.03 | 0 |
| U | 0.28 | 0 | 0.093 | 0 |

Xe is triaxial, so it keeps `dMin` only with `forceDMin 1` (see `dMin`). The sources are given with the parameters in `src/Glauber.cpp`, and [#177](https://github.com/schenke/ipglasma/issues/177) has the discussion of the values. $R$, $a$ and $w$ are mostly those of nuclear charge densities, used as the density of the nucleon centers: from elastic electron scattering compiled by [De Vries et al. (1987)](https://doi.org/10.1016/0092-640X(87)90013-1) for O, Ne, Ne22, S, Ar, Al, Ca, Fe, Cu, W and U, for Pb those of ²⁰⁷Pb (as for ²⁰⁸Pb in TGlauberMC, [arXiv:1408.2549](https://arxiv.org/abs/1408.2549)), for C the modified harmonic oscillator of ¹²C of [De Jager et al. (1974)](https://doi.org/10.1016/S0092-640X(74)80002-1), and for Pt, which is ¹⁹⁶Pt, the two-parameter Fermi distribution from muonic atoms of [Fricke et al. (1995)](https://doi.org/10.1006/adnd.1995.1007) (skin thickness 2.30 fm). Au is as in Table I of [arXiv:1403.2232](https://arxiv.org/abs/1403.2232). Ru and Zr ([arXiv:1607.04697](https://arxiv.org/abs/1607.04697)) and Xe, the triaxial Woods-Saxon fit of [arXiv:2108.09578](https://arxiv.org/abs/2108.09578) to energy-density-functional calculations, are nucleon densities. The deformations of Au are those of arXiv:1403.2232 (those of FRDM(1995), [nucl-th/9308022](https://arxiv.org/abs/nucl-th/9308022), rounded), those of Cu from FRDM(1995), those of O from FRDM(2012) ([arXiv:1508.06294](https://arxiv.org/abs/1508.06294)), $\beta_2$ of U from [nucl-th/0411054](https://arxiv.org/abs/nucl-th/0411054) with $\beta_4$ from FRDM(1995) (a Woods-Saxon fit to energy-density-functional densities gives $\beta_2 = 0.247$ and $\beta_4 = 0.081$, [arXiv:2302.13617](https://arxiv.org/abs/2302.13617)), $\beta_2$ of Ru from the measured $B(E2)$ ([Raman et al. (2001)](https://doi.org/10.1006/adnd.2001.0858)), and those of Xe from arXiv:2108.09578. Zr and Ar are spherical.

- **useInputWSParams**: `1` makes both nuclei with A > 2 Woods-Saxon nuclei (3-parameter Fermi with $w = 0$, whatever their built-in profile) with the input values of `radiusWS`, `diffusenessWS`, `beta2`, `beta3`, `beta4`, `gamma`, `deltaRnp` and `deltaAnp`, which are only used with `1`, instead of the built-in ones. The proton and the deuteron keep their own description, so e.g. d+Au can use the input parameters for Au. A nucleus whose deformation parameters are all 0 (within $10^{-8}$) is sampled as spherical
- **radiusWS**: radius $R$ in fm, positive
- **diffusenessWS**: diffuseness $a$ in fm, positive
- **beta2**, **beta3** and **beta4**: deformation parameters $\beta_2$, $\beta_3$ and $\beta_4$
- **gamma**: triaxiality angle $\gamma$ in radians
- **deltaRnp** and **deltaAnp**: neutron skin: neutrons are sampled with radius $R$ + `deltaRnp` and diffuseness $a$ + `deltaAnp` (in fm); both are 0 without `useInputWSParams 1`
- **forceDMin**: `1` enforces `dMin` strictly for deformed nuclei: a nucleon's position is redrawn until it is at least `dMin` away from all others; the run stops with an error if a nucleon cannot be placed in 10000 draws. `0` keeps `dMin` on a best-effort basis (see `dMin`)
- **dMin**: minimum distance in fm between two nucleons of a nucleus sampled from its density profile, also used with `useInputWSParams 0`. Without `forceDMin` it is kept on a best-effort basis: a nucleon keeps its sampled radius and only its direction is redrawn, up to 100 times; triaxial nuclei ($\gamma \neq 0$) then ignore it, since their density depends on every angle (use `forceDMin 1` for them). `0` for no minimum distance

### Coupling
- **g**: coupling constant $g$ of the classical Yang-Mills fields, positive; with fixed coupling, $\alpha_s = g^2/(4\pi)$
- **runningCoupling**: `0` for the fixed coupling. `1` rescales the energy density and $T^{\mu\nu}$ output, the gluon multiplicity and the eccentricities by $g^2/(4\pi\alpha_s(Q))$, with $\alpha_s(Q) = \frac{4\pi}{\beta_0 c \ln[(\mu_0/\Lambda_\mathrm{QCD})^{2/c} + (Q/\Lambda_\mathrm{QCD})^{2/c}]}$, $\beta_0 = (11 N_c - 2 N_f)/3$ and $Q$ = `runningCouplingQsFactor` times the $Q_s$ chosen by `runWithQs` and `runWithLocalQs`. All of them use the same factor in each cell, except that the gluon multiplicity uses $k_T$ with `runWithKt 1`. With `useJIMWLK 1`, $Q_s$ (averaged or local) is that of the initial condition, computed from the color-charge densities before the JIMWLK evolution, not of the evolved Wilson lines. Needs `useNucleus 1` and `LambdaQCD` < `mu0`
- **mu0** (only used with `runningCoupling 1`): $\mu_0$ in GeV, keeps $\alpha_s$ finite for $Q \to 0$
- **c** (only used with `runningCoupling 1`): how sharply $\alpha_s$ changes over from the $\mu_0$ to the $Q$ regime; must be positive
- **LambdaQCD** (optional, default `0.2`, only used with `runningCoupling 1`): $\Lambda_\mathrm{QCD}$ in GeV
- **nFlavors** (optional, default `3`): number of quark flavors $N_f$ in $\beta_0$, between 0 and 16; also used by the JIMWLK running coupling
- **runWithQs** (only used with `runningCoupling 1`): which of the two nuclei's $Q_s$ sets the scale: `0` the smaller, `1` the average, `2` the larger, averaged ($\sqrt{\langle Q_s^2 \rangle}$) over the overlap region, or per cell with `runWithLocalQs 1`
- **runningCouplingQsFactor** (only used with `runningCoupling 1`): factor multiplying $Q_s$ (or $k_T$ with `runWithKt 1`) to give the scale $Q$
- **runWithLocalQs** (only used with `runningCoupling 1`): `1` uses the local $Q_s$ of each cell instead of the overlap-region average (for the energy density and $T^{\mu\nu}$ output, the gluon multiplicity and the eccentricities)
- **runWithKt** (only used with `runningCoupling 1`): `1` computes the gluon multiplicity with $\alpha_s(Q)$, $Q$ = `runningCouplingQsFactor` $k_T$, in each $k_T$ bin instead of with the $Q_s$-based coupling; the energy density and $T^{\mu\nu}$ output and the eccentricities keep the $Q_s$-based coupling


### Output
The files themselves (names, order, layout, columns and units) are described in [OUTPUT.md](OUTPUT.md). Every output has its own switch, except `usedParameters<event>.dat`, which is always written (`NpartdNdy-t*` and `gluonMultiplicity*.json` share `computeGluonMultiplicity`). The hydro, Jazma and $T^{\mu\nu}$ files, the multiplicity, the eccentricities and the collision-geometry files (`NpartList`, `NcollList`, `NgluonEstimators`) are only written with `runEvolution 1`, the collision-geometry files and the Wilson-line geometry files only with `useNucleus 1`.

 - **writeHydro**: `1` writes the initial condition for hydrodynamic simulations, $\epsilon$, $u^\mu$ and $\pi^{\mu\nu}$ (`epsilon-u-Hydro-*.dat`), at the final time and at `outputTimes`
 - **writeJazma**: `1` writes the energy density of the Jazma model (`Jazma-Hydro-*.dat`), at the final time and at `outputTimes`
 - **writeTmunu**: `1` writes $T^{\mu\nu}$, e.g. for effective kinetic theory (KoMPoST) simulations (`Tmunu-*`), at the final time and at `outputTimes`
 - **writeTmunuBinary** (optional, default `1`, only used with `writeTmunu 1`): $T^{\mu\nu}$ in binary (`.ipgt`, `1`) or text (`.dat`, `0`) format
 - **outputTimes** (optional, default `none`, only used with `writeHydro`, `writeJazma` or `writeTmunu` 1): comma-separated proper times in fm/c (no spaces), e.g. `0.1,0.2,0.3,0.4`, at which these files are also written before the final time; `none` for only the final time. Each time is rounded down to a time step and must be smaller than `maxTime`; with `inverseQsForMaxTime 1`, times that are not before the final time are skipped
 - **sizeOutput**, **LOutput** (only used with `writeHydro`, `writeJazma` or `writeTmunu` 1): number of grid points per direction and side length [fm] of the transverse output grid the fields are interpolated to, both positive. `LOutput` can be larger than `L`, to leave room for the hydrodynamic expansion (34 fm for the 30 fm lattice of the example input); outside the lattice the output is vacuum
 - **computeGluonMultiplicity**: at the final time, measure the gluon spectrum and multiplicity (files `NpartdNdy-t*` and `gluonMultiplicity*.json`)
 - **writeHadronSpectrum** (optional, default `0`, only used with `computeGluonMultiplicity 1`): `1` also writes the hadron spectrum from fragmenting the gluon spectrum (`multiplicityHadrons<id>.dat`)
 - **gluonSpectrumEstimator** (optional, default `1`, only used with `computeGluonMultiplicity 1`): how the gluon spectrum counts gluons (issues #140, #146)
   - `1` (the default): from the projection of the Coulomb-gauge potentials and their momenta onto the free boost-invariant modes (Hankel functions of kτ), the definition of the gluon number in classical-statistical simulations of the expanding glasma ([J. Berges, K. Boguslavski, S. Schlichting, R. Venugopalan, Phys. Rev. D 89 (2014) 074011](https://arxiv.org/abs/1303.5650) and [Phys. Rev. D 89 (2014) 114007](https://arxiv.org/abs/1311.3005)), for boost-invariant fields. For free fields this does not depend on τ, also for kτ < 1, and for kτ ≫ 1 it agrees with `0`. It needs three more Fourier transforms and three more N² fields of matrices at the final measurement, about 255 MB at 768² and 450 MB at 1024²; `0` needs neither. `NpartdNdy-t*` gives the estimator in column 7. The spectrum, dN/dy and dE/dy (`NpartdNdy-t*`, `gluonMultiplicity*.json`, the hadron spectrum) are then those of the projection, and `gluonMultiplicity*.json` also gives dN/dy and dE/dy of `0`
   - `0`: from the electric fields in Coulomb gauge, n(k) = 2|E(k)|²/ω, the estimator of IP-Glasma 1.x. This is the gluon number only on average over the oscillation of the fields, i.e. for kτ ≫ 1; since all modes of the glasma start in phase, it is off by tens of percent for kτ of a few (at τ = 0.4 fm, k ≲ 2 GeV)
   - the difference: in central Pb+Pb events of the example input at τ = 0.4 fm and later, dN/dy and ⟨k_T⟩ of the two agree within 4% per event and about 1% on average; at τ = 0.2 fm they differ by 6–13% (`validations/gluon_spectrum_estimator`). In the dilute limit, `0` is off by up to tens of percent at all times. `0` is the estimator of IP-Glasma 1.x; its results differ from those of 1.x through the other changes of 2.0 (see CHANGELOG.md), among them the time at which its electric term is normalized (#83)
 - **computeEccentricities**: at the final time, compute the eccentricities of the energy density (`eccentricities<id>.dat`)
 - **eccentricityCutoff** (optional, default `0.01`, only used with `computeEccentricities 1`): energy density in GeV/fm³ below which a cell is left out of the eccentricities. It also defines the columns of `eccentricities<id>.dat` that count the cells above the cutoff (the area, the averages over it and the extent along the axes, see OUTPUT.md). ε falls off exponentially at the edge of the nuclei, so these columns depend on the cutoff: in a central Pb+Pb event of the example input at τ = 0.4 fm, the area is 285, 183 and 159 fm² for cutoffs of 10⁻⁶, 0.01 and 0.1 GeV/fm³, while ε₂ and ε₃ change by less than 3·10⁻⁵ from 0 to 0.01 and 2·10⁻⁴ to 0.1. With `0`, a cell of the vacuum, where ε is floating-point rounding (about 10⁻⁹ GeV/fm³ there), counts or not by the sign of that rounding, so that these columns are dominated by the vacuum (an area of about 590 fm²) and change from run to run; the eccentricities do not notice it. The default `0.01` is well above that rounding, also in single precision on a GPU, where ε below about 0.01 GeV/fm³ can be off by tens of percent (see [Running on a GPU](#running-on-a-gpu)). IP-Glasma 1.x used `0`
 - **writeNpartList**, **writeNcollList** and **writeNgluonEstimators** (optional, default `1`): write the positions of the nucleons and whether they collided (`NpartList<id>.dat`), the binary collisions (`NcollList<id>.dat`) and the gluon-number estimators (`NgluonEstimators<id>.dat`)
 - **writeWilsonLineSnapshot** (optional, default `0`): `1` writes the initial Wilson lines of both nuclei as one binary file with a JSON header (`initialWilsonLines<id>.ipgw`) when they are built, with any `runEvolution` (not with `readInitialWilsonLines` 1 or 2)
 - **writeOutputsToHDF5**: this parameter decides whether to collect output files into an HDF5 file
   - 0: no
   - 1: yes; after each event, its `usedParameters`, `NpartList`, `NcollList` and `NpartdNdy-t*` files, the hydro files at `outputTimes` and the text $T^{\mu\nu}$ files are moved into `RESULTS_rank<rank>.h5` (the originals are deleted), and at the end of the run these are merged into `RESULTS.h5`. The other files stay on disk, and so does a per-rank file that cannot be merged. Needs `python3` with `h5py` and `numpy` (it calls `utilities/combine_events_into_hdf5.py` of the source tree, so the run can start in any directory)
 - **writeWilsonLines**: controls whether the generated Wilson lines are saved to disk. The file names (see OUTPUT.md) depend on the seed, the event, the number of events of the run and the nucleus. The initial Wilson lines are saved (with `useJIMWLK 1` only with `jimwlkSaveSnapshots 1`), and those after the JIMWLK evolution. With `useNucleus 1`, each nucleus' geometry (nucleon positions, color-charge densities and thicknesses) goes to a file `WilsonLineGeometry_<n>` next to its Wilson lines, which `readInitialWilsonLines` needs (see `writeWilsonLineGeometry`).
   - 0: do not save Wilson lines
   - 1: save in text format
   - 2: save in binary format (faster I/O, smaller file size)
 - **wilsonLinePath** (optional, default `./`, only used with `writeWilsonLines` or `readInitialWilsonLines` 1 or 2): directory used both when writing Wilson lines (`writeWilsonLines` is 1 or 2) and when reading them back in (`readInitialWilsonLines` is 1 or 2). When Wilson lines are written, the directory must already exist, otherwise the run fails at startup.
 - **writeWilsonLineGeometry** (optional, default `1`, only used with `writeWilsonLines` 1 or 2): `1` writes, next to each nucleus' Wilson-line files, a geometry file `WilsonLineGeometry_<n>` with its nucleon positions, color-charge densities and thicknesses; it is about 12% of the size of a binary Wilson-line file of the same lattice. Reading the Wilson lines back with `readInitialWilsonLines` and `useNucleus 1` needs them; runs that only produce Wilson lines for other codes, e.g. for vector-meson production, can set `0`
 - **readInitialWilsonLines**: `0` samples the color charges and builds the Wilson lines; `1` (text) or `2` (binary) instead reads the Wilson lines of both nuclei from files in `wilsonLinePath`, which an earlier run wrote with `writeWilsonLines`. The file names contain a number made from the `seed`, the number of events of the run and the event (see OUTPUT.md), so the reading run must use the same `seed`, events per rank and MPI ranks as the writing run to find the files of its events (`seed -1` is therefore rejected; `useSeedList 1` gives other random numbers with the same files); their x is the one of `readWilsonLinesX`. With `useNucleus 1` it also reads their geometry files, so the collision is treated like one of sampled nuclei: the impact parameter is sampled with the same collision criterion, and $N_\text{part}$, $N_\text{coll}$, $\langle Q_s \rangle$ and all outputs are computed as usual. The geometry files must match the run's `size`, `L`, `g`, `projectile` and `target`; `QsMuRatio` is taken from them, since the color-charge densities were built with it. A run that reads the Wilson lines with the parameters of the run that wrote them, and with a fixed impact parameter and reaction plane and `gaussianWounding 0`, reproduces that run's outputs
 - **readWilsonLinesX** (optional, default `0`, only used with `readInitialWilsonLines` 1 or 2): Bjorken $x$ in the names of the Wilson-line files to read, e.g. the final $x$ of a JIMWLK evolution or a snapshot's $x$; both nuclei are read at this $x$. `0` reads the initial Wilson lines, at x = `jimwlkInitialX` with `useJIMWLK 1`, no x with `useFluctuatingX 1`, and `projectileX`/`targetX` otherwise. With `useJIMWLK 1`, the read Wilson lines are evolved from this $x$ (which must then not be smaller than `projectileX` and `targetX`)

### JIMWLK evolution
The JIMWLK evolution starts from a fixed $x$, `jimwlkInitialX`, and evolves the projectile to `projectileX` and the target to `targetX`; it requires `useFluctuatingX 0`.

- **useJIMWLK**: with JIMWLK (1), or no JIMWLK (0)
- **jimwlkInitialX** (only used with `useJIMWLK 1`): Bjorken $x$ at the initial condition, at which $Q_s^2$ of both nuclei is read from the nuclear $Q_s$ table ($y = \ln(0.01/x)$, so it must not be larger than 0.01)
- **jimwlkSaveSnapshots** (only used with `useJIMWLK 1`): `1` also writes the Wilson lines during the evolution, at the $x$ values in `jimwlkXSnapshotList`, in the format of `writeWilsonLines` (which must be 1 or 2); the initial Wilson lines are then written too (unless they were read from file)
- **jimwlkXSnapshotList**: comma-separated $x$ values (no spaces), in any order, to save snapshots at, only used with `jimwlkSaveSnapshots 1`. Each is saved at the evolution step whose $x$ is closest to it in $\ln x$ (at most half a step away), in a file named with the requested value. A value more than half a step outside a nucleus' evolution (above its starting $x$, `jimwlkInitialX` or the `readWilsonLinesX` of read Wilson lines, or below its final $x$) is skipped with a warning. A value at the initial or final $x$ whose file name is that of the Wilson lines before or after the evolution is not saved again, since those files are written (or were read) anyway
- **jimwlkMass** (only used with `useJIMWLK 1`): Infrared regulator in GeV in the JIMWLK kernel, see (21) in [arXiv:2207.03712](https://arxiv.org/pdf/2207.03712)
- **jimwlkAlphaS** (only used with `useJIMWLK 1`): Coupling constant in the JIMWLK evolution
  - 0 (any value within $10^{-8}$ of 0): Use running coupling
- **jimwlkRunningCoupling** (optional, default `1`, only used with `useJIMWLK 1` and `jimwlkAlphaS 0`): where the running coupling enters the JIMWLK evolution, see [arXiv:1212.4825](https://arxiv.org/abs/1212.4825)
  - 1: the "square root" coupling: the kernel is multiplied by $\sqrt{\alpha_s(r)}$, with $\alpha_s(r)$ as in Eq. (22) of [arXiv:2207.03712](https://arxiv.org/pdf/2207.03712)
  - 2: the "noise" coupling of Eqs. (24)-(25) of [arXiv:1212.4825](https://arxiv.org/abs/1212.4825): the kernel has no coupling, and the noise has the correlator $\langle \eta_x \eta_y \rangle = \int \frac{d^2k}{(2\pi)^2} e^{ik\cdot(x-y)} \alpha_s(k)$, with $\alpha_s(k) = \frac{4\pi}{\beta_0 c \ln[(\mu_0/\Lambda_\mathrm{QCD})^{2/c} + (k/\Lambda_\mathrm{QCD})^{2/c}]}$ (Eq. (39) there; $\mu_0$ = `jimwlkMu0`, $\Lambda_\mathrm{QCD}$ = `jimwlkLambdaQCD`, $c$ = `jimwlkC`, $\beta_0 = (11 N_c - 2 N_f)/3$) of the lattice momentum $k^2 = (2/a)^2[\sin^2(k_x a/2) + \sin^2(k_y a/2)]$. The evolution is slower than with `1` for the same parameters; the parameters of [arXiv:2207.03712](https://arxiv.org/pdf/2207.03712) were fitted with `1`
- **jimwlkLambdaQCD** (only used with `useJIMWLK 1`): $\Lambda_\mathrm{QCD}$ in $\alpha_s(r)$ in GeV as in Eq. (22) of [arXiv:2207.03712](https://arxiv.org/pdf/2207.03712), or in $\alpha_s(k)$ with `jimwlkRunningCoupling 2`
- **jimwlkMu0** (only used with `useJIMWLK 1`): Regulator in $\alpha_s(r)$ as in Eq. (22) of [arXiv:2207.03712](https://arxiv.org/pdf/2207.03712), or in $\alpha_s(k)$ with `jimwlkRunningCoupling 2`
- **jimwlkC** (optional, default `0.2`, only used with `useJIMWLK 1`): parameter $c$ in $\alpha_s(r)$ as in Eq. (22) of [arXiv:2207.03712](https://arxiv.org/pdf/2207.03712), or in $\alpha_s(k)$ with `jimwlkRunningCoupling 2`; $N_f$ there is `nFlavors`
- **jimwlkDs** (only used with `useJIMWLK 1`): step size in JIMWLK evolution. Recommended values, for an evolution over up to about 5 units of rapidity with the IR regulator `jimwlkMass 0.4` and, with running coupling, the coupling parameters of the example input:
  - 0.003 with running coupling (the step of the example input and of arXiv:2502.05138)
  - 0.0005 with fixed coupling

  The step is of first order, and a finite step makes the evolution too fast. For the MV model with a constant color-charge density ($g^2\mu$ = 2 GeV) evolved from $x$ = 0.01, $Q_s$ comes out 1.9% too large after 4.7 units of rapidity at 0.005 with running coupling (so 1.1% at 0.003), and 0.5% after 2 units at 0.0005 with fixed coupling ($\alpha_s$ = 0.2); the error is proportional to the step and grows about linearly with the rapidity (see `validations/jimwlk_step_size`)

  The energy is more sensitive to the step than $Q_s$ and the gluon number, since it sits in the hard tail of the evolved spectrum, and its error grows on finer lattices. For the example input at 0.003, $Q_s$ and dN/dy come out within about 1% and 3% of zero step, dE/dη 0.3% too large at $a$ = 0.117 fm, 3.8% at 0.029 fm and 11% at 0.015 fm (`validations/jimwlk_step_size`, `validations/numerical_parameters`). On fine lattices, use a smaller step for dE/dη, or extrapolate it to zero step (from two steps, e.g. 2 E(0.0015) − E(0.003))

  Other setups can need much smaller steps, so check the convergence in `jimwlkDs` there, or extrapolate to zero step (the error is proportional to the step). In the setup of [arXiv:1212.4825](https://arxiv.org/pdf/1212.4825), with no IR regulator, a running coupling that freezes at $\alpha_s$ = 0.76 (0.36 in the example input) and $Q_s/\Lambda_{\rm QCD}$ = 3.7 to 30, the error per unit of step and of rapidity is about 30 times larger: after 8 units of rapidity, $Q_s$ comes out 22% too large at 0.001, 11% at 0.0005 and 5% at 0.00025

  Default parameters for the JIMWLK evolution with fluctuating proton at initial $x=0.01$ fitted to HERA vector meson production data are reported in [arXiv:2207.03712](https://arxiv.org/pdf/2207.03712)

### Posterior parameter sets
A posterior file sets physical parameters from one of its parameter sets, e.g. the samples of a Bayesian posterior, every event.

- **posteriorFile** (optional, default `none`): CSV file of the parameter sets, relative to the working directory, or `none`. Each event takes the parameters named in its columns from one set. They replace the values in the input file, with a warning at start-up, and need not be given there.
  - One line names the columns by their input keys, optionally after a `#` and each followed by its unit in brackets: `# m [GeV], BG [GeV^-2], QsMuRatio`. Every line after it is one set, with one comma-separated value per column. A column `weight`, which is not a parameter, gives the relative probability of each set for `posteriorSet -1` (e.g. the weights of weighted posterior samples); without it every set is equally likely. Blank lines and lines starting with `#` are skipped; before the names, such lines are comments, and with names after a `#` the names are on the last of them before the first set.
  - Only physical parameters can be columns: `m`, `BG`, `BGq`, `BGqVar`, `dqMin`, `omega`, `stringHotSpotPower`, `Nq`, `NqFluc`, `protonAnisotropy`, `smearingWidth`, `UVDamp`, `QsMuRatio`, `g2muGeV`, `minimumQs2ST`, `xQsFactor`, `mu0`, `c`, `LambdaQCD`, `runningCouplingQsFactor`, `sigmaNN`, `radiusWS`, `diffusenessWS`, `beta2`, `beta3`, `beta4`, `gamma`, `deltaRnp`, `deltaAnp`, `dMin`, `jimwlkMass`, `jimwlkAlphaS`, `jimwlkMu0`, `jimwlkC`, `jimwlkLambdaQCD` and `jimwlkInitialX`. The parameters of the lattice, the time steps, the collision system and the switches between models cannot.
  - A column must be a parameter that the input uses (e.g. no `BGq` with `nucleonModel gaussian`, no `smearingWidth` with `smearQs 0`), and no set may change which parameters are used (e.g. `jimwlkAlphaS` 0, the running coupling, in one set and a fixed coupling in another).
  - Every set is checked at start-up like the input values, and with the checks that combine parameters (e.g. `LambdaQCD` below `mu0`); problems are reported with the line of the set.
  - It cannot be used when reading Wilson lines (`readInitialWilsonLines` 1 or 2), since the event then comes from the files.
  - `tables/` has posterior files of the hot-spot nucleon (`nucleonModel hotspots`); [tables/README.md](tables/README.md) gives their sources and how they were made. In each, the first set (`posteriorSet 0`) is the maximum a posteriori (MAP) parametrization, with `weight` 0 so that `posteriorSet -1` never draws it, followed by the posterior samples (1000, or 999 in `posterior5020_Nq3.csv`) with `weight` 1, so events of fixed sets need no weights.
    - `posterior_jpsi_2202.01998_Nq_free.csv` and `posterior_jpsi_2202.01998_Nq_3.csv`: the fit to exclusive J/ψ production in γ+p of [arXiv:2202.01998](https://arxiv.org/abs/2202.01998), with a variable number of hot spots and with `Nq` = 3. `posterior5020_Nq3.csv`: `Nq` = 3 at $x_p = 2\times 10^{-4}$ (LHC energies), with the MAP parametrization of [arXiv:2409.19064](https://arxiv.org/abs/2409.19064); it is only kept for the configurations of the publications that used this MAP parametrization and is not recommended for new calculations, for which the newer fits below are better suited. They set `m`, `BG`, `BGq`, `smearingWidth`, `QsMuRatio`, `dqMin` and `Nq`, and `BGqVar` and `NqFluc` to 0, as in the fits, and so need `nucleonModel hotspots` and `smearQs 1`.
    - `posterior_jpsi_<arXiv>_Kfactor.csv` and `posterior_jpsi_<arXiv>_K1.csv`: the global fits to J/ψ production in γ+p and γ+Pb collisions of [arXiv:2507.14087](https://arxiv.org/abs/2507.14087) ([Zenodo record](https://doi.org/10.5281/zenodo.15880667)) and of [arXiv:2606.20362](https://arxiv.org/abs/2606.20362) ([Zenodo record](https://doi.org/10.5281/zenodo.20696856); with the γ+Pb data corrected for electromagnetic dissociation), each with a free K factor and with K = 1. The samples are drawn from the weighted samples of the MCMC chains with their weights, so they are equally likely; the MAP parametrization is a sample of the chain too. They set `m`, `BG`, `BGq`, `smearingWidth`, `QsMuRatio`, `jimwlkMass` and `jimwlkLambdaQCD`, and the parameters and settings the fits fixed (`Nq` 3, `dqMin` 0, `omega` 1, `UVDamp` 0, `BGqVar` and `NqFluc` 0, the JIMWLK running coupling, `jimwlkAlphaS` 0, with `jimwlkMu0` 0.28 and `jimwlkC` 0.2, from `jimwlkInitialX` 0.01), and need `nucleonModel hotspots`, `smearQs 1` and `useJIMWLK 1`; the fits used the square-root running coupling (`jimwlkRunningCoupling 1`). The K factor, which scales the vector meson production cross sections and is not an IP-Glasma parameter, of each set of a `Kfactor` file is in `posterior_jpsi_<arXiv>_Kfactor_K.csv`, by its `posteriorSet`. `tables/make_jpsi_posterior_tables.py` makes these files from the Zenodo records.
- **posteriorSet** (only used with a posterior file): index of the set, counted from 0 and taken modulo the number of sets; `-1` draws a random set every event, with the probabilities of the column `weight` if the file has one. The set an event used is stored as `posteriorSet` in its `usedParameters<event>.dat`, together with the values of the set. With Wilson lines written (`writeWilsonLines`), it is also in the JSON header of their geometry files `WilsonLineGeometry_<n>` (`posterior_file`, `posterior_set`, `-1` without a posterior file, and `event_id`), so stored Wilson lines can be traced back to their parameter set

## Utilities
Python scripts in `utilities/` for working with the input and output files (see [OUTPUT.md](OUTPUT.md)):
- `read_tmunu.py`: reads the $T^{\mu\nu}$ files, binary (`.ipgt`) and text (`.dat`), into numpy arrays, e.g. the energy density with `get_energy_density()`.
- `eccentricity.py`: the eccentricities $\epsilon_n$ of an energy-density grid, e.g. from `read_tmunu.py` (`eccentricity_from_tmunu_file()`).
- `read_wilson_lines.py`: reads the Wilson-line files, binary and text, into a numpy array `V[ix, iy]` of 3×3 matrices (`read_wilson_lines()`); run as a script, it prints their header and checks their unitarity.
- `input_template.py`: writes an input file from a template with some values replaced (`write_input()`), as the validation scripts do, and compares the parameters of an input file with those of a template and replacements (`cached_input_mismatch()`), with which the validation scripts reuse a cached run only if it was made with the same input.
- `combine_events_into_hdf5.py`: collects the text outputs of events into an HDF5 file. The program calls it after each event with `writeOutputsToHDF5 1`; it can also be run by hand on a results folder (`--help` lists the options).
- `fetch_IPGlasma_event_from_hdf5_database.py`: writes the hydro file (the MUSIC input) or the text $T^{\mu\nu}$ file of one event at a given proper time back out of such an HDF5 file: `fetch_IPGlasma_event_from_hdf5_database.py RESULTS.h5 <event id> <0: hydro, 1: Tmunu> <tau>`. Without the proper time it lists the available ones.
- `saveToBinaryFile.py`: an example of converting a text table of nucleon configurations into the binary format of the configuration files.
