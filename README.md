# pyrpa
pyrpa is a Python + Fortran code for model calculations on tight-binding Hamiltonians
(Wannier90, ecalj and other hopping files), from band structures to transport, magnetic
fluctuations and superconductivity. The heavy kernels are OpenMP-parallel Fortran in
`libs/libfmod.so`; everything is driven from the settings at the top of `main.py`.

## Features
- **Electronic structure**: bands, DOS, 2D/3D Fermi surfaces, spectral function $A(k,\omega)$
  (optionally with the FLEX self-energy), band filling, effective and cyclotron masses,
  dHvA frequency vs. field angle
- **Transport and optics**: Boltzmann and Kubo conductivities (electrical, thermal, Seebeck),
  weak-field Hall coefficient with band decomposition, relaxation-time models (constant, EPA,
  FLEX quasiparticles), optical conductivity, reflectivity and material colour
- **Fluctuations and superconductivity**: RPA spin/charge/pairing susceptibilities, FLEX
  self-energy, linearized and nonlinear Eliashberg equations, the symmetry-free Eliashberg
  equation (Zeeman field, FFLO), phonon-mediated pairing from EPA, SC-state spin
  susceptibility and NMR (Knight shift, $1/T_1T$)
- **Quasiclassical theory**: Eilenberger/Riccati solvers for $T_c$, penetration depth, surface
  Andreev bound states, vortices and vortex lattices
- **Other**: spin-orbit coupling, non-orthogonal MLO basis (ecalj), impurity supercells and CPA,
  the IR basis for the Matsubara axis, an AiiDA interface with provenance

## Requirements
- Fortran compiler: Intel oneAPI `ifx`, GNU `gfortran` or AMD AOCC (`aof` from 6.0, or the classic `flang`).
  Intel Classic `ifort` and LLVM/ROCm Flang are also supported.
- BLAS/LAPACK: MKL, AOCL (BLIS and FLAME) or OpenBLAS
- FFT: MKL provides its FFTW3 interface when `SL=MKL`. With other BLAS libraries,
  flang can use a standalone AOCL-FFTZ installation (`FFTZ_ROOT`, default
  `~/opt/aocl-fftz`). The fallback is the bundled pocketfft, which requires a C++17 compiler.
- Make (or CMake)
- Python 3.11 or later (tested: 3.11, 3.13, 3.14) with
  - numpy, scipy, matplotlib, scikit-image
  - sparse-ir (the IR basis, the default Matsubara grid of FLEX and Eliashberg; without it set
    `freq_grid = 'matsubara'` in `main.py`)
  - ana_cont (optional; MaxEnt analytic continuation from the library functions)
  - aiida-core (optional; only for `examples/aiida/`)
- Typst (optional; to build the manuals)

## Quick start
```bash
cd libs && make && cd ..     # compiler, BLAS/LAPACK and CPU target are detected automatically
python main.py               # runs the model and calculation mode set at the top of main.py
```
Edit the header of `main.py` to choose the model and the calculation, e.g. the band structure of
the bundled one-orbital square-lattice model:
```python
fname, ftype, brav, sw_soc = 'inputs/square.hop', 1, 0, False
option = 0            # 0 = band structure; see the CalcMode list in main.py
abc = [1., 1., 1.]    # lattice constants [Angstrom]
color_option = 0      # black bands for the single-orbital model
olist = [0]           # zero-based orbital index
fill = 0.45           # filling (electrons per spin without SOC)
tempK = 200           # temperature [K]
```

The Boltzmann mode in `main.py` computes the Hall response alongside the other transport
coefficients. In Python, pass `with_hall=True` to `calc_conductivity_Boltzmann` to get
the same output. The result includes `result['hall']`, a list of Hall results in
`hall_mesh_list` order. By default the list contains one entry for the transport mesh.
Matching meshes share the band calculation and carrier state. With `sw_tdf=True`,
the Hall response still uses direct integration. For Hall alone, use `get_hall_coe`.

## Building the Fortran kernel
`make` in `libs/` detects everything; values given on the command line take precedence.

| Variable | Meaning | Detected as |
|----------|---------|-------------|
| `FC` | compiler | the first of `ifx`, `ifort`, `aof`, `flang`, `amdflang`, `flang-new`, `gfortran` on `PATH` |
| `SL` | BLAS/LAPACK | flang prefers `AOCL` when `AOCL_ROOT` is set. Otherwise `MKLROOT` selects `MKL`, then `AOCL_ROOT` selects `AOCL`, with `OpenBLAS` as the fallback |
| `ARCH` | CPU target | `znver3` on AMD, `x86-64-v3` on Intel (portable AVX2); `znver4` / `x86-64-v4` for AVX-512 only |

Load the compiler environment first. From the repository root, choose one row.

| Toolchain | Make | CMake configuration |
|-----------|------|---------------------|
| Intel oneAPI + MKL | `make -C libs -j FC=ifx SL=MKL` | `FC=ifx cmake -S libs -B build/oneapi -DSL=MKL` |
| GNU + OpenBLAS | `make -C libs -j FC=gfortran SL=OpenBLAS` | `FC=gfortran cmake -S libs -B build/gnu -DSL=OpenBLAS` |
| AMD AOCC 6.0+ (`aof`) + AOCL | `make -C libs -j FC=aof SL=AOCL` | `FC=aof cmake -S libs -B build/aof -DSL=AOCL` |
| AMD AOCC (classic `flang`) + AOCL | `make -C libs -j FC=flang SL=AOCL` | `FC=flang cmake -S libs -B build/aocc -DSL=AOCL` |

Build the chosen CMake directory with, for example, `cmake --build build/aocc -j`.
CMake also accepts `-DCMAKE_Fortran_COMPILER=...` and `-DFC_COMPILER=...`. Use a
separate build directory per compiler. If both ROCm and AOCC are installed, set
`FC` to `aof` or to the full path of AOCC's `bin/flang`. Set `AOCL_ROOT` to the prefix containing
`lib_LP64` or `lib` (for example, the AOCL `aocc/ST` directory). Both build systems
also accept an explicit `MKLROOT`, `AOCL_ROOT` or `FFTZ_ROOT` (with `-D` for CMake).
For an AOCC build, use a NumPy/SciPy environment compatible with LLVM OpenMP,
such as the OpenBLAS wheels. Threaded Intel MKL wheels can load a second OpenMP runtime.

On a cluster whose compute nodes differ from the login node (a library built for the wrong
CPU dies with `Illegal instruction`):
```bash
make auto        # one libfmod_<target>.so per CPU type found in the scheduler (Slurm/PBS)
make dispatch    # an AVX2 and an AVX-512 library without probing the nodes
```
At import, `libs/flibs/_loader.py` loads the best library the node can run.
`cmake -S libs -B build && cmake --build build` gives the same result as `make auto`.
To build only `libs/libfmod.so`, pass a single target such as `ARCH=znver3` to Make
or `-DARCH=znver3` to CMake. The loader prefers existing CPU-specific libraries,
so rebuild those too when switching toolchains, or run `make -C libs clean` before
switching to a single library.

## Repository layout
```
pyrpa/
├── main.py              # settings (top of the file) and one run_* function per calculation mode
├── libs/
│   ├── plibs/           # calculations on the Python side (model input, symmetry, drivers)
│   ├── flibs/           # ctypes wrappers of the Fortran kernel
│   ├── plots.py         # matplotlib figures
│   ├── src/             # Fortran sources (chi, FLEX, Eliashberg, transport, Eilenberger, ...)
│   ├── makefile, CMakeLists.txt, detect_arch.sh
│   └── libfmod*.so      # built by make
├── inputs/              # small test models (square.hop, square_2orb.hop, ...)
├── UJ/                  # stored cRPA U/J parameter sets (TOML)
├── examples/aiida/      # AiiDA interface (calcfunctions / workflows)
├── tests/               # regression and physics tests
└── Doc/                 # manuals and developer notes (Typst sources)
```

## Documentation
- User manual: `Doc/manual_EN.typ` (English) and `Doc/manual_JP.typ` (Japanese). Build the PDF with
  ```bash
  typst compile Doc/manual_EN.typ
  ```
  It covers the input formats, every calculation mode (`option`), all parameters,
  typical workflows and troubleshooting.
- Developer notes: `Doc/internals_EN.typ` / `Doc/internals_JP.typ` -- code layout, the functions
  each mode calls, call graphs, a function reference, implementation details, accuracy checks
  and the change history. The function reference and the call graphs are generated from the
  sources; rerun `python Doc/gen_internals.py` after changing the code.

## Tests
Build the library first, then from the repository root:
```bash
python tests/run_all.py            # all files, with a summary table (pytest not needed)
python tests/run_all.py --runslow  # also the slow tests
pytest tests                       # if pytest is installed
```
See [tests/README.md](tests/README.md) for what each file covers.

## License
pyrpa is released under the MIT License; see [LICENSE](LICENSE).
The bundled pocketfft header (`libs/src/pocketfft_hdronly.h`) is BSD-3-Clause; see
[THIRD_PARTY_NOTICES](THIRD_PARTY_NOTICES).
The stored U/J parameter sets in [UJ/](UJ/) are taken from published cRPA calculations;
each file records its reference (`source`, `doi`), which should be cited when the set is used.
