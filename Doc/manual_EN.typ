// Document format settings
#set text(font: ("Times New Roman", "Liberation Serif"), size: 11pt)
#set page(paper: "a4", margin: (x: 2cm, y: 2cm))
#set math.equation(numbering: numbering.with("(1)"), supplement: "Eq.")
#set heading(numbering: "1.")
// External packages
#import "@preview/physica:0.9.3": *

// Supplementary material that can be skipped (implementation, accuracy checks, fine print)
#let detail(body) = block(fill: luma(246), stroke: (left: 2pt + luma(170)), inset: 8pt, width: 100%)[
  #text(size: 9.5pt)[#text(weight: "bold")[Details] #h(0.4em) #body]
]
// Important warning
#let caution(body) = block(fill: luma(235), inset: 8pt, radius: 4pt, width: 100%)[#body]

#align(center)[
  #text(size: 18pt, weight: "bold")[pyrpa Manual]
  #v(0.5em)
  #text(size: 11pt)[2026]
]

#v(1em)

#outline(depth: 2, indent: auto)

#pagebreak()

= About pyrpa

pyrpa is a Python + Fortran code that takes a tight-binding model (for example from Wannier90 or ecalj) and computes and visualizes properties ranging from the band structure through transport and magnetic fluctuations to superconductivity. It is mainly meant for post-processing first-principles calculations.

Main features:

- *Electronic structure*: bands, density of states (DOS), Fermi surfaces (2D / 3D), the spectral function $A(bold(k), omega)$, effective and cyclotron masses, dHvA frequencies, band filling
- *Transport and optics*: Boltzmann and Kubo conductivities (electrical and thermal conductivity, Seebeck coefficient, ...), the weak-field Hall coefficient (with a band decomposition), reflectivity and material color
- *Fluctuations and superconductivity*: RPA spin, charge and pairing susceptibilities, the FLEX self-energy, the linearized and nonlinear Eliashberg equations, the Eliashberg equation without symmetry assumptions (Zeeman field, FFLO), the dynamical spin susceptibility and NMR in the superconducting state
- *Quasiclassical theory*: an Eilenberger/Riccati solver for $T_c$, the penetration depth, surface Andreev bound states, vortices and vortex lattices
- *Other*: impurities and CPA, the non-orthogonal MLO basis (ecalj), the IR frequency grid, provenance-tracked runs with AiiDA

Everything is configured by editing the variables at the top of `main.py` (above the library import lines).

== How to read this manual

If you are new to pyrpa, read in this order:

+ "Quick start": from the build to a first calculation
+ the overview table at the start of "Calculation Modes", to find the `option` for what you want to compute
+ the section of that `option` and "Typical Calculation Workflows"

Boxes with a gray bar labeled *Details* hold finer points of the method and notes for special cases; they can be skipped on a first reading. The complete parameter list is in "Parameter Reference".

Internal functions, library arguments not set from `main.py`, implementation details, accuracy checks and the change history are collected in the developer notes `Doc/internals_EN.typ`.

== Quick start

+ Build the Fortran kernel (compiler, numerical library and CPU are detected automatically; see "Building the Fortran kernel").
  ```bash
  cd libs && make && cd ..
  ```
+ Set the model, the calculation mode and the conditions at the top of `main.py`. For example, the bands of the bundled one-orbital square-lattice model:
  ```python
  fname, ftype, brav, sw_soc = 'inputs/square.hop', 1, 0, False
                        # model file, format, lattice, SOC
  option = 0            # calculation mode: 0 = band plot
  abc = [1., 1., 1.]    # lattice constants [Å]
  fill = 0.45           # filling (per spin without SOC)
  tempK = 200           # temperature [K]
  ```
+ Run it. The result is shown as a figure; depending on the mode it is also written to files such as `*.png` and `*.dat`.
  ```bash
  python main.py
  ```

Then try `option = 2` (Fermi surface), `option = 7` (spin susceptibility), `option = 15` (linearized Eliashberg) and so on. The parameters each one needs are listed in its section.

== Glossary

#table(
  columns: (auto, 1fr),
  [*Term*], [*Meaning*],
  [Tight-binding model], [A one-electron Hamiltonian expressed in terms of electron hoppings $H(bold(R))$, typically built from first-principles calculations using Wannier90.],
  [RPA], [Random phase approximation: computes spin and charge susceptibilities by combining the bare (non-interacting) susceptibility $chi_0$ with the interactions $U$ and $J$.],
  [FLEX], [Fluctuation exchange approximation: computes the self-energy $Sigma$ induced by RPA fluctuations by iterating until the result converges (self-consistently).],
  [Eliashberg equation], [The gap equation for fluctuation-mediated superconductivity. The temperature where the largest eigenvalue $lambda$ of the linearized equation reaches 1 corresponds to $T_c$.],
  [Stoner factor], [The largest eigenvalue of $chi_0 U$. Reaching 1 signals a magnetic instability (divergence of the RPA).],
  [Matsubara frequency, `Nw`], [The imaginary frequencies $omega_n = (2n+1) pi T$ used in thermal Green's functions, and the number of frequency points.],
  [IR basis], [An efficient representation of the Matsubara axis using only a small number (typically 20--30) of sampling points. This is the default for FLEX and Eliashberg (`freq_grid='ir'`).],
  [MLO], [ecalj's non-orthogonal localized basis built from muffin-tin orbitals, accompanied by an overlap matrix $S$.],
)


= Requirements

== What you need

- Python 3.11 or later (the standard `tomllib` reads the `U`, `J` parameter sets)
- A Fortran compiler (ifx / ifort, aof / flang / amdflang or gfortran) and BLAS/LAPACK (MKL, AOCL or OpenBLAS)
- Python packages:
  - `numpy`, `scipy`, `matplotlib`
  - `skimage` (Fermi surfaces option=2,3, cyclotron mass option=18, dHvA option=19)
  - `sparse-ir` (the IR basis `freq_grid='ir'`, the default of FLEX and Eliashberg; 1.x, 2.x, checked with 2.1.6; without it set `freq_grid='matsubara'`)
  - `aiida-core` (optional; only for the AiiDA interface in `examples/aiida/`)

The heavy parts ($chi$, FLEX, Eliashberg, Eilenberger, CPA, ...) run in the OpenMP-parallel Fortran kernel `libs/libfmod.so`; `libs/flibs` and `libs/plibs` are the Python packages that call it.

== Building the Fortran kernel

=== On your own machine

Just run `make` in `libs`:

```bash
cd libs
make                          # everything detected automatically
make FC=gfortran SL=OpenBLAS  # choose the compiler and numerical library
make ARCH=znver4              # choose the CPU target
```

What is detected is listed below; a value given on the command line always wins.

#table(
  columns: (auto, auto, 1fr),
  [*Variable*], [*Meaning*], [*Detected as*],
  [`FC`], [compiler], [the first of `ifx`, `ifort`, `aof`, `flang`, `amdflang`, `flang-new`, `gfortran` on `PATH` (`aof` is the LLVM-based Fortran compiler of AOCC 6.0 and later)],
  [`SL`], [BLAS/LAPACK], [flang prefers AOCL if `AOCL_ROOT` is set. Otherwise check `MKLROOT`, then `AOCL_ROOT`, then use OpenBLAS],
  [`ARCH`], [CPU target], [`znver3` on AMD, `x86-64-v3` on Intel (both portable AVX2 settings). Use `znver4` / `x86-64-v4` for AVX-512 machines only],
)

=== On a cluster

The login and compute nodes may have different CPUs, so a library built for the login node's CPU can die on a compute node (SIGILL). Use `make auto` there.

#table(
  columns: (auto, 1fr),
  [*Command*], [*What it does*],
  [`make auto`], [*Recommended on clusters.* Probes the compute nodes' CPUs and builds one `libfmod_<target>.so` per kind; at run time `libs/flibs/_loader.py` loads the best one the node can run],
  [`make dispatch`], [Builds an AVX2 and an AVX-512 library without probing (AMD: `znver3` + `znver4`, Intel: `x86-64-v3` + `x86-64-v4`; override with `DISPATCH_ARCHS`)],
  [`make`], [A single library (see "On your own machine")],
)

`libs/detect_arch.sh` shows the CPUs found:

```
$ sh libs/detect_arch.sh --table
NODE         CPU                                      -march
node01       AMD EPYC 7763 64-Core Processor          znver3
node02       AMD EPYC 9654 96-Core Processor          znver4
node03       Intel(R) Xeon(R) Platinum 8480+          x86-64-v4
```

The result is cached in `libs/.arch_cache` (`--refresh` re-probes, `--local` restricts to this machine). The list can also be given directly, e.g. `make auto ARCH_LIST="znver3 znver4"`.

For MKL on AMD also export `MKL_ENABLE_INSTRUCTIONS=AVX512` (Zen 4) or `AVX2` (Zen 3); on Intel CPUs MKL chooses by itself. Set `OMP_NUM_THREADS` from the scheduler (`$SLURM_CPUS_PER_TASK`, ...) rather than hard-coding it.

#detail[
  *How the CPUs are probed.* `detect_arch.sh` asks each node in the scheduler's inventory (Slurm `sinfo`, PBS `pbsnodes`, else just this machine) what `gcc -march=native` calls its CPU, and prints the distinct targets. An unreachable node is not silently skipped: it contributes the portable default (`znver3` on AMD, `x86-64-v3` on Intel) and a warning. With `Features=znver3` / `znver4` in `slurm.conf`, the probe is a plain `sinfo` lookup without submitting jobs.

  *Intel nodes* are reported by their x86-64 level rather than their generation name (`x86-64-v4` with AVX-512 F/BW/CD/DQ/VL, `x86-64-v3` with AVX2/FMA/BMI2), so that per-generation extensions (AVX-VNNI, AMX, ...) never hand an older node a library built for a newer one. `x86-64-v3` also runs on Zen, so one library covers a mixed AMD/Intel cluster.

  *Selection at run time.* `_loader.py` reads the CPU flags and loads the highest `libfmod_*.so` whose whole set of required flags is present (falling back to `libfmod.so`). A library built for a generation name (`make ARCH=sapphirerapids`) is likewise chosen only on nodes with that generation's extensions (AMX, AVX512-BF16, ...). An old build that lacks a function the Python side calls (`lin_eliash_v2`, `get_chi0_conv_mapped`, `bz_classify`, `bz_clip`) is skipped for the next candidate; when none is left, loading stops and names the missing functions.
]

=== Building with gfortran

No special settings are needed. With MKL (`SL=MKL`) the GNU threading layer (`-lmkl_gf_lp64 -lmkl_gnu_thread -lmkl_core`) is linked. Before loading a gfortran build, `_loader.py` sets two environment variables (a value set by the user takes precedence):

- `OMP_WAIT_POLICY=PASSIVE`: gfortran builds use libgomp for OpenMP while an MKL numpy uses libiomp5; two OpenMP runtimes in one process keep their idle threads spinning and fight over the cores, which can be tens of times slower. ifx/ifort builds share numpy's libiomp5 and are not affected.
- `GFORTRAN_UNBUFFERED_PRECONNECTED=y`: libgfortran holds Fortran output back until exit when stdout is not a terminal; this makes the FLEX iteration log appear as it runs (the AiiDA interface judges convergence from it).

=== Building with CMake

`libs/CMakeLists.txt` performs the same detection and produces the same artefacts (for those who prefer CMake or need IDE integration):

```bash
cmake -S libs -B build && cmake --build build -j     # = make auto
cmake -S libs -B build -DARCH=znver4                 # = make ARCH=znver4 (single libfmod.so)
cmake -S libs -B build/gnu -DFC_COMPILER=gfortran -DSL=MKL -DARCH_LIST="znver3;znver4"
FC=aof cmake -S libs -B build/aof -DSL=AOCL          # AOCC 6.0+; FC=flang for AOCC's classic flang
cmake --build build/aof -j
```

#detail[
  Every variable is auto-detected when empty (`FC_COMPILER` from `PATH`, `SL` from `MKLROOT`/`AOCL_ROOT`, the target list from `detect_arch.sh`). Each build tree keeps its own library and copies the selected build into `libs/` for `_loader.py`. Use a separate build directory for each compiler.
]


= Input Files

== File Format Selection (`ftype`)

The format of the input Hamiltonian file is specified by the `ftype` variable. Assign the file name or directory path (without extension) as a string to `fname`.

#table(
  columns: (auto, 1fr),
  [*ftype*], [*File format*],
  [0], [Directory `{fname}/` containing `ham_r.txt`, `irvec.txt`, and `ndegen.txt`],
  [1], [The file given by `fname` (custom format; give the full name including its extension, e.g. `.input`, `.hop`)],
  [2], [`{fname}_hr.dat` file (Wannier90 default hopping file). *This is the standard choice when interfacing with first-principles codes.*],
  [3], [Text format of ecalj's (non-orthogonal) MLO basis, holding $H(R)$ and the overlap $S(R)$],
  [4], [Directory `{fname}/` containing `HamRsMLO` and `HamiltonianPMTInfo` (binary output of ecalj `job_mlo`). Same non-orthogonal MLO basis as ftype=3; the overlap $S(R)$ is read alongside $H(R)$. For ftype=3,4 every orbital is scaled to unit norm on reading (the bands are unchanged)],
  [Other], [`Hopping.dat` file (ecalj hopping file)],
)

For `ftype=2`, the orbital indices in each Wannier90 row select $H_(m n)(R)$ directly;
the degeneracy weight is divided out. The model's Fourier convention is
$H(k) = sum_R H(R) exp(-2 pi i k dot R)$.

#detail[
  MLO normalization: $H(R), S(R) -> D^(-1\/2) (dot) D^(-1\/2)$ with $D = "diag" S(R=0)$. ecalj's MLOs are not normalized; for Cu $S_(a a)(0) = 0.016$ for s and $0.565$ for d. Without the normalization U would effectively act as $U \/ S_(a a)(0)^2$, so U and J are taken as local interactions on these normalized orbitals (the same convention holds for FLEX, Eliashberg and the AiiDA interface).
]

*Example for Wannier90 users:*

```python
fname = 'inputs/Sr2RuO4'   # path without the _hr.dat suffix
ftype = 2
```

== Spin-Orbit Coupling (`sw_soc`)

Setting `sw_soc = True` enables spin-orbit coupling (SOC). The Hamiltonian must then include the spin degrees of freedom (twice the orbital dimension).

- Supported: FLEX (option=14) and the linearized Eliashberg equation (option=15), also with the IR basis and the MLO basis.
- Not supported: the nonlinear Eliashberg equation (option=23) and the SC-state $chi$ (option=12, 13).
- By default all up orbitals precede all down orbitals. Use `slist` to specify each orbital’s spin ($plus.minus 1$) for another ordering. When `invs` is omitted, the nth up orbital pairs with the nth down orbital. Set `invs` to the 1-based partner indices when the pair order differs.

= Bravais Lattice Setting (`brav`)

The `brav` variable specifies the type of Bravais lattice. This is used for computing reciprocal lattice vectors and auto-generating symmetry lines. Settings compatible with Quantum ESPRESSO (QE) and Wannier90 outputs are provided.

#table(
  columns: (auto, 1fr),
  [*brav*], [*Lattice type (corresponding code)*],
  [0], [Simple lattice (simple cubic / tetragonal / orthorhombic)],
  [1], [Face-centered cubic (QE default, equivalent to ibrav=2)],
  [2], [Body-centered cubic (QE default, equivalent to ibrav=3)],
  [3], [Hexagonal],
  [4], [Trigonal (QE ibrav=5)],
  [5], [Base-centered],
  [6], [Face-centered cubic (conventional orientation)],
  [7], [Body-centered cubic (conventional orientation)],
  [Other], [Monoclinic],
)

= Calculation Modes (`option`)

The calculation is chosen by the integer variable `option`; a `CalcMode` name also works (e.g. `option = CalcMode.LIN_ELIASHBERG`).

#table(
  columns: (auto, 1fr, auto),
  table.header([*option*], [*Calculation*], [*Main related parameters*]),
  table.cell(colspan: 3)[_Electronic structure_],
  [0], [band plot], [`k_sets`, `color_option`],
  [1], [density of states (DOS)], [`Emin`, `Emax`, `delta`],
  [2, 3], [2D / 3D Fermi surface], [`kz`, `kscale`, `color_option`],
  [4], [spectral function $A(bold(k), omega)$ (optionally with the FLEX $Sigma$)], [`sw_self`],
  [17], [band filling (electron- or hole-like)], [`fill`],
  [18, 19, 20], [cyclotron mass, dHvA frequencies, effective mass], [`RotMat`, `avec`],
  [21, 22], [impurity supercell / CPA spectra], [`imp_*` (21), `x_cpa`, `VB_shift` (22)],
  table.cell(colspan: 3)[_Transport and optics_],
  [5], [Boltzmann conductivities and the Hall coefficient], [`tau_mode`, `tau_const`],
  [6], [Kubo optical conductivity, reflectivity, material color], [`delta`, `Emax`],
  table.cell(colspan: 3)[_Fluctuations (RPA)_],
  [7, 8, 9], [spin susceptibility (symmetry line / one point / $bold(q)$ map)], [`U`, `J`, `at_point`, `Ecut`],
  [10, 11], [pairing susceptibility (symmetry line / $bold(q)$ map)], [`Ecut`],
  table.cell(colspan: 3)[_FLEX and superconductivity_],
  [14], [FLEX self-energy], [`U`, `J`, `Nw` / `freq_grid`],
  [15], [linearized Eliashberg equation ($lambda$ and the gap)], [`gap_sym`, `sw_self`],
  [16], [gap-function post-processing], [],
  [23], [nonlinear Eliashberg equation (the gap below $T_c$)], [`sw_check_only`],
  [12, 13], [spin susceptibility in the SC state], [`delta0`, `gap_sym`],
  [27], [NMR in the SC state (Knight shift, $1\/T_1 T$)], [`nmr_*`],
  [29], [superconducting state with impurities (real-space BdG)], [`imp_*`, `bdg_*`],
  table.cell(colspan: 3)[_Quasiclassical Eilenberger_],
  [24, 25, 26], [homogeneous / surface / vortex and vortex lattice], [`eil_*`],
)


== option=0: Band Plot (`BAND`)

Calculates and plots the electronic band dispersion $E_n(bold(k))$ along a symmetry line in the Brillouin zone.

You can specify the path manually with `k_sets` and `xlabel`; if omitted, it is generated automatically from `brav`.

== option=1: Density of States (`DOS`)

Computes the density of states (how many electronic states exist at each energy) and plots both the total DOS and the orbital-projected partial DOS.

$ "DOS"(omega) = - 1/pi sum_(bold(k), n) "Im" G^0_n (bold(k), omega + i delta) $

Adjust the energy window with `Emin` and `Emax`, and the curve smoothness (broadening) with `delta`. The partial DOS is drawn per `olist` group: stacked filled areas with `color_option=0`, lines with `color_option=1` (2 and 3 are rejected).

== option=2: 2D Fermi Surface (`FERMI_2D`)

Draws the Fermi surface in the $k_x$-$k_y$ plane at a specified $k_z$ slice (default: $k_z = 0$, adjustable via `kz`).

The chemical potential $mu$ is determined from the electron count `fill` (or `mu0`), and the equal-energy contours $E_n(bold(k)) = mu$ are extracted using `skimage`'s `find_contours`. Set `RotMat` to rotate the Fermi surface if needed.

== option=3: 3D Fermi Surface (`FERMI_3D`)

Renders the three-dimensional Fermi surface as a polygon mesh using the Marching Cubes algorithm. Use `kscale` to adjust the display scale along each axis.

By default (`kscale=1`), the Fermi surface is folded cleanly into the first Brillouin zone (BZ).

#detail[
The isosurface is extracted on the parallelepiped $k_("frac") in [-1\/2, 1\/2]^3$, i.e. on the *primitive cell* of the reciprocal lattice. For a primitive lattice that cell is the first Brillouin zone (the Wigner-Seitz cell drawn as the BZ frame), but for a centred (body/face/base) or skewed lattice it is not, and the Fermi surface would stick out of the zone. At `kscale=1` (the default) the part of the sheet outside the zone is therefore translated by a reciprocal lattice vector and cut at the zone faces, folding it back into the first BZ (the translates of the parallelepiped tile $bold(k)$-space, so no area is duplicated or lost). With `kscale` set to anything else you are deliberately looking at another $bold(k)$-window, and the sheet is left where the sampling put it. Sorting the triangles into inside, on a face and outside, and cutting them at the faces, is done by an OpenMP-parallel Fortran kernel (`libs/src/fbz.f90`).
]

With `color_option=ColorMode.GAP` (3), the surface is colored by $"Re"[phi(bold(k))]$, the pairing form factor used in Eilenberger calculations (`gap_sym`/`delta0`, or `eil_gap_orbital`/`eil_gap_file` if set). This lets you quickly inspect the gap sign changes, nodes, and anisotropy over the full 3D Wannier Fermi surface rather than a single $k_z$ cut.

== option=4: Spectral Function (`SPECTRUM`)

Computes the electronic spectral function $A(bold(k), omega)$ along the symmetry line and plots it as a color map ($S = 1$ in an orthogonal basis):

$ A(bold(k), omega) = -1/pi "Im" "Tr" [S(bold(k)) G(bold(k), omega + i delta)] $

Besides plotting the broadened non-interacting bands, setting `sw_self=True` reads the FLEX self-energy saved in `self_en_wannier.npz` (from `option=14`), interpolates it onto the $bold(k)$ path, and continues it to the real axis with Padé approximants to show correlation-induced band shifts and broadening. A $Sigma$ solved on the IR basis is continued from its sampled values (`sigma_ir`; see "Frequency grid" under `option=14`).

== option=5: Boltzmann Transport (`CONDUCTIVITY_BT`)

Calculates transport coefficients from the Boltzmann equation in the relaxation-time approximation. The relaxation-time model is chosen with `tau_mode` (constant $tau$ by default).

Thermoelectric quantities:
- Electrical conductivity tensor $sigma_(i j)$ (unit: S/m)
- Thermal conductivity tensor $kappa_(i j)$ (unit: W/m/K)
- Seebeck coefficient tensor $S_(i j)$ (unit: V/K)
- Power factor $sigma S^2$ (unit: $upright(W \/ m \/K^2)$)
- Peltier coefficient, Lorenz number

#detail[
The inverses in $S = -sigma^(-1) dots$ and the like are taken on the conducting directions only. A strictly two-dimensional model, or $N_z = 1$ (only $k_z = 0$, where $v_z = 0$), has $sigma_(z z) = 0$; the in-plane $S$, Peltier coefficient, $kappa$ and Lorenz number are still obtained, and the components along a non-conducting direction are reported as 0 (with a note).
]

=== Weak-field Hall response

The same mode also reports the $B$-linear Hall response. The Hall kernel is evaluated for *all three field directions* and resolved by band,

$ S_(a b)^((g)) = 1/2 sum_(bold(k),n) w_bold(k) tau^2 (-partial f \/ partial epsilon) epsilon_(g u v) [v_a (M^(-1))_(b u) v_v - (a <-> b)] $

#detail[
and the Hall coefficient follows from the full tensors,

$ rho^((1)) = -sigma^(-1) sigma^((1)) sigma^(-1), quad R_H^((g)) = rho^((1))_(b a) \/ B quad (a,b,g " cyclic"). $

Using $sigma_(x y)\/(sigma_(x x) sigma_(y y))$ instead would assume $sigma$ is diagonal in $x y z$, which is false for any cell whose axes are not mutually orthogonal — a monoclinic cell has $sigma_(x y) eq.not 0$ already at $B=0$. If $sigma$ is singular (a strictly two-dimensional band has $sigma_(z z)=0$), the in-plane $2 times 2$ block is used for the field direction normal to it, and the other two directions are reported as undefined.
]

Output quantities:
- Hall coefficient $R_H$ for $bold(B) parallel x, y, z$ (unit: $upright(m^3 \/ C)$)
- Hall carrier density $n_H = 1\/(e |R_H|)$ (unit: $upright(c m^(-3))$), labelled `electron` or `hole` from $"sign"(R_H)$
- Hall mobility $mu_H = R_H sigma_(a a)$ (unit: $upright(c m^2 \/ V s)$) and $omega_c tau$ per tesla
- $sigma^((1))_(x y)\/B$ (unit: $upright(S \/ m T)$)
- The field range over which the weak-field expansion assumed by this mode ($omega_c tau < 0.1$) remains valid

#block(fill: luma(240), inset: 8pt, radius: 4pt, width: 100%)[
  $n_H = 1\/(e|R_H|)$ equals the true carrier density *only for a single closed Fermi-surface sheet*. In a multi-band metal it is a two-fluid average, $R_H = (p mu_h^2 - n mu_e^2)\/(e(p mu_h + n mu_e)^2)$, which can diverge or change sign near compensation. Compare it against the Luttinger volumes printed alongside (below) before reading it as a density.
]

=== $bold(k)$-mesh convergence

$sigma^((1))$ carries one more $bold(k)$-derivative than $sigma$ (through $M^(-1)$) and its integrand changes sign around the Fermi surface, so it converges far more slowly: on an under-converged mesh $R_H$ can come out with the *wrong sign*. Setting `hall_mesh_list` runs the whole calculation on a sequence of meshes and prints a convergence table, flagging a sign flip or a change above 5% between the two finest meshes. On the $(N_x, N_y, N_z)$ mesh (the only mesh used when `hall_mesh_list` is not set), the conductivities and the Hall coefficient share the bands, velocities and relaxation times, so the eigenvalues are computed once.

#detail[
Two diagnostics are printed per mesh:
- $N_"eff"$ — the participation ratio of the $-partial f\/partial epsilon$ weights, i.e. the effective number of states carrying the Fermi window. Everything is an average over $N_"eff"$ states, so this sets the noise floor; a warning is issued below $10^3$.
- The cancellation ratio $|sum| \/ sum |dot|$ of the Hall integrand. Where this is small the total is a tiny residue of large opposing contributions (near compensation), and the sign may still be mesh-dependent; a warning is issued below $10^(-2)$.
]

=== Band-resolved decomposition

$sigma$ and $sigma^((1))$ are both plain band sums, so each Fermi-surface sheet is also reported separately: its Luttinger-volume carrier density (the volume of each closed pocket, computed here), its $sigma_(x x)$, its own $R_H$ and $n_H$, and its mobility. Comparing a sheet's own $n_H$ against its Luttinger volume shows whether it behaves as one simple closed pocket; the gap between the total $n_H$ and $n_e\/n_h$ is then the compensation the experiment is actually seeing.

== option=6: Linear Response Transport (`CONDUCTIVITY_PT`)

Calculates electrical conductivity and related quantities based on the Kubo formula (linear response theory). The parameter `delta` corresponds to an effective relaxation time $tau approx hbar / delta$.

The optical conductivity $sigma(omega)$ is further post-processed into (diagonal components $x x, y y, z z$):

- the dielectric function $epsilon(omega) = 1 + i sigma(omega) \/ (epsilon_0 omega)$,
- the plasma frequency (unscreened, from the $f$-sum rule, and screened, from $"Re" epsilon_(x x) = 0$),
- the normal-incidence reflectivity $R(omega) = |(N - 1) \/ (N + 1)|^2$ with the complex refractive index $N = sqrt(epsilon)$,
- the perceived metallic colour: $R(omega)$ folded with the CIE 1931 2° standard observer under illuminant D65 gives the XYZ tristimulus values, converted to sRGB (hex, 8-bit RGB, chromaticity $x y$, luminance $Y$). This is the standard route for first-principles metal colours (Prandini _et al._, npj Comput. Mater. *5*, 129 (2019)); the `poly` entry uses the directional average of $R$, i.e. the polycrystalline colour.

A non-metal reflects almost nothing ($R approx 0.04$ for $n approx 1.5$) and its specular colour is nearly neutral, so its colour is carried by the light that travelled *through* the material. From the absorption coefficient $alpha = 2 omega kappa \/ (ℏ c)$ two further routes are reported:

- the *transmission colour* of a slab of thickness $d$, $T = (1-R)^2 e^(-alpha d) \/ (1 - R^2 e^(-2 alpha d))$ (both surfaces, incoherent multiple reflections; it reduces to $T = (1-R)\/(1+R)$ for $alpha = 0$). Note that this colour is *not* an intrinsic material property: it depends on $d$.
- the *body colour* of a powder or pigment, from the Kubelka--Munk two-flux diffuse reflectance $R_infinity = 1 + K\/S - sqrt((K\/S)^2 + 2 K\/S)$ with $K\/S = alpha l$, where the effective scattering length $l$ is the single free parameter (it absorbs the convention factor between $alpha$ and the Kubelka--Munk $K$, and the particle size).

A colour computed from the absorptance $A = 1 - R - T$ is also printed, but since $A$ is the complement of what leaves the sample it is reported as its *negative* (`hex_neg`, i.e. $1 - "rgb"$ in encoded sRGB). The two lengths are set by the parameters `color_thick` ($d$) and `color_scatt` ($l$). A metal is opaque, so its $T$ and $R_infinity$ colours come out black -- correctly so, and they are then dropped from the figure's swatches automatically.

Outputs are `optical.dat` ($sigma$, $epsilon$, $R$, $alpha$, $T$, $R_infinity$ spectra, with the colours recorded in the header), `dielectric.pdf/png` and `reflectivity.pdf/png` (with colour swatches). Set `Emax` above 3.3 eV so that the visible window 380--780 nm (1.59--3.26 eV) is covered; a warning is printed otherwise.

#detail[
On accuracy: a metal's colour is dominated by the smooth Drude response, so moderate errors barely move the hue, whereas a non-metal's hue *is* the position of the absorption edge. An error in the model band gap translates directly into a hue shift, and excitonic effects and phonon-assisted indirect transitions are absent from this Kubo-bubble calculation; the `delta` broadening also blurs the edge. Check convergence, and the model itself, before quoting these colours.
]

== option=7: Spin Susceptibility Spectrum (`CHIS_SPECTRUM`)

Calculates the RPA spin susceptibility

$ chi_s (bold(q), omega) = frac(chi^0 (bold(q), omega), 1 - S chi^0 (bold(q), omega)) $

along the symmetry line and plots the imaginary part as a paramagnon spectrum. The interaction matrix $S$ is generated from the on-site parameters `U` and `J`. Results are written to `chis_spec.png`.

== option=8: Spin Susceptibility at a $bold(q)$ Point (`CHIS_QPOINT`)

Calculates and plots the frequency dependence $chi_s (bold(q), omega)$ at the wave vector $bold(q)$ specified by `at_point`.

== option=9: $bold(q)$-Space Spin Susceptibility Map (`CHIS_QMAP`)

Plots the spatial distribution of $chi_s (bold(q), omega_0)$ in the $k_x$-$k_y$ plane at the energy $omega_0$ specified by `Ecut`. Useful for visualizing nesting vectors. Output: `chi0map.png` and `chismap.png`, both showing the absolute real part (`sw_omega=False`, default) or imaginary part (`sw_omega=True`).

== option=10: Pairing Susceptibility Spectrum (`PHI_SPECTRUM`)

Calculates the pairing susceptibility $phi(bold(q), omega)$ along the symmetry line and plots it (`phi_spec.png`).

== option=11: $bold(q)$-Space Pairing Susceptibility Map (`PHI_QMAP`)

Plots the $bold(q)$-space distribution of the pairing susceptibility at the energy specified by `Ecut` (`phimap.png`). Use `sw_omega` to switch between real and Matsubara frequency.

== option=12: SC-State Spin Susceptibility Spectrum (`CHIS_SPECTRUM_SC`)

Assumes a non-zero gap function $Delta(bold(k))$ and constructs the irreducible susceptibility in the superconducting state, which includes the anomalous bubble $F(bold(k))$:

$ chi_0^"SC" = chi^"GG" plus.minus chi^"FF" $

The dynamic spin susceptibility $chi_s^"SC" = chi_0^"SC" \/ (1 - S chi_0^"SC")$ is then obtained by RPA and plotted along the symmetry line. The initial gap symmetry is set by `gap_sym` (negative values for triplet). Output: `chis_sc_spec.png`.

The initial gap amplitude `delta0` is either one float for all bands or a list of per-band amplitudes and signs (see `delta0` under "Energy Range and Broadening").

For MLO input, the BdG problem uses the particle and hole overlap $S(k)$, with
$H(k)-mu S(k)$ in the normal block. As in the orthogonal implementation, this
assumes a spin-independent time-reversal-symmetric normal state. Model band gaps
are transformed using the overlap metric; NMR Fermi-surface gap scales use the
symmetrically orthogonalized gap. Per-band gap amplitudes are projected using
the generalized band eigenvectors, including for complex orbitals.

== option=13: SC-State Spin Susceptibility at a $bold(q)$ Point (`CHIS_QPOINT_SC`)

Same SC framework as option=12, but evaluates $chi_s^"SC"(bold(q), omega)$ at the single $bold(q)$ specified by `at_point`. `delta0` is specified the same way as in option=12.

This mode additionally produces:

- The BdG (Bogoliubov–de Gennes) band dispersion along $bold(k) = (0,0,0) arrow.r (0,0.5,0)$ (`BdG_band.png`)
- The orbital-traced $chi_s^"SC"(omega)$ (`chisq.png`, `chis_sc.dat`)
- The orbital-resolved $chi_s^"SC"(omega)$ (`chisq_orb.png`, `chis_scorb.dat`)

== option=14: FLEX Self-Energy (`FLEX`)

Computes the interaction-induced electronic self-energy $Sigma(bold(k), i omega_n)$ in the FLEX approximation, iterating until the solution converges self-consistently.

Once saved to disk, the resulting $Sigma$ can be fed into the linearized and nonlinear Eliashberg equations (`option=15, 23`), the spectral function (`option=4`), and transport (`tau_mode='flex'`).

*Main parameters to set first*

- `U`, `J` (or `Umat`, `Jmat` when `orb_dep=True`): strength of the on-site interactions
- `freq_grid`: how frequencies are represented. The default is the efficient IR basis (`'ir'`), where the number of points is chosen automatically; set `'matsubara'` to use `Nw` uniform Matsubara frequencies (see "Frequency grid" below).
- `sw_out_self=True`: saves $Sigma$ to files for later use:
  - `self_en.npz`: $Sigma$ with frequencies `iw` and temperature (read by `sw_from_file` in `option=15, 23`)
  - `self_en_wannier.npz`: Wannier real-space format (read by `option=4` and `tau_mode='flex'`)
  - `sigma.bin`: binary seed file for continuation runs (uniform grid only)
- `sw_in_self=True`: loads a previous `sigma.bin` as the starting guess (see "Continuation runs" below)
- `m_diis_num`: history length for DIIS convergence acceleration (default 5)
- `sw_rescale_flex=True`: prevents divergence if the Stoner factor reaches 1 during early iterations
- `sw_chi0_tail` (default `True`): reduces truncation error of $chi_0$ on the uniform grid

#caution[
  If `[FLEX] WARNING: Stoner factor >= 1 at the final iteration` is printed, the normal state is magnetically unstable at that temperature and interaction, and the resulting $Sigma$ is not a physical solution. Raise `tempK` or lower `U` and rerun.
]

*Choosing `Nw` on the uniform grid:* On a uniform Matsubara grid, the energy window is $omega_c = (2 N_w - 1) pi T$, which shrinks as temperature drops. Choose `Nw` large enough that $omega_c$ comfortably exceeds both the bandwidth and `U` at your lowest temperature. Because low temperatures require large `Nw` and heavy memory usage, the default IR basis (`freq_grid='ir'`) is usually recommended.

*Non-orthogonal MLO basis (`ftype=3, 4`):* Uses $G^(-1) = (i omega + mu) S - H - Sigma$ and counts particles via $"tr"(S G)$ (see "Input Files" for `U`, `J` normalization). The Eliashberg equations and spectral function follow the same convention. Self-energy files do not store $S$, so always reload them with the same model. Note that `tau_mode='flex'` transport is orthogonal-basis only.

#detail[
  Chemical-potential searches include the thermal tails outside the band edges. At exactly empty or full filling no finite chemical potential exists at positive temperature; the returned finite endpoint represents the numerically saturated Fermi function.
]

=== Continuation runs (U and temperature annealing)

When a case converges poorly, start from the `sigma.bin` of an easier case (smaller U or higher temperature); `sw_in_self=True` reads the previous `sigma.bin`. `sigma.bin` is for the uniform Matsubara grid only, so use it with `freq_grid='matsubara'`.

- *U annealing*: set `sigma_in_scale` to about $(U_"new"\/U_"old")^2$ ($Sigma prop U^2$ at weak coupling).
- *Temperature annealing*: for small cooling steps ($T_"new"\/T_"old" gt.eq 0.8$ or so), reading it as it is suffices.
- *A different `Nw`*: `sigma.bin` is regridded onto the current `Nw` automatically before it is read (a notice is printed).

A `sigma.bin` with a different orbital count or $bold(k)$-point count cannot be used and stops the run with an error.

#detail[
  Reading a `sigma.bin` that differs only in temperature amounts to a seed whose frequency axis is compressed by $T_"old"\/T_"new"$. The compression approximately mimics the growth of $Sigma$ on cooling, which is why it works as an annealing seed. The automatic regridding for a different `Nw` reproduces the same compression, so the behaviour is the same whether or not `Nw` changes.
]

=== Accuracy and implementation approximations

#detail[
  - *`sw_rescale_flex`* multiplies $chi_0(bold(q), i nu_n)$ uniformly at all momenta and frequencies by $(1 - 10^(-4))\/S$ ($S = max_bold(q) "eig"[chi_0(bold(q), 0) hat(S)]$). It only carries the early iterations; normally the $Sigma$ feedback brings the Stoner factor below 1 at convergence, the rescaling is then inactive and the converged solution is the unbiased FLEX fixed point. If it is still active at convergence the warning above is printed.
  - *Static subtraction*: each iteration subtracts the Hermitian part of $Sigma(bold(k), i omega_0)$ so that the static band shift is absorbed into the chemical potential and the Fermi surface stays stable. This is not an exact Hartree--Fock subtraction, so the resulting $Sigma$ does not give absolute band shifts.
  - *Matsubara convolutions* are circular FFT convolutions of length $2 N_w$ with an $O(1\/N_w)$ truncation error, which changes with temperature in a scan at fixed `Nw`.
  - *`sw_chi0_tail`* splits $chi_0 = "conv"[G] - "conv"[G_0] + chi_0^"ref"$: the slowly decaying reference (the $G_0$ bubble) is done exactly in imaginary time and only the fast-decaying remainder ($G - G_0 tilde 1\/omega^2$) goes through the FFT. The truncation error of $chi_0$ improves from $O(1\/N_w)$ to $O(1\/N_w^2)$. The $chi_0$ stage costs about 3 times more and is worthwhile from $N_w gt.eq 64$ (at very small $N_w$ it can be worse). It applies to the non-SOC paths (option=14, 15, 23) and the MLO basis, and the improvement propagates to $chi_s$, $chi_c$, $V_sigma$ and $V_Delta$. It is ignored on the IR grid, which has no truncation error.
  - The tail error of the $Sigma$ convolution itself is mainly a frequency-independent constant (a static shift) absorbed by the static subtraction and the chemical potential; that of the Eliashberg kernel only enters the uniform ($s$-wave) component of the gap and cancels by symmetry for sign-changing gaps. Neither has a separate correction.
]

=== Frequency grid: uniform Matsubara and the IR basis (`freq_grid`)

By default (`freq_grid='ir'`) the frequency axis is represented not by $N_w$ uniform Matsubara frequencies but by a few sampling points of the IR (intermediate representation) basis; `freq_grid='matsubara'` selects the uniform Matsubara frequencies. All of option=14, 15, 16, 23 support it (with and without SOC, and `sw_nosym`); sparse-ir is required.

```python
freq_grid = 'ir'
ir_wmax = None     # spectral cutoff [eV]; None: 2 x max|e_k - mu|
ir_eps = 1.0e-8    # basis accuracy; about 1e-14 for Padé continuation
```

- *Number of points*: fixed by the basis, typically 20--30 (it grows only logarithmically with $Lambda = omega_"max"\/T$ and `ir_eps`). `Nw` and `sw_chi0_tail` are not used.
- *Memory and time*: the large arrays ($G$, $Sigma$, $chi$, ...) scale with the number of frequencies, so they shrink by a factor of `Nw` / (number of IR points). For example, the peak memory of a two-orbital FLEX ($64 times 64$, $T = 0.01$ eV) was 3.9 GB with `Nw=2048` and 0.18 GB on the IR grid (22 points). Run times drop by a factor of several tens.
- *Accuracy*: agrees closely with the $N_w -> infinity$ limit of the uniform grid ($10^(-5)$ or better for $mu$ and the Stoner factor, about $10^(-7)$ for the linearized Eliashberg $lambda$).
- *Limitations*: `sigma.bin` (`sw_in_self`, and the `sigma.bin` part of `sw_out_self`) is uniform-grid only; use `freq_grid='matsubara'` for continuation runs.
- *Continuation to the real axis*: for Padé use `ir_eps=1e-14` or so (only a few more points).

#detail[
  - *Default `ir_wmax`*: the RPA $chi_0$ needs about the bandwidth, but FLEX needs about twice that because $Sigma$ spreads spectral weight beyond the band.
  - *Files*: `self_en.npz` stores $Sigma$ on the sampling points with their frequencies (`iw`) and is refused on a different grid (`sw_from_file`, option=16). `self_en_wannier.npz` keeps the format of the first 64 uniform $omega_n = (2n+1) pi T$ and is evaluated from the IR basis. Gaps (`gap.npy`, `gap_wannier.npz`) are stored on the sampling points, with the frequencies recorded in `gap_iw.npy` and in `iw` of `gap_wannier.npz`; extrapolations $omega_n -> 0$ use them.
  - *Input to Padé*: Padé is ill-conditioned, so IR values re-evaluated on uniform $omega_n$ carry the smooth truncation error of the basis into spurious real-axis structure (negative spectra, lost peaks). Padé is therefore taken from the values on the sampling points themselves (all of them): `Gpade.dat` of option=16; `self_en_wannier.npz` also stores the sampling-point values `sigma_ir`, `iw_ir`, and option=4 with `sw_self` and `tau_mode='flex'` use them. The accuracy is set by `ir_eps`. Quantities on the Matsubara axis ($mu$, $lambda$, the gap, $chi$) are not affected.
]


== option=15: Linearized Eliashberg Equation (`LIN_ELIASHBERG`)

Solves the linearized Eliashberg equation as an eigenvalue problem using the effective pairing interaction from RPA or FLEX. The largest eigenvalue $lambda$ and the corresponding gap function $Delta(bold(k), i omega_n)$ are obtained. The eigenproblem is solved with the Arnoldi method. The superconducting transition temperature $T_c$ corresponds to $lambda = 1$.

- `sw_self=False`: no self-energy corrections (pure RPA)
- `sw_self=True`: uses the FLEX self-energy (FLEX is solved on the spot)
- `sw_from_file=True` (with `sw_self=True`): loads the self-energy from `self_en.npz` written by option=14 without re-running FLEX (rejected when the frequency grid or the temperature differ)
- `gap_sym`: sets the initial symmetry of the gap function (see below)
- *With SOC* (`sw_soc=True`) the sign of `gap_sym` sets the inversion parity of the gap (positive: even, negative: odd) (see the details below)
- The solver writes one file per orbital pair (`gap_11.dat`, `gap_12.dat`, …). With `sw_out_self=True` it also saves `gap.npy`, `gap_iw.npy` and `gap_wannier.npz`. If this run solves FLEX it also saves the corresponding self-energy in `self_en.npz`.

#detail[
  With SOC `gap_sym` does not fix the spin structure: spin singlet and triplet mix inside a parity sector once SOC is present. Such a sector also holds the opposite-spin, odd-frequency partner of the state you asked for, so the solver returns the branch whose spin character matches `gap_sym` instead of the largest eigenvalue of the sector; this keeps $lambda$ continuous as the SOC strength goes to zero. Without SOC singlet and triplet are exact sectors and are projected out directly.
]

=== Linearized Eliashberg without symmetry assumptions (`sw_nosym`)

With `sw_nosym=True`, option=15 solves the gap equation on the full Brillouin zone without assuming time-reversal or inversion symmetry (bare $G$, RPA), for situations that break them, such as a Zeeman field or pairs of finite momentum (FFLO). A spinless model (`sw_soc=False`) is spin-doubled automatically. There is no singlet/triplet projection, so the mixing caused by the field is kept. `gap_sym` sets the seed and the solution to follow: at every $bold(Q)$ the largest $lambda$ whose gap has more than 1/4 of its weight in the even-frequency singlet (`gap_sym` $>= 0$) or triplet (negative) part; `gap_sym=-10` takes the largest $lambda$ of any character. The FLEX self-energy is not supported (with `sw_self` the bare $G$ is still used).

- `zeeman_h` (3 components, eV): Zeeman field $H_Z = bold(h) dot bold(sigma)$ ($g mu_B B\/2$ absorbed). The chemical potential is re-solved at the same `fill`.
- `fflo_q` (list of integer triples): the pair momenta $bold(Q) = (i_(Q x)\/N_x, i_(Q y)\/N_y, i_(Q z)\/N_z)$, e.g. `[[q, 0, 0] for q in range(5)]` scans along $k_x$. $chi_0$ and $V_Delta$ are computed once and reused for every $bold(Q)$; $lambda(bold(Q))$ goes to `lambda_Q.dat`, the gap at the largest $lambda$ to `gap_nosym.npz` and `gap_nosym.dat`. The units are those of the primitive reciprocal lattice: in a body-centred cell (`brav=2`) the tetragonal [100] direction is `[n,n,-n]` and [110] is `[0,n,-n]`.
- `lambda_Q.dat` lists the real part of $lambda$, its imaginary part, the residual $|A Delta - lambda Delta|$ and the weights of the gap at the lowest frequency (singlet even-, singlet odd-, triplet even-, triplet odd-frequency). A finite imaginary part means that two solutions have merged: the real part is then no transition criterion and the gap is not a single state. If the residual is large, raise `nosym_arnoldi_m`.
- `gap_nosym_Q_<iQx>_<iQy>_<iQz>.npz`: the gap of every $bold(Q)$ as $Delta(bold(R))$ about the pair centre $bold(k)+bold(Q)\/2$. Give the name without extension as `eil_gap_file` to use it as the form factor of the Eilenberger modes (`delta0` still multiplies it band by band, so set `None`). Without SOC it holds only the even-frequency singlet part; the even-frequency triplet part along the field is `gap_triplet`.
- `gap_nosym_shape.dat`, `gap_nosym_fs.dat`, `gap_nosym_fs.npz` (no SOC, orthogonal basis): the form factor $phi(bold(k)_F)$ on the zero-field Fermi surface compared with $bold(Q)=0$ (the first $bold(Q)$ if absent). `gap_nosym_shape.dat` holds the overlap, the triplet/singlet ratio, and the mean and rms on each band.
- `nosym_arnoldi_m` (integer, default 60): dimension of the Krylov space; a small $lambda$ may need about 60 or more for $10^(-6)$ accuracy.

== option=16: Gap Function Post-Processing (`GAP_FUNCTION`)

Reads the gap function from `gap.npy` (produced by option=15) and computes:

- The anomalous Green's function $F(bold(k), i omega_n)$
- Analytic continuation to the real-frequency axis via Padé approximation (with `freq_grid='ir'` from the sampling points; `ir_eps=1e-14` or so is recommended, see "Frequency grid" under option=14)

Option 16 checks the saved k-mesh, SOC setting, array shape and Matsubara frequencies. For legacy `gap.npy` files it checks the shape and frequencies and reports that the original mesh dimensions and SOC setting are unknown.

== option=17: Band Filling (`BAND_FILLING`)

A quick diagnostic on the band occupations. For each band it prints the fraction of the $bold(k)$-mesh lying above and below $mu$: the unoccupied fraction is the hole-like side of that band, the occupied fraction the electron-like side, so the pair says at a glance whether a sheet sits near the bottom or the top of its band. The occupied fractions sum to the electron count per unit cell, which is the consistency check against `fill`. Both fractions are Luttinger volumes normalized per unit cell per spin rather than per $upright(c m^3)$: a band with no Fermi surface reads 1 (one electron per cell) or 0, and a band with a pocket reads that pocket's $V_"occ"\/V_"BZ"$ on the corresponding side. `fs_carrier_density`, used by option=5, reports the same volumes multiplied by $g_s\/V_"uc"$; this normalization is the one that pairs with `fill`, the $upright(c m^(-3))$ one is what an experimental carrier concentration is compared against.

== option=18: Cyclotron Mass (`CYCLOTRON_MASS`)

Computes the cyclotron mass via the Onsager relation $m^*_c = (hbar^2 \/ 2 pi)(partial S \/ partial E)$, where $S$ is the Fermi surface cross section. The field direction is set here by the rotation matrix `RotMat` (the run prints the implied $hat(B)$ and its $theta$, $phi$), unlike option=19, which scans `theta`/`phi` directly.

- Phase 1: Scan $S(k_z)$ across $k_z in [0, 0.5]$ (reduced coordinates) with `meshkz=20` points
- Phase 2: Refine extremal $k_z$, compute $partial S \/ partial E$ via central finite difference, and report $m^*_c$ in units of $m_e$

Internally uses skimage's `find_contours` and `marching_cubes`.

== option=19: dHvA Frequency vs Angle (`DHVA`)

Computes the geometric dHvA frequencies from extremal closed Fermi-surface cross sections using the Onsager relation $F = (hbar \/ (2 pi e)) A_"ext"$. Here $A_"ext"$ is an extremal area on a plane perpendicular to the magnetic field. `theta` is the polar angle measured from the Cartesian $z$ axis of the frame in which `avec` is given, and `phi` is the azimuth in the $x y$ plane; with the usual setting $c parallel z$, $theta=0$ therefore means $B parallel c$. The standard `main.py` path uses `phi=0` and samples `theta=0`–$90$ degrees at 40 equally spaced points.

The routine represents the Fermi surface in Cartesian reciprocal space and scans planes normal to the requested physical field direction. It identifies all closed contours on each plane, follows them as the plane is displaced, and retains the minimum and maximum cross sections of every continuous orbit branch. Reciprocal-zone copies are merged. This makes the calculation applicable to non-cubic cells and to tilted fields; `avec` must therefore contain the physical primitive lattice vectors in angstroms. The reported areas are in $angstrom^(-2)$ and frequencies are in tesla.

The result is saved as `dhva_band.png`, with frequency in tesla plotted against `theta`. The terminal also reports the Fermi-surface bands, scan window, number of orbit branches, and number of retained extremal orbits. This option calculates frequencies only: it does not calculate oscillation amplitudes, Dingle factors, Zeeman splitting, or cyclotron masses (use option=18 for the latter).

Open contours and contours whose area changes when the slice window is enlarged are discarded, because they do not define a closed dHvA orbit. A warning about discarded contour pieces is therefore not itself an error, but frequencies should be regarded as converged only after increasing the in-plane mesh `Nx`, the number of displacement planes `meshkz`, and the interpolation grid `grid_mesh` (default 120). This is especially important near $B parallel a b$, near a Lifshitz transition, or for very small pockets.

Compare the computed frequencies with those of the same kind of band calculation. DFT bands lack electron correlation, so they generally do not match experimental frequencies; reproducing the experiment requires a Wannier model built on a correlated band structure (QSGW, LDA+DMFT) or empirical band shifts.

== option=20: Electron Mass (`ELECTRON_MASS`)

Computes $m^* = hbar^2 (partial^2 E \/ partial bold(k)^2)^(-1)$ along the symmetry line (in units of $m_e$).

== option=21: Spectrum with Impurities (`SPECTRUM_IMPURITY`)

Diagonalizes the Hamiltonian of a periodic supercell carrying on-site impurity potentials and unfolds the spectral function $A(bold(k), omega)$ onto the $bold(k)$ of the original cell.

- `imp_cell` (3 components): supercell size per axis; it must exceed twice the hopping range (a matrix of dimension $N_"cell" times N_"orb"$ is diagonalized).
- `imp_sites` (`None` or list of integers): impurity sites in the supercell (0-based, `gen_rlist` order); `None` places them at random with concentration `imp_conc` (at least one).
- `imp_conc`, `imp_seed`: concentration and random seed of the random placement (`None`: a different placement every run).
- `imp_V` (number or $N_"orb" times N_"orb"$ matrix, eV): on-site impurity potential (a number multiplies the unit matrix).

For MLO input, both $H(R)$ and $S(R)$ are folded into the supercell and the generalized
eigenproblem is solved. Unfolding uses symmetric Löwdin orthogonalization of the
supercell overlap; orbital-resolved weights therefore refer to those orthogonalized
orbitals. `imp_V` is a local matrix perturbation of $H$, not of $S$.

== option=22: CPA Spectrum (`SIGMA_CPA`)

Solves the Coherent Potential Approximation (CPA) self-consistency for an alloy and outputs the real-frequency spectral function (`cpa_spectrum.png`). With `sw_out_self=True` it also solves the Matsubara self-energy and writes it as a FLEX seed (`sigma.bin`, `self_en.npz`); these replace the FLEX files of the working directory, so they are not written otherwise. The concentration and the on-site level shift are passed as fixed values (`x_cpa=0.5`, `VB_shift=1.0` eV) in the `calc_cpa` call of `main.py`; edit that line to change them.

`x_cpa` is the concentration of the shifted species. For MLO input the CPA medium
uses $(z+mu) S(k)-H(k)-Sigma(z)$ and the spectrum uses $-"Im" "tr"(S G) \/ pi$.
The non-orthogonal CPA iteration runs in Fortran, as the orthogonal one does.

== option=23: Nonlinear Eliashberg Equation (`NONLIN_ELIASHBERG`)

Solves the fully nonlinear (self-consistent) SC FLEX-Eliashberg loop. Unlike the linearized solver, $Delta$ is allowed to grow to a finite amplitude below $T_c$, and the SC Dyson equations are iterated together with the FLEX self-energy and anomalous bubble.

The initial gap is now generated automatically inside the solver — there is no need to run option=15 beforehand to produce a `gap.npy` file.

1. The linearized Eliashberg equation is first solved internally to obtain the Stoner factor $S$ and the largest eigenvalue $lambda_"eliash"$.
   - If $S >= 1$ (SDW/CDW instability), the routine stops before entering the nonlinear loop.
   - If $lambda_"eliash" < 1$ ($T >= T_c$, no SC instability), the routine also stops.
   - If `sw_check_only=True`, the routine stops here and only reports $S$ and $lambda_"eliash"$ — useful for quickly scanning temperature to bracket $T_c$ without running the expensive nonlinear loop.
2. The symmetry-correct shape from this linear eigenvector is kept, and its amplitude is rescaled to the BCS weak-coupling value $Delta_0 = 1.764 k_upright(B) T_c$ before entering the nonlinear loop.
#detail[
  Each iteration: $Delta_"new" = T \/ N_k sum V_Delta dot F$ → amplitude-direction Newton (secant) acceleration + DIIS shape mixing (falls back to linear mixing pp=0.3 when bypassed) → update $Sigma$ (`sw_self=True`; static part subtracted, mixed with `pp`) → $G, F$ from the Nambu Dyson equation $G = [G_0^(-1) + Delta G_0^dagger Delta^dagger]^(-1)$, $F = -G_0 Delta G^dagger$ → recompute $V_sigma, V_Delta$ from $chi^"GG", chi^"FF"$ (skipped when $V$ is kept fixed).
]

- `sw_self=True`: include FLEX self-energy via the $Sigma$-dressed Green's function
- `sw_from_file=True`: read the self-energy from `self_en.npz` written by option=14
- `sw_out_self=True`: writes the gap to `gap.npy`, `gap_wannier.npz` and, with `sw_self=True`, the SC-state $Sigma$ to `self_en_sc.npz`, `self_en_sc_wannier.npz`
- A diverging iteration (non-finite $Delta$) stops with an error and writes no gap; reaching `itemax` without convergence prints a warning
- Works on the IR basis (`freq_grid='ir'`)

== Quasiclassical Eilenberger Modes (option=24,25,26)

Options 24–26 solve the *quasiclassical Eilenberger equations* of superconductivity — the energy-integrated Gor'kov equations valid when the gap and disorder vary slowly on the scale of the Fermi wavelength ($Delta, T_c, hbar/tau << E_F$). This is the natural framework for $T_c$, the density of states, surface Andreev bound states, and the vortex/vortex-lattice state. The coupling `eil_coupling` is the dimensionless $lambda$ and the gap shape is set by `gap_sym`.

#detail[
  The unknowns are the quasiclassical propagators $g(bold(k)_F, bold(r), omega_n)$ (normal) and $f$ (anomalous), parametrized by a single *Riccati amplitude* $a$ ($f = 2a\/(1+a a^*)$, $g = (1-a a^*)\/(1+a a^*)$), which is integrated along straight Fermi-velocity trajectories with numerically stable Fortran kernels (scalar: `riccati_chords` / `riccati_chords_bc`, and `surface_chords` at a surface; the $2 times 2$ spin version for the d-vector: `matrix_riccati_chords`, and `spin_project`, which also sums the frequencies and projects on the spin channels). The homogeneous $g, f$ and gap equation of option=24 are solved in Fortran as well (`uniform_gf`, `uniform_gap`). The pairing is separable, $Delta(bold(k)_F, bold(r)) = Delta(bold(r)) phi(bold(k)_F)$, with the form factor $phi$ fixed by `gap_sym` and normalized to $⟨ |phi|^2 ⟩_"FS" = 1$.
]

The Fermi surface is shared by all three modes via `eil_fs_kind`: `None` is an isotropic cylinder (analytic angular average), `'iso'`/`'ellipse'`/`'tb'` are model FSs built from `eil_fs_params`, and `'wannier'` builds the real FS and Fermi velocities from the loaded Wannier band (the gap symmetry / multiband structure then comes from `gap_sym`, `delta0`, or `eil_gap_orbital`). The temperature is the global `tempK`/`temp`, and the gap symmetry is the global `gap_sym` (the model-FS routines map the integer index to its continuum harmonic, with $2$ ($s^plus.minus$) $-> s$).

=== option=24: Homogeneous Eilenberger (`EILENBERGER`)

The bulk (spatially uniform) solver. With all `eil_*` sub-mode flags off it self-consistently solves the gap $Delta(T)$ and reports $T_c$; `eil_find_tc=True` brackets $T_c$ by bisection. The sub-mode flags (mutually exclusive) select:

- `eil_imp_sweep=True`: sweep the non-magnetic impurity rate $Gamma$ (`eil_imp_list`) and write $T_c(Gamma)$ to `eilenberger_tc.dat` — the Abrikosov–Gor'kov pair-breaking curve (no suppression for an isotropic $s$-wave by Anderson's theorem; strong suppression for sign-changing gaps). `eil_imp_c` interpolates Born ($-> infinity$) to unitary ($-> 0$) scattering.
- `eil_pauli=True`: Zeeman (Maki) Pauli-limiting sweep — the singlet gap $Delta(h)$, the first-order spinodal/Chandrasekhar–Clogston transition, and the Zeeman-split DOS.
- `eil_fflo=True`: Fulde–Ferrell (FF) state with a uniform pair momentum $bold(Q)$ for the given gap structure (`eil_gap_file`, `eil_gap_orbital`, or `gap_sym`/`delta0`), from the Eilenberger equation with $omega_n arrow.r omega_n + i(h + planck.reduce bold(v)_F dot bold(Q)\/2)$. For every temperature `eil_fflo.dat` gets the upper field of the uniform state (first-order transition included), the field range where FF is lower in energy than the uniform state, and $bold(Q)$ (fields converted with $g=2$).
  - `eil_fflo_tc`: zero-field $T_c$ [K], the only pairing scale needed, so the experimental value can be used. `None`: from `eil_coupling` and `eil_wc`.
  - `eil_fflo_dirs`: Cartesian directions of $bold(Q)$ to compare. `eil_fflo_trange`, `eil_fflo_nt`: range of $T\/T_c$ and number of points.
  - `eil_fflo_vscale`: Fermi-velocity renormalization $m_"band"\/m^*$ (a number or a list over the bands); it also rescales the DOS.
  - The Fermi surface is that of the Wannier model by default. For a 3D model, and always in a body-centred cell, set `eil_fs_nkz` above 1 (about 12 or more).
  - `eil_fflo_orbital=True`: $B_"c2"(T)$ from the linearized equation with orbital depairing as well, written to `eil_fflo_orbital.dat`. `eil_fflo_dirs` are then the field directions and the modulation is $bold(Q) parallel bold(B)$. The columns are the orbital limit $B_"orb"$, $B_"c2"$ for $bold(Q)=0$ and for the best $bold(Q)$, and the Landau-level weights. The absolute Fermi velocity matters, so give the real lattice constants [Å] in `abc`.
    - The Maki parameter $alpha_M = sqrt(2) B_"orb"(0)\/B_P$ ($B_P = Delta_0\/(sqrt(2) g mu_B\/2)$, $Delta_0 = 1.764 k_B T_c$) follows from the Fermi velocities. `eil_fflo_maki` (a number or a list) imposes values through a common factor on the velocities. `eil_fflo_g` is the $g$ factor, `eil_fflo_nll` the number of Landau levels.
    - Only second-order transitions are covered. A first-order one, possible at large $alpha_M$, is not: compare with `eil_fflo_orbital=False`. FF and LO are degenerate at $B_"c2"$.
  - Impurities are not included, nor is orbital depairing with `eil_fflo_orbital=False`, and $phi(bold(k)_F)$ is kept fixed for all $h$, $bold(Q)$ and $T$. Only a single $bold(Q)$ is treated; LO and other states can lower the energy further, so the FF region is a lower bound of the FFLO region (within purely paramagnetic depairing).
- `eil_spin=True`: the spin-resolved ($2 times 2$) Zeeman response, contrasting a singlet/parallel d-vector ($bold(d) parallel bold(h)$, Pauli-limited) with a perpendicular d-vector ($bold(d) perp bold(h)$, Zeeman-immune).
- `eil_lambda=True`: the superfluid density $rho_s(T)$ and penetration depth $lambda(T)$ (exponentially flat for a full gap, linear-in-$T$ for a nodal gap) → `penetration_depth.dat`.
- `eil_fs=True`: the same on a Fermi surface with Fermi velocities (the model FS of `eil_fs_kind`, the Wannier-band FS for `'wannier'`, `'ellipse'` for `None`), giving the anisotropic $lambda_(x x), lambda_(y y)$ → `fs_penetration.dat`.
- `eil_free_energy=True`: the condensation free energy $(Omega_s - Omega_n)\/N_0$ vs $T$ (coupling-constant integration) → `free_energy.dat`.

=== option=25: Surface Andreev Bound States (`EILENBERGER_SURFACE`)

Solves the self-consistent gap profile $Delta(x)$ near a specular surface by Riccati integration along reflected trajectories, and (with `eil_ldos=True`) the surface LDOS. The surface orientation is `eil_surf_beta` (for $d$-wave, $0 = [100]$ has no bound state; $pi\/4 = [110]$ produces the zero-energy Andreev bound state, the ZEBS, from the sign change felt on reflection). A Zeeman field `eil_zeeman` splits the ZEBS into $plus.minus h$. With `eil_surf_dvector=True` it instead solves the self-consistent triplet *d-vector texture* at the surface (a dominant + a subdominant component via the spin-matrix Riccati, coupling ratio `eil_dvec_subratio`).

For the surface and vortex modes using `eil_fs_kind='wannier'`, a specified `mu0` fixes
the chemical potential used to construct the Fermi surface; otherwise it is calculated
from `fill`.

=== option=26: Vortex and Vortex Lattice (`EILENBERGER_VORTEX`)

The inhomogeneous solver around a magnetic vortex. `eil_field` $= B\/H_(c 2)$ selects the geometry: `0` is an isolated vortex in a large circular cell (radius `eil_vort_lxi` in units of $xi$, grid `eil_vort_ngrid`); `>0` is a circular-cell vortex lattice with the Doppler shift. It writes the gap profile $Delta(rho)$ and (with `eil_ldos`) the zero-energy core LDOS (the Caroli–de Gennes–Matricon bound state; the Volovik $sqrt(B)$ DOS in the lattice). A Zeeman field `eil_zeeman` spin-splits the core states. Sub-modes:

- `eil_vort_current=True`: the circulating supercurrent $j_phi(rho)$ → `vortex_current.dat`.
- `eil_vort_field=True` / `eil_vort_maxwell=True`: the self-consistent finite-$kappa$ magnetic field $B(rho)$ / vector potential $bold(A)(bold(r))$ (Maxwell back-reaction; uses `eil_kappa`).
- `eil_vort_lattice_sc=True` with `eil_field_list`: the *true periodic* magnetic-Bloch vortex lattice (formulation A, extreme type-II): a complex order parameter $Psi(bold(r))$ with a real node at every core and the full Abrikosov supercurrent phase, swept over $B\/H_(c 2)$ to give $⟨ N(0) ⟩ (B)$ ($d$-wave $tilde sqrt(B)$ Volovik). `eil_lattice` is `'square'` or `'triangular'`, `eil_nvortex` sets the flux quanta per cell, finite `eil_kappa` adds London screening (and `eil_vort_scA=True` makes $bold(A)$ fully self-consistent from the quasiclassical current $bold(j)_s = ⟨ bold(v)_F "Im" g ⟩$, the `je` `A_renew` scheme).
- `eil_vort_dvector=True`: the self-consistent triplet d-vector vortex/lattice texture (dominant winding + core-localized subdominant; spin-matrix Riccati).
- `eil_gap_orbital` / `eil_gap_file`: an orbital-basis gap projected onto the FS bands as the form factor (see "Eilenberger Parameters").


== option=27: NMR in the SC State (`NMR_SC`)

Computes the two standard NMR observables in the superconducting state from the same BdG spin susceptibility used by option=12,13: the Knight shift and the spin-lattice relaxation rate,

$ K(T) prop chi'_s (bold(q)=0, omega -> 0), quad 1\/(T_1 T) prop ⟨ |A(bold(q))|^2 chi''_s (bold(q), omega_0) ⟩_bold(q) \/ omega_0 . $

Both are also evaluated in the *normal* state at the same temperature, $bold(k)$-mesh, $bold(q)$-mesh and broadening, and it is the ratios that carry the physics: $K_s\/K_n$ is the Yosida function for a singlet gap, and $(1\/T_1T)_s\/(1\/T_1T)_n$ shows the Hebel--Slichter peak of a full gap or the power law of a nodal one ($T^3$ for line nodes). Treat the raw `K_sc`, `K_n`, `(1/T1T)` columns of `nmr_sc.dat` as diagnostics and quote the ratios.

#detail[
  In the ratio the material prefactors ($gamma_n$, the hyperfine scale, $g$) cancel and so does most of the mesh error, so the ratios converge far faster than either side alone. The normal-state reference is computed with the normal-state bubble, which is the exact $Delta -> 0$ limit of the SC one and 4x cheaper.
]

The gap is either the `gap_sym`/`delta0` form factor (the same one option=12,13 build) or, with `nmr_gap_file`, a self-consistent RPA/FLEX/Eliashberg gap exported by option=15/23. Whichever it is, it is read as $Delta(0)$: at each temperature only its *amplitude* is rescaled by the BCS interpolation $Delta(T) = Delta(0) tanh(1.74 sqrt(T_c\/T - 1))$, the shape being held fixed. $T_c$ defaults to the weak-coupling estimate $max |Delta|_"FS" \/ 1.764$ taken from the maximum *on the Fermi surface* — the zone-wide maximum can be many times larger when the form factor has little weight on the sheets that carry states, which would put the whole sweep at the wrong reduced temperature — and can be overridden with `nmr_tc`.

The sweep covers `nmr_nt` temperatures over `nmr_trange` (in units of $T_c$) and writes `nmr_sc.dat` and `nmr_sc.png`.

#detail[
  Before it starts, the run prints the spin channel in use, $Delta(0)$ and $T_c$, a scale check on the $bold(k)$-mesh/broadening hierarchy (the broadening must satisfy $delta gt.tilde v_F d k$), a cost estimate (the total scales as $N_T N_q N_k$), and — with `nmr_qconv=True` — the change in the $bold(q)$-sum between `nmr_qsize` and half that mesh.
]

== option=29: Superconducting State with Impurities (`BDG_IMPURITY`)

Solves the real-space BdG equations (BCS mean field) on the impurity supercell of `option=21`: gap suppression around impurities, local density of states, impurity levels and the reduction of $T_c$.

$ Delta_(i j) = -V_(i j) angle.l c_(j arrow.b) c_(i arrow.t) angle.r, quad H_"BdG" = mat(H - mu, Delta; Delta^dagger, -(H - mu)^*) $

$i, j$ label sites and orbitals. Every $Delta_(i j)$ on a pair with an attraction is an independent unknown, so other symmetries can be admixed around an impurity. $mu$ is adjusted to the filling `fill` in the same iteration (fixed if `mu0` is set).

*Settings*

- `imp_cell`, `imp_sites`, `imp_conc`, `imp_seed`, `imp_V`: supercell and impurities (shared with `option=21`).
- `bdg_V`: on-site attraction [eV] (positive: attraction); a number acts within each orbital, an $N_"orb" times N_"orb"$ matrix also between orbitals. `None` keeps the gap fixed in the `gap_sym` / `delta0` form, without self-consistency.
- `bdg_Vbond`, `bdg_bonds`: attraction [eV] on bonds and the bonds themselves (lattice vectors, the opposite ones are added). $d$ and $p$ waves need nearest neighbours, $s plus.minus$ (`gap_sym=2`) needs `[[1,1,0],[1,-1,0]]`.
- `gap_sym`, `delta0`: initial (or fixed) gap.
- `bdg_temps`: list of temperatures [K], solved from the lowest up and stopped at the normal state. `None`: `tempK`.
- `bdg_gap_file`, `bdg_gap_max`: Eliashberg gap (no extension) used instead of `gap_sym`, and its maximum on the Fermi surface [eV].
- `bdg_eps`, `bdg_itemax`: convergence (gap on all bonds, and the filling) and iteration limit.
- `bdg_ewin`, `bdg_eta`: energy window $plus.minus$`bdg_ewin` and broadening [eV] of the spectra; `None`: 6 and 0.1 times the gap.

*Output* (maps and spectra at the lowest temperature)

- `bdg_temp.dat`: mean and smallest gap, $mu$ and filling against temperature.
- `bdg_gap.dat`: gap, filling, LDOS at $E=0$ and the gap on each bond, per site. "Gap" is the component of the initial symmetry, normalized to $|Delta_(i j)|$ of the strongest pair (nearest-neighbour $d$ wave: $Delta$ in $Delta(bold(k)) = 2 Delta (cos k_x - cos k_y)$).
- `bdg_dos.dat`, `bdg_levels.dat`: density of states, and the low-energy levels with the number of sites they cover and their weight on the impurities.
- `bdg_impurity.npz`, `bdg_impurity.png`, `bdg_spectrum.png`: all data, figure, unfolded spectral function.

#detail[
The matrix dimension is $2 N_"cell" N_"orb"$ and the time grows with its cube. Results depend on the size unless the level spacing of the supercell (about $2 pi planck.reduce v_F$ over its length) is well below the gap: check by changing `imp_cell`. $H$ must be spin independent (no SOC, field or magnetic impurity) in an orthogonal basis (`ftype` 0-2). There is no average over random placements: repeat with other `imp_seed`.
]

= Color Plot Settings (`color_option`)

For option=0, 2, and 3, each point on the band or Fermi surface can be colored according to a physical quantity. A value the mode cannot draw (e.g. `color_option=3` with `option=2`) stops the run with an error.

#table(
  columns: (auto, 1fr),
  [*color_option*], [*Meaning*],
  [0], [No color (black)],
  [1], [Orbital weights specified by `olist` are mapped to RGB (red/green/blue)],
  [2], [Group velocity magnitude $|bold(v)(bold(k))|$ is shown as a color gradient],
  [3], [(option=3, `FERMI_3D`, only) the Eilenberger pairing gap $"Re"[phi(bold(k))]$ — from `gap_sym`/`delta0`, or the Nagai–Nakamura projection of `eil_gap_orbital`/`eil_gap_file` if set],
)

For `color_option=1`, specify orbital indices in `olist` as `[R component, G component, B component]`. To assign multiple orbitals to the same color, use a nested list. Example:

```python
olist = [[0, 3], [1, 4], [2, 5]]
# Orbitals 0 and 3 → Red, orbitals 1 and 4 → Green, orbitals 2 and 5 → Blue
```

= Parameter Reference

This section explains all parameters in the upper part of `main.py`, including their physical meaning.

== Basic Settings

- `fname` (string): Path to the input file or directory, as `ftype` requires (ftype=1: the file name including its extension, ftype=2: the name without `_hr.dat`, ftype=0, 4: a directory).

- `ftype` (integer): Input Hamiltonian file format (see "Input Files").

- `brav` (integer): Bravais lattice type (see "Bravais Lattice Setting").

- `sw_soc` (bool): Switch to enable spin-orbit coupling.

- `inv_tol` (float, default $3 times 10^(-2)$): Relative residual below which the inversion operator is accepted as a symmetry of $H(bold(R))$ (option=15,16,23, which reconstruct $Delta(-bold(k))$ from $Delta(bold(k))$ with it). Fitted first-principles models carry a few percent of error, so the default is deliberately loose; raise it if a fitted model is rejected, and check the printed residual before trusting a run that needed a large value.

== Mesh Settings

- `Nx, Ny, Nz` (integer): Number of $bold(k)$-point mesh divisions in the first Brillouin zone along $x$, $y$, $z$. Used for 3D $bold(k)$-space integrations and FFT-based convolutions (FLEX, Eliashberg, chi). For 2D systems, set `Nz=1`. Powers of 2 (32, 64, ...) are preferred for FFT efficiency. Memory consumption scales as $tilde.equiv N_x N_y N_z dot N_w dot N_"orb"^2$.

- `Nw` (integer): Number of Matsubara frequencies for FLEX/Eliashberg/SC-chi calculations (option=12,13,14,15,16,23; not used with `freq_grid='ir'`), or number of real-frequency points for DOS/spectral function calculations (option=1,4, etc.). Matsubara frequencies are $omega_n = (2n+1) pi T$ for $n = 0, 1, \ldots, N_w - 1$. Lower temperatures require larger $N_w$ (typical: 256–1024; see option=14 for how to choose it).

- `kmesh` (integer): Number of $bold(k)$ points along the symmetry line for band and spectral function plots. Larger values yield smoother plots (200–500 is typical).

== Lattice Constants

- `abc` (list, unit: Å): Lattice constants $a, b, c$. Used for computing group velocities $v = 1/ hbar (partial E)/(partial bold(k))$ and the physical length scale of symmetry paths. For Wannier90, use values consistent with the WIN/WOUT files.

- `alpha_beta_gamma` (list, unit: degrees): Lattice angles $alpha, beta, gamma$. For orthorhombic and cubic systems, set to `[90., 90., 90.]`.

== Temperature and Chemical Potential

- `tempK` (float, unit: K): Temperature in Kelvin. Converted internally to $T = k_B$ `tempK` (in eV).

- `temp` (float, unit: eV): Directly specifies $k_B T$ in eV. If both `tempK` and `temp` are defined, `temp` takes precedence.

- `fill` (float): Band filling. The chemical potential $mu$ is determined self-consistently from $sum_(bold(k), n) f(epsilon_n (bold(k)) - mu) = N_k dot f"ill"$. Allowed range is 0 to `no` (the number of orbitals in the Hamiltonian); `fill = no` corresponds to full filling. The mapping to the physical electron count per unit cell depends on the Hamiltonian convention:
  - Without SOC (`sw_soc=False`): the spin degree of freedom is not included explicitly, so `fill` represents the electron occupation per spin. For example, a 3-orbital model is full-filled at `fill = 3` (6 electrons including both spins) and half-filled at `fill = 1.5`.
  - With SOC (`sw_soc=True`): the Hamiltonian already includes spin (`no = 2 N_"orb"`), so `fill` directly equals the total electron count per unit cell. A 3-orbital SOC model (`no = 6`) is full-filled at `fill = 6` and half-filled at `fill = 3`.

- `mu0` (float, unit: eV): If defined, this value is used directly as the chemical potential, bypassing the self-consistent calculation from `fill`.

== Energy Range and Broadening

- `Emin, Emax` (float, unit: eV): Lower and upper bounds of the energy range for DOS and spectral function calculations.

- `delta` (float, unit: eV): Broadening width used to smooth spectra and DOS plots (a good starting range is `0.01`–`0.05` eV). Larger values wash out sharp peaks, while overly small values leave spiky numerical noise.
  #detail[Mathematically, this adds a small imaginary part $i delta$ to the Green's function, turning Dirac delta peaks into Lorentzians of finite width $delta$.]

- `Ecut` (float, unit: eV): Fixed energy $omega_0$ for $bold(q)$-space susceptibility maps (option=9,11). Set near zero to probe the Fermi surface region.

- `delta0` (float, or a list of length `Norb`, unit: eV): Amplitude of the initial gap function for SC-chi calculations (option=12,13,27). Physically corresponds to the SC gap size (typical: $10^(-3)$–$10^(-2)$ eV ≈ 1–10 meV).
  - As a float: a single internally-generated gap shape (common to all bands) is scaled to this maximum amplitude. Setting it to 0 reduces to the normal-state calculation.
  - As a list (e.g. `delta0=[0.,0.2,0.3,-0.1,0.]`): enables multi-gap mode, where each band's amplitude and sign are set independently — use this to represent sign-changing gaps such as $s^plus.minus$.

== Transport Parameters

Parameters controlling relaxation times and $bold(k)$-mesh convergence in Boltzmann (`option=5`) and linear-response (`option=6`) transport calculations.

- *`tau_mode`* (str, default `'const'`): Selects the relaxation-time model $tau$ for `option=5`.
  #table(
    columns: (auto, 1fr),
    [*Value*], [*Model*],
    [`'const'`], [Constant `tau_const` ($bold(k)$- and band-independent).],
    [`'epa'`], [$tau(bold(k))$ from electron–phonon averaged coupling (Samsonidze–Kozinsky EPA; requires `epa_file`). Meaningful for $R_H(T)$ and sheet-dependent mobilities.],
    [`'e2'`], [Fermi-liquid scattering $1\/tau prop (epsilon - mu)^2 + (pi k_B T)^2$, normalized to `tau_const` at the Fermi level.],
    [`'dos'`], [Scattering rate proportional to final-state DOS: $tau(epsilon) = tau_"const" D(mu)\/D(epsilon)$.],
    [`'flex'`], [Quasiparticle lifetime from a FLEX self-energy (`self_en_wannier.npz` saved at the same temperature with `sw_out_self=True`). Uses the FLEX $mu$ and ignores `fill` and `tau_const`.],
  )
  A summary is printed with the Fermi-surface average $⟨ tau ⟩$, its range over the Fermi window, and $⟨ tau^2 ⟩ \/ ⟨ tau ⟩^2$ (which equals 1 for constant $tau$ and measures how much $tau(bold(k))$ shifts $R_H$).
  #detail[
    In `'flex'` mode, $Sigma(bold(k), i omega_n)$ is Padé-continued on the FLEX $bold(k)$-mesh, multilinearly interpolated onto the transport mesh, and projected onto bands. Quasiparticle energies $epsilon^* = Z(xi + "Re" Sigma^R(0))$, velocities $Z v$, and lifetimes $tau^* = hbar\/(2 Z Gamma)$ with $Gamma = -"Im" Sigma^R(epsilon^*)$ are used (bubble approximation; no current-vertex correction).
  ]

- *`tau_const`* (float, unit: fs): Constant relaxation time $tau$ for `tau_mode='const'` (and Fermi-level $tau$ for `'e2'`, `'dos'`; typical metals: 1–100 fs). Unused in `'epa'` and `'flex'`. Because $R_H$ carries $tau^2\/tau^2$, it is independent of a constant $tau$.

- *`epa_file`* (str or `None`): Path to the `epa.x` (`job='egrid'`) output when `tau_mode='epa'`. The Hamiltonian must use the same energy reference as the QE calculation (not shifted to put the Fermi level at 0).
  #detail[
    Evaluates the scattering rate as in the EPA authors' BoltzTraP implementation (`epa_calc`): $|g|^2$ constant per energy bin, final-state DOS $rho(epsilon plus.minus omega)$ interpolated from the transport $bold(k)$-mesh, and $tau lt.eq 1$ ns.
  ]

- *`epa_pair_file`* (str or `None`, default `None`): Adds phonon-mediated attraction from `epa.x` (`job='egrid'`) on top of spin/charge fluctuations in linearized Eliashberg (`option=15`, no SOC; affects the isotropic $s$-wave component only). Scale it with `epa_pair_scale` (default `1.0`).
  #detail[
    Retarded local density–density attraction $W(i nu) = -(1\/eta) sum_nu ⟨ g_nu^2 ⟩_"FS" 2 omega_nu\/(nu^2 + omega_nu^2)$ ($U=U'=W, J=0$), normalized so the FS-averaged isotropic coupling matches the EPA $lambda = 2 N_F sum_nu ⟨ g_nu^2 ⟩ \/ omega_nu$. Phonon mass renormalization ($1+lambda$) is not included, so the phonon contribution is somewhat overestimated.
  ]

- *`flex_gamma_imp`* (float, unit: eV, default `0`): Extra impurity damping $Gamma_"imp"$ added to $-"Im" Sigma^R$ in `tau_mode='flex'` (residual resistivity at low $T$).

- *`flex_npade`* (int, default `40`): Maximum number of Matsubara points used in Padé continuation for `tau_mode='flex'`. With `freq_grid='ir'`, `ir_eps=1e-14` or so is recommended (see "Frequency grid" under `option=14`).

- *`hall_mesh_list`* (list or `None`, default `None`): $bold(k)$-mesh convergence sweep for the Hall coefficient in `option=5`, e.g. `[20, 30, 40]` or `[(20,20,10), (30,30,15)]`. Strongly recommended for new materials because $sigma^((1))$ can flip sign on coarse meshes.

- *`sw_tdf`* (bool): If `True`, computes the transport distribution function (TDF) first and integrates over energy (useful for energy-dependent relaxation times).

Spin degeneracy in both transport modes (`option=5, 6`) follows `sw_soc`: $g_s = 2$ for `sw_soc=False`, and $g_s = 1$ for `sw_soc=True`.

== Orbital and Interaction Parameters

- *`olist`* (list): Orbital indices mapped to R, G, B for `color_option=1` (see "Color Plot Settings").

- *`U`* (float, unit: eV): On-site Coulomb repulsion (Hubbard $U$) used in RPA and FLEX.

- *`J`* (float, unit: eV): On-site Hund's coupling. Inter-orbital repulsion is set automatically via $U' = U - 2J$.

- *`orb_dep`* (bool, default `False`): Set `True` to use orbital-dependent interaction matrices `Umat` and `Jmat` instead of uniform `U` and `J`.
  - Diagonal entries of `Umat` are $U_(i i)$, and off-diagonal entries are $U'_(i j)$ directly ($U' = U - 2J$ is not re-applied).
  - For multi-site models with identical sites, a single-site matrix is automatically replicated across all sites (e.g. a 5-orbital Fe-$d$ set onto a 2-Fe, 10-orbital model).

- *`UJ_material`* (str or `None`, default `None`): With `orb_dep=True`, loads a bundled cRPA parameter set from `UJ_dir` (default `'UJ'`) instead of specifying `Umat`/`Jmat` manually.
  - Bundled sets: `'FeSe'`, `'FeTe'`, `'LiFeAs'`, `'BaFe2As2'`, `'LaFeAsO'`, `'LaFeAsOnakamura'` (5 Fe-$d$ orbitals; orbital order must match the Hamiltonian, and please cite the `source`/`doi` recorded in each file).

- *`chiolist`, `site`* (integer arrays, optional): Custom orbital-pair basis (1-based pairs) and site labels for $chi$. If omitted, all intra-site pairs are generated from `site_prof`. A list of your own must contain the reversed pair $(b, a)$ of every pair $(a, b)$, and no pair twice.
  #detail[
    The Matsubara $chi_0$ is computed only for the independent components, using $chi_(a b, c d) = chi^*_(d c, b a)$, which needs the reversed pairs. Without them, RPA, FLEX and Eliashberg without SOC stop with a `FortranError`: `get_chi_map: missing reversed orbital pair` (a reversed pair is absent) or `get_chi_map: duplicate orbital pair`.

    For $d$-$p$ or periodic Anderson models where interactions act only on correlated ($d$/$f$) orbitals, listing only the correlated pairs reproduces the full-basis RPA/FLEX/Eliashberg result in a much smaller basis of $N_"corr"^2$ pairs ($4 n^2$ with SOC). Note that the static part of the FLEX $Sigma$ acts only on the correlated orbitals and effectively shifts $epsilon_d - epsilon_p$ (watch for double counting).
  ]

- *`m_diis_num`* (int, default `5`): DIIS history length for FLEX (`option=14`) and nonlinear Eliashberg (`option=23`). Set `1` for linear mixing. Larger values speed up convergence at the cost of extra memory.

== Initial Gap Function Symmetry (`gap_sym`)

Specifies the gap symmetry used to seed Eliashberg (`option=15, 23`) or construct the gap form factor (`option=12, 13, 24–27`).

#table(
  columns: (auto, 1fr),
  [*gap_sym*], [*Symmetry*],
  [0], [$s$-wave (uniform positive sign for all $bold(k)$)],
  [1], [$d_(x^2-y^2)$-wave ($cos k_x - cos k_y$ type)],
  [2], [$s^plus.minus$-wave (sign changes across the nesting vector)],
  [3], [$d_(x y)$-wave ($sin k_x sin k_y$ type)],
  [4], [$d_(x z)$-wave ($sin k_x sin k_z$ type)],
  [5], [$d_(y z)$-wave ($sin k_y sin k_z$ type)],
  [6], [$d + i d$ (chiral, complex: index 1 $+ i dot$ index 3)],
  [7], [$d_(x z) + i d_(y z)$ (chiral, complex: index 4 $+ i dot$ index 5; has a horizontal line node on $k_z=0$)],
  [-1], [$p_x$-wave],
  [-2], [$p_y$-wave],
  [-3], [$p + i p$ (chiral, complex: $p_x + i p_y$)],
)

※ Chiral symmetries (`6, 7, -3`) are complex and are meant for the Eilenberger modes (`option=24–26`). They cannot directly seed the real linearized Eliashberg solver (`option=15`); instead, solve the two real partners separately and combine them afterwards.

Form factors are built from the model's lattice vectors, so they preserve crystal symmetry on fcc, bcc, and hexagonal cells. For iron-based $s^plus.minus$ (`gap_sym=2`), you can specify the sign-changing bond length in Å via `gap_rcut` (e.g. the crystal axis $a$). For multi-site models where inversion exchanges sites (such as 2-Fe cells), use an orbital-basis gap (`eil_gap_orbital` / `eil_gap_file`).

#detail[
Written as $cos(2 pi k_x)$ etc. these harmonics carry the symmetry they are named after only on a tetragonal / orthogonal single-site lattice: on an fcc, bcc or hexagonal cell $cos(2 pi k_x) - cos(2 pi k_y)$ is periodic but is *not* $B_(1g)$ — it fails to change sign under the Cartesian $C_(4z)$ of the crystal. The form factors are therefore built as *Cartesian lattice harmonics on the R shells of the model*,

$ phi_Gamma (bold(k)) = sum_(bold(R) in "shell") K_Gamma (hat(bold(R))) e^(i bold(k) dot bold(R)), quad bold(R)_"cart" = bold(n) dot "avec", $

with $K_Gamma$ the Cartesian harmonic ($hat(n)_x^2 - hat(n)_y^2$, $hat(n)_x hat(n)_y$, $hat(n)_x$, …) evaluated along each neighbour direction. Note that *no axis decomposition is involved*: the phase $bold(k) dot bold(R) = 2 pi bold(k)_"frac" dot bold(n)$ is basis independent, so only the shell *coefficients* need the Cartesian geometry — `sw_dec_axis` is not needed for the gap, and the $bold(k)$-mesh periodicity every BZ sum and FFT relies on is untouched ($phi(bold(k)+bold(G)) = phi(bold(k))$ holds by construction, since $bold(R)$ is a real lattice vector).

If the model's $bold(R)$ set is too small to carry the requested symmetry, a warning is printed and the fractional form factor is used instead.

$s^plus.minus$ (`gap_sym=2`) is the one case the shell cannot be fixed by symmetry: every shell carries $A_(1g)$, so $K_Gamma$ cannot discriminate, and the default stands in for it with the length of the *fractional* seed pattern $(1, plus.minus 1, 0)$. That stand-in is basis dependent -- on a centred cell $(1,1,0)$ is not the Cartesian $[110]$, so the cutoff inflates and a far shell is taken ($"KFe"_2"As"_2$: $4a$ for the 2-Fe cell, $2 sqrt(2) a_"Fe"$ for the 1-Fe one; neither changes sign between the $Gamma$ and the zone-corner pocket). Which bond the sign change sits on is a physical choice, so the shell $|bold(R)|$ can be named explicitly in Angstrom with `gap_rcut` (`main.py`). For the iron pnictides that shell is the crystal axis $a$ (3.825 A for $"KFe"_2"As"_2$): one number gives the same $2 cos(k'_x a_"Fe") cos(k'_y a_"Fe")$ in the 2-Fe cell (in-plane 1st shell) and in the 1-Fe cell (2nd, diagonal shell). The $|bold(R)|$ of the shell actually used is printed.

Two caveats remain. The shell of a chiral pair is shared between its two partners (otherwise $|phi|$ is not invariant under the rotation that mixes them — hexagonal $E_(2g)$ fails by 77% with per-partner shells), which the code does automatically. And for a *multi-site* cell the pairing bond is $bold(R) + bold(tau)_j - bold(tau)_i$ rather than $bold(R)$, so the sublattice phase is still missing: for the 2-Fe cell of the iron-based systems, or any model where inversion exchanges sites, use the orbital-basis route (`eil_gap_orbital` / `eil_gap_file` with the Nagai–Nakamura band projection).
]

== $bold(k)$-Space Settings

#table(
  columns: (auto, auto, 1fr),
  [*Variable*], [*Type / Default*], [*Description*],
  [`kz`], [float / `0.0`], [Reduced $k_z$ slice for the 2D Fermi surface (`option=2`; $0$ = $Gamma$ plane, $0.5$ = zone boundary).],
  [`kscale`], [list / `[1,1,1]`], [Per-axis display scale for the 3D Fermi surface (`option=3`, e.g. `[1.0, 1.0, 0.5]`). Folding into the 1st BZ is enabled only at `[1,1,1]`.],
  [`k_sets`], [list / auto], [Symmetry-path endpoints in reduced coordinates ($0$–$1$), e.g. `[[0,0,0],[0.5,0,0],[0.5,0.5,0]]`.],
  [`xlabel`], [list / auto], [Labels for `k_sets`, e.g. `[r'$\Gamma$', 'X', 'M']`.],
  [`at_point`], [list], [Reduced $bold(q)$-point coordinates for single-$bold(q)$ susceptibility (`option=8, 13`).],
)

== Switch Variables

#table(
  columns: (auto, auto, 1fr),
  [*Variable*], [*Default*], [*Description*],
  [`sw_unit`], [`True`], [`True` uses SI/eV physical units; `False` sets $hbar = k_upright(B) = e = 1$ (dimensionless).],
  [`sw_omega`], [`False`], [Selects real (`True`) vs Matsubara (`False`) frequency in `option=11`, and $|"Im"|$ (`True`) vs $|"Re"|$ (`False`) in `option=9, 11` maps.],
  [`sw_self`], [`False`], [Includes the FLEX self-energy in `option=4, 15, 23`.],
  [`sw_out_self`], [`False`], [Saves self-energies (`self_en.npz`, `self_en_wannier.npz`) and/or gaps (`gap.npy`, `gap_wannier.npz`) to disk.],
  [`sw_in_self`], [`False`], [Loads a previous `sigma.bin` as the initial guess for FLEX continuation runs.],
  [`sigma_in_scale`], [`1.0`], [Scale factor for the loaded `sigma.bin` seed; use $(U_"new"\/U_"old")^2$ for $U$-annealing.],
  [`sw_from_file`], [`False`], [Combined with `sw_self=True`, reads `self_en.npz` and skips the FLEX loop in Eliashberg runs.],
  [`sw_check_only`], [`False`], [Used by `option=23` only: stops after the linearized check (Stoner factor and $lambda_"eliash"$).],
  [`sw_rescale_flex`], [`True`], [Rescales $chi_0$ during early FLEX iterations if the Stoner factor reaches 1, preventing divergence without biasing the converged solution.],
  [`freq_grid`], [`'ir'`], [Matsubara frequency grid for `option=14, 15, 16, 23`: `'ir'` (fast sparse IR basis) or `'matsubara'` (uniform grid).],
  [`ir_wmax` / `ir_eps`], [`None` / `1e-8`], [IR basis cutoff (`None` = $2 max|epsilon_bold(k)-mu|$) and accuracy. Use `ir_eps=1e-14` for Padé analytic continuation.],
  [`sw_chi0_tail`], [`True`], [Tail-corrected $chi_0$ convolution on the uniform grid ($O(1\/N_w^2)$ error; no-SOC path only, ignored on IR).],
  [`sw_dec_axis`], [`False`], [Drawing aid for `option=0, 2, 3` only: unfolds a centred cell (e.g. bcc 122) into conventional orthogonal axes.],
)

※ Symmetry-free Eliashberg switches (`sw_nosym`, `zeeman_h`, `fflo_q`, `nosym_arnoldi_m`) are described under `option=15`, and impurity supercell parameters (`imp_cell`, `imp_sites`, `imp_conc`, `imp_seed`, `imp_V`) under `option=21`.

#detail[
  *`sw_dec_axis=True` restrictions*: For `brav=1,2,6,7`, the transformed $bold(R)$ has half-integer components, so $H(bold(k))$ is no longer periodic in the decomposed fractional $bold(k)$. All BZ sums, FFT convolutions, irreducible-wedge foldings, and cell volumes ($det("avec")$) are invalid; only plotting modes (`option=0, 2, 3`) are accepted. Hexagonal/trigonal cells cannot be put on an integer orthogonal lattice.
]

=== Eilenberger Parameters (option=24, 25, 26)

Parameters for the quasiclassical Eilenberger solvers.

*Common (all three modes):*

#table(
  columns: (auto, auto, 1fr),
  [*Variable*], [*Type / Default*], [*Description*],
  [`eil_coupling`], [float / `0.3`], [Dimensionless separable pairing coupling $lambda$ ($⟨ |phi|^2 ⟩_"FS" = 1$). Larger $lambda$ gives higher $T_c$.],
  [`eil_wc`], [float / `0.5`], [Fixed Matsubara cutoff energy [eV] setting the $T_c$ energy scale.],
  [`eil_fs_kind`], [str / `None`], [Fermi surface: `None` (isotropic cylinder), model FS (`'iso'`, `'ellipse'`, `'tb'`; 3D `'cyl'`, `'sphere'`, `'spheroid'`), or `'wannier'` (loaded band FS).],
  [`eil_fs_params`], [tuple], [Model-FS parameters: $(m_x, m_y)$ for ellipse, $t$ for `'tb'`, $(t, t_z)$ for `'cyl'`, $(m_x, m_y, m_z)$ for `'spheroid'`.],
  [`eil_fs_nkz`], [int / `1`], [Number of $k_z$ slices (`'wannier'` or 3D model FS). `1` = quasi-2D ($k_z=0$); use $gt.eq 16$ for 3D or $k_z$-dependent gaps.],
  [`eil_fs_traj`], [`None`/int/tuple], [Trajectory reduction for vortex/lattice solvers (`None` = all points; `(48, 4, 8)` speeds up 3D FS runs by $>10times$). Applies whenever `eil_fs_kind` is set (model or Wannier FS), including the d-vector vortex; unused by the surface solver.],
  [`eil_pair_gauge`], [`'trs'`], [Band-gap projection gauge: `'trs'` (spinless/real), `'soc'` (spinful), or `'diag'` (legacy comparison).],
  [`eil_spin_order`], [`'block'`], [Spinful basis order for `eil_pair_gauge='soc'`: `'block'` (all up then all down) or `'interleave'` (per-orbital up/down).],
  [`eil_imp_gamma`], [float / `0.0`], [Non-magnetic impurity scattering rate $Gamma$ [eV] (`0` = clean limit).],
  [`eil_imp_c`], [float / `1e8`], [T-matrix $cot delta_0$: large = Born limit, `0` = unitary limit.],
  [`eil_fs_width`], [float / `5e-3`], [Gaussian Fermi-surface broadening [eV].],
  [`eil_zeeman`], [float / `0.0`], [Zeeman (Maki) field [eV] for LDOS splitting (surface ZEBS, vortex core) and Pauli depairing in periodic lattices.],
)

*Homogeneous (option=24) and Surface (option=25):*

#table(
  columns: (auto, auto, 1fr),
  [*Variable*], [*Type / Default*], [*Description*],
  [`eil_method`], [`'normalization'`], [(option=24) $(g, f)$ solver route: `'normalization'` (fast) or `'riccati'` (matches inhomogeneous kernel).],
  [`eil_find_tc`, etc.], [`False`], [(option=24) Sub-mode flags: `eil_find_tc`, `eil_imp_sweep` (+ `eil_imp_list`), `eil_pauli`, `eil_fflo`, `eil_spin`, `eil_lambda`, `eil_fs`, `eil_free_energy`.],
  [`eil_surf_beta`], [float / `0.7854`], [(option=25) Surface orientation [rad]: $0 = [100]$, $pi\/4 approx 0.785 = [110]$ ($d$-wave ZEBS).],
  [`eil_surf_dvector`], [bool / `False`], [(option=25) Self-consistent triplet d-vector surface texture.],
  [`eil_dvec_subratio`], [float / `0.9`], [Subdominant/dominant coupling ratio for d-vector textures ($tilde 0.85$ bulk threshold).],
  [`eil_ldos`], [bool / `True`], [(option=25, 26) Also compute the real-frequency surface/core LDOS.],
)

*Vortex / Vortex Lattice (option=26):*

#table(
  columns: (auto, auto, 1fr),
  [*Variable*], [*Type / Default*], [*Description*],
  [`eil_field`], [float / `0.0`], [$B\/H_(c 2)$: `0` = isolated vortex, `> 0` = circular-cell lattice with Doppler shift.],
  [`eil_field_list`], [list / `None`], [$B\/H_(c 2)$ values to sweep on the true periodic lattice (`eil_vort_lattice_sc=True`), e.g. `[0.04, 0.08, 0.16, 0.32]`.],
  [`eil_lattice`], [`'square'`], [Periodic vortex-lattice geometry: `'square'` or `'triangular'`.],
  [`eil_kappa`], [float / `100.0`], [GL parameter $kappa = lambda\/xi$ ($gt.eq 10^3$ = extreme type-II, no screening; finite = London screening).],
  [`eil_nvortex`], [int / `1`], [Flux quanta per computational cell (supercell).],
  [`eil_vort_lxi` / `ngrid`], [`8.0` / `81`], [Isolated-vortex cell half-width (in $xi$) and 2D grid size.],
  [`eil_vort_current`, etc.], [`False`], [Sub-mode flags: `eil_vort_current` (supercurrent), `eil_vort_field` / `eil_vort_maxwell` (self-consistent $B$ / $bold(A)$), `eil_vort_dvector` (d-vector texture).],
  [`eil_vort_lattice_sc`], [bool / `False`], [Self-consistent true periodic magnetic-Bloch vortex lattice (`eil_vort_scA=True` makes $bold(A)$ self-consistent from $bold(j)_s$).],
  [`eil_vort_chiral`], [bool / `False`], [Self-consistent isolated chiral vortex (`eil_chiral_ell=1` for $p+i p$, `2` for $d+i d$; winding `eil_chiral_m`, spin `eil_chiral_dvec`).],
  [`eil_field_dir`], [`None`], [Field / vortex-line direction, e.g. `(0,0,1)` = $c$-axis, `(1,0,0)` = in-plane (non-$c$ requires a 3D FS).],
  [`eil_vort_tilt`], [float / `0.0`], [Field tilt angle $theta$ [deg] from the $c$-axis (quasi-2D).],
  [`eil_gap_orbital` / `file`], [`None`], [Orbital-basis gap matrix, or exported gap base name (e.g. `'gap_wannier'` from `option=15/23`), projected onto the FS bands. Controlled by `eil_gap_iw` and `eil_gap_navg`.],
)

#detail[
  - *`eil_pair_gauge` requirement*: Time-reversal symmetry of the *normal* state $H(bold(k))$ is required (ferromagnetic SC or Haldane-type hoppings are not supported and trigger a warning; chiral order parameters are fine).
  - *`eil_gap_file` requirement*: The exporting RPA/FLEX run and the Eilenberger run must use the *same* Wannier Hamiltonian (same orbital basis and $bold(R)$/$bold(a)$ convention).
]

== NMR Parameters (option=27)

#table(
  columns: (auto, auto, 1fr),
  [*Variable*], [*Type / Default*], [*Description*],
  [`nmr_tc`], [float / `None`], [$T_c$ [eV]. `None` uses the weak-coupling estimate $max |Delta|_"FS" \/ 1.764$.],
  [`nmr_trange`], [list / `[0.05, 1.2]`], [Reduced temperature sweep range $[T\/T_c "min", T\/T_c "max"]$.],
  [`nmr_nt`], [int / `24`], [Number of temperature points in the sweep.],
  [`nmr_qsize`], [list / `[8, 8, 1]`], [$bold(q)$-mesh for the $1\/T_1$ BZ sum (sub-sampled from `Nx, Ny, Nz`). 8–16 per axis is usually enough; verify near magnetic instabilities with `nmr_qconv=True`.],
  [`nmr_qfold`], [bool / `True`], [Folds $bold(q)$ with $-bold(q)$, halving the computational cost.],
  [`nmr_qconv`], [bool / `True`], [Checks $bold(q)$-sum convergence against half of `nmr_qsize` before running the sweep.],
  [`nmr_w0`], [float / `None`], [NMR probe frequency $omega_0$ [eV] (`None` uses $0.5 delta$; must satisfy $omega_0 lt.tilde delta << Delta$).],
  [`nmr_hf_A`, `nmr_hf_B`], [float / `1.0`, `0.0`], [Mila–Rice hyperfine form factor $A(bold(q)) = A + 2B(cos q_x + cos q_y)$.],
  [`nmr_gap_file`], [str / `None`], [Base name of an exported gap (`option=15/23`, e.g. `'gap_wannier'`) replacing `gap_sym`/`delta0`. Set `nmr_spsym` explicitly when used.],
  [`nmr_gap_extrapolate`], [bool / `True`], [Extrapolates $Delta(i omega_n) -> Delta(0)$; `False` averages `nmr_gap_navg` slices from `nmr_gap_iw`.],
  [`nmr_gap_max`], [float / `None`], [Target $Delta(0)$ [eV] on the FS (required for linearized Eliashberg gaps; `None` keeps nonlinear gap amplitude).],
  [`nmr_spsym`], [bool / `None`], [`None` infers singlet/triplet from `gap_sym`; set `True` (singlet) or `False` (triplet) explicitly with `nmr_gap_file`.],
)

= Typical Calculation Workflows

== Checking Band Structure and Fermi Surface

Start by verifying the band structure and Fermi surface.

```python
fname, ftype, brav, sw_soc = 'inputs/SomeMaterial', 2, 0, False
option = 0          # band plot
fill = 2.0          # electron count
abc = [4.0, 4.0, 4.0]
alpha_beta_gamma = [90., 90., 90.]
tempK = 300
```

Then inspect the Fermi surface:

```python
option = 2          # 2D Fermi surface
color_option = 1    # color by orbital weight
olist = [0, 1, 2]   # map each orbital to R/G/B
```

== Superconducting Gap Function (RPA)

```python
option = 15         # linearized Eliashberg equation
Nx, Ny, Nz, Nw = 32, 32, 1, 512
tempK = 50          # compute at relatively low temperature
fill = 2.0
U, J = 1.0, 0.1
gap_sym = 1         # initialize with d_{x^2-y^2}-wave symmetry
sw_self = False     # use RPA (no FLEX self-energy)
sw_out_self = True  # write gap function to file
```

When the calculation completes, the eigenvalue $lambda$ is printed to stdout and the gap function is written to `gap_{ij}.dat` and `gap.npy`.

== FLEX + Linearized Eliashberg

For a more refined calculation incorporating self-energy renormalization, first run option=14 for FLEX, then option=15 with `sw_self=True` and `sw_from_file=True`.

```python
# Step 1: FLEX self-energy calculation
option = 14
sw_out_self = True
m_diis_num = 5

# Step 2: Linearized Eliashberg with FLEX self-energy
option = 15
sw_self = True
sw_from_file = True
```

== Nonlinear Eliashberg (Self-Consistent SC Loop)

To grow $Delta$ to a finite amplitude below the temperature where the linearized Eliashberg eigenvalue reaches $lambda approx 1$, use option=23. The initial $Delta$ (symmetry shape and BCS-scaled amplitude) is generated automatically inside the solver, so there is no need to run option=15 first to produce a `gap.npy` file.

```python
# First, use sw_check_only=True to locate Tc without running the nonlinear loop
option = 23
gap_sym = 1
sw_self = True            # include FLEX self-energy
sw_from_file = True
sw_check_only = True
```

Once you have lowered the temperature enough that $lambda_"eliash" > 1$, run the nonlinear loop with `sw_check_only=False`.

```python
option = 23
sw_self = True            # include FLEX self-energy
sw_from_file = True
sw_check_only = False
m_diis_num = 5            # DIIS Pulay acceleration + amplitude-direction Newton acceleration
```

At low temperatures ($T tilde.equiv T_c \/ 5$), increasing the DIIS history to 5–10 typically accelerates convergence.

== Calculations on the Uniform Matsubara Grid

FLEX and Eliashberg use the IR basis by default, so every example above runs on it as it stands (`Nw` is not used). Where uniform Matsubara frequencies are needed, as for the `sigma.bin` continuation (`sw_in_self`), set `freq_grid = 'matsubara'` and choose `Nw` (see option=14).

== Dynamic Spin Susceptibility in the SC State

To probe the SC-gap dependence of spin excitations, compute $chi_s^"SC"(bold(q), omega)$ with a finite gap:

```python
option = 12               # SC chi spectrum along symmetry line
delta0 = 1.e-2            # initial gap amplitude (eV) ≈ 10 meV
gap_sym = 1               # d_{x^2-y^2}-wave
U, J = 0.8, 0.1
tempK = 50
```

Setting `option = 13` instead computes $chi_s^"SC"(omega)$ at the single $bold(q)$ point given by `at_point`.

= AiiDA Interface

`examples/aiida/pyrpa_aiida.py` runs pyrpa calculations as AiiDA `calcfunction`s / `workfunction`s, so the inputs and outputs of every step and the links between them (provenance) are recorded in the AiiDA database. The calculation itself runs in the same process through `libs.plibs` / `libs.flibs`, so no computer, code or daemon has to be configured. A `CalcJob` that submits `main.py` to a cluster is not implemented.

== Installation

```bash
pip install aiida-core            # tested with 2.9.4
```

To keep the working environment untouched, install it into a virtual environment that still sees the MKL builds of numpy/scipy:

```bash
python -m venv ~/venvs/pyrpa-aiida --system-site-packages
source ~/venvs/pyrpa-aiida/bin/activate
pip install aiida-core
```

The tests and `run_example.py` use a temporary profile (`SqliteTempBackend`) by default, so PostgreSQL, RabbitMQ and `verdi presto` are not needed (nothing is kept afterwards). To keep the results, create a profile (e.g. `verdi presto`) and pass it with `run_example.py --profile NAME`.

== Steps

#table(
  columns: (32%, 1fr, 26%),
  align: (left, left, left),
  table.header([*Step*], [*What it does*], [*Main outputs*]),
  [`load_hoppings`], [read the model (`ftype` as in `main.py`; directory formats use `FolderData`, ftype=2 uses the `_hr.dat` file as `SinglefileData`)], [`rvec`, `ham_r` (, `S_r`, `avec`, `s_rcut`)],
  [`chemical_potential`], [chemical potential of the bare bands (full $bold(k)$ mesh)], [`mu`],
  [`flex_self_energy`], [FLEX self-energy (`mkself`, with SOC `mkself_soc`)], [`sigma`, `mu_self`, `flex_info`],
  [`rpa_susceptibility`], [$chi_s$, $chi_c$ at $nu = 0$ (FLEX when `sigma` is given)], [`chi`, `stoner`],
  [`linearized_eliashberg`], [linearized Eliashberg equation (RPA / FLEX)], [`lambda_eliash`, `gap`, `gap_wannier`],
  [`flex_eliashberg`], [FLEX → $chi$ → $lambda$ in one step, $Sigma$ not stored], [the results of the three above],
  [`eilenberger_bulk`], [homogeneous Eilenberger equation (`gap_wannier` can be the form factor)], [`result`, `f_avg`],
  [`eilenberger_surface`, \ `eilenberger_vortex`], [surface and vortex (model Fermi surface)], [`profile`, `files`],
)

The workflows `flex_workflow` (model → $mu$ → FLEX), `eliashberg_workflow` (model → $mu$ → [FLEX] → $chi$, $lambda$) and `eliashberg_eilenberger_workflow` (then `eilenberger_bulk`) chain them. Every RPA/FLEX step also outputs `runtime` (OpenMP threads and wait policy, the `libfmod` build, the numpy version, the git commit).

Arrays keep pyrpa's layout ($Sigma$, $Delta$ as `[Norb, Norb, Nw, Nk]` on the irreducible $bold(k)$ mesh). An MLO basis (ftype=3,4) is handled as in `main.py`.

For lattice harmonics, pass `lattice=orm.Dict({"avec": [[...], [...], [...]], "s_rcut": 4.0})` to `load_hoppings` or a workflow. `avec` contains the primitive translation vectors as rows in angstrom; `s_rcut` is optional and selects the $s_+$-$s_-$ shell in angstrom. The lattice is recorded with the hoppings and used by the Eliashberg initial gap and the analytic form factor of `eilenberger_bulk`. Without it, these steps warn and use the fractional-coordinate formula; on non-orthogonal or multi-site lattices its symmetry may be incorrect. They do not inherit a lattice registered by another calculation. A supplied `gap_wannier` remains the Eilenberger form factor.

== Options (`options`)

The RPA/FLEX steps and the workflows take an optional `options` (`orm.Dict`) holding what `main.py` sets in its header; the defaults are in `OPTION_DEFAULTS`, and an unknown key is an error.

Each step selects its requested frequency grid independently of any grid already active
in the process and restores the previous grid afterwards, including on failure. The
underlying grid is process-global, so these steps must not change it concurrently in
multiple threads of the same process.

#table(
  columns: (24%, 14%, 1fr),
  align: (left, left, left),
  table.header([*Key*], [*Default*], [*Meaning (`main.py` counterpart)*]),
  [`soc`], [`False`], [spin-orbit coupling (`sw_soc`): the model is spinful, and U, J, `Umat` and `site_prof` refer to its spin-orbitals],
  [`slist`, `invs`], [`None`], [spin labels ($plus.minus 1$) and 1-based opposite-spin partners; `None`: `main.py`'s order, all up then all down],
  [`site_prof`], [`None`], [orbitals per site (e.g. `[5, 5]`); `None`: one site holding every orbital],
  [`chiolist`, `site`], [`None`], [orbital-pair basis of $chi$ (1-based) and its sites; restricting it to the d--d pairs, e.g., speeds up a U on the d orbitals only],
  [`Umat`, `Jmat`], [`None`], [orbital-dependent U, J (`orb_dep`); one site's worth is copied onto every site (`plibs.expand_UJ_sites`)],
  [`freq_grid`], [`'matsubara'`], [`'ir'`: the IR basis (`freq_grid`); the number of frequencies is set by the basis],
  [`ir_wmax`, `ir_eps`], [`None`, `1e-8`], [cutoff of the IR basis (`None`: $2 max|epsilon_bold(k) - mu|$) and its accuracy],
  [`sw_tail`], [`False`], [tail-corrected $chi_0$ (`sw_chi0_tail`); no SOC, uniform grid only],
  [`eps`, `pp`, `m_diis`, \ `scf_loop`, `sub_sigma`, \ `sw_rescale`], [`1e-4`, `0.3`, `5`, \ `300`, `1`, \ `False`], [FLEX loop controls (`flibs.mkself`)],
  [`require_converged`], [`True`], [fail the step when FLEX does not converge or ends with a Stoner factor $>= 1$],
  [`store_gap`], [`True`], [`False`: do not store $Delta$ on all frequencies, only `gap_wannier`],
  [`store_sigma`], [`True`], [`False`: run the FLEX `eliashberg_workflow` as the single step `flex_eliashberg`, without storing $Sigma$],
)

- *FLEX convergence (`flex_info`).* The Fortran FLEX loop does not return whether it converged, so its log (`iter=`, `esterr=`) gives the iteration count, the final esterr and the verdict. A loop that ends with a Stoner factor $>= 1$ has settled on a magnetically unstable, unphysical fixed point -- near the instability the first overshoots of the iteration can throw it there -- and does not count as converged.
- *The IR grid is passed on.* A FLEX $Sigma$ records the IR basis it was solved on (`ir_wmax`, `ir_eps`), and the steps built on it use the same basis (the cutoff is not re-derived from $mu_"self"$).
- *SOC.* $chi$ holds the spin channels `chiszz`, `chispm`, `chisxx`, `chisyy` and `chic` (`chis_q` is the zz leading eigenvalue). No Stoner factor is output (the SOC $chi_0$ has none, and `main.py` does not report one). The Eliashberg step needs a diagonal parity, and `sw_tail` is not available. Using an SOC gap as the form factor of `eilenberger_bulk` is not supported.
- *MLO and the frequency cutoff.* On the uniform grid use `sw_tail=True` or a large enough `Nw`, or `freq_grid='ir'` (see the MLO entry under Troubleshooting).

== Examples

`examples/aiida/run_example.py` runs the main steps:

```bash
python examples/aiida/run_example.py --calc flex                      # square.hop: model -> mu -> FLEX
python examples/aiida/run_example.py --calc eliashberg --flex         # FLEX + linearized Eliashberg
python examples/aiida/run_example.py --calc eliashberg --flex --soc   # SOC (square_2orb_soc.hop, fill = 2)
python examples/aiida/run_example.py --calc eliashberg --flex --mlo-demo   # two-orbital MLO model, IR basis
python examples/aiida/run_example.py --calc eliashberg --hop model_hr.dat --ftype 2 \
    --lattice '{"avec": [[4,0,0],[0,4,0],[0,0,6]], "s_rcut": 4.0}'
python examples/aiida/run_example.py --calc eliashberg --hop inputs/Cu --ftype 4 --fill 5.5 \
    --options '{"freq_grid": "ir", "require_converged": true}'   # directory of the ecalj job_mlo output
```

`--options` takes the keys of the table above as JSON. From Python:

```python
import aiida
from aiida import orm
from aiida.storage.sqlite_temp import SqliteTempBackend
aiida.load_profile(SqliteTempBackend.create_profile('pyrpa'), allow_switch=True)
import pyrpa_aiida as pa          # with examples/aiida on sys.path

res = pa.eliashberg_workflow(
    hop_file=orm.SinglefileData('inputs/square.hop'), ftype=orm.Int(1), fill=orm.Float(0.45),
    temp=orm.Float(0.02), U=orm.Float(0.3), J=orm.Float(0.0), mesh=orm.List([16, 16, 1]),
    Nw=orm.Int(128), gap_sym=orm.Int(1), use_flex=orm.Bool(True),
    options=orm.Dict({'freq_grid': 'ir', 'store_sigma': False}))
print(res['lambda_eliash'].value, res['flex_info'].get_dict())
```

= Troubleshooting

If a calculation does not behave as expected, check the items below first:

- *Chemical potential does not converge*: Increase `Nx, Ny, Nz`, or slightly raise `tempK`. A coarse $bold(k)$-mesh can make the self-consistent $mu$ search unstable.

- *Too much noise in the spectrum or DOS*: Increase `delta` slightly, or use a finer `Nx, Ny, Nz` / `Nw` mesh.

- *Band structure looks wrong*: Check that `brav` matches your model. When interfacing with Quantum ESPRESSO, pay close attention to the conventions for FCC (`brav=1`) and BCC (`brav=2`).

- *Linear Eliashberg does not converge*: Try reducing `U`, increasing `tempK`, or using a finer `Nx, Ny, Nz` mesh. Note that temperatures where the eigenvalue $lambda$ exceeds 1 correspond to the superconducting phase.

- *Nonlinear Eliashberg diverges*: Increase `m_diis_num` to 5–10, raise `tempK`, or increase `Nw`. Running with `sw_check_only=True` first to inspect the Stoner factor and $lambda_"eliash"$ is also helpful (see `option=23`).

- *FLEX self-energy diverges*: Set `sw_rescale_flex=True` or lower `U`.

- *`[FLEX] WARNING: Stoner factor >= 1 at the final iteration`*: This indicates you are near or past a magnetic instability (see the caution box under `option=14`). Raise `tempK` or lower `U`. Near the instability, early iteration overshoots can push the solver onto an unphysical fixed point.

- *A gfortran build is very slow*: Two OpenMP runtimes are competing for CPU cores (see "Building the Fortran kernel"). `_loader.py` sets `OMP_WAIT_POLICY=PASSIVE` automatically, unless overridden by an environment variable you set.

- *`Illegal instruction` (SIGILL) on compute nodes*: The library was built for the login node's CPU. Rebuild with `make auto` (see "On a cluster").

- *`Cannot load libfmod: ... lacks ... (incompatible ABI)`*: The Python side was updated but the library was built from older sources (the missing functions are named). Rebuild with `make -C libs` (`make auto` on a cluster).

- *`get_chi_map: missing reversed orbital pair` / `duplicate orbital pair`*: A user-defined `chiolist` lacks the reversed pair of some pair, or lists a pair twice (see `chiolist`).

- *Huge Stoner factor or $lambda$ for an MLO model / gap or $Sigma$ disturbed at the frequency edge*: MLO bands extend to high energies (about $+30$ eV for Cu), so on a uniform grid (`freq_grid='matsubara'`) a small window $(2 N_w - 1) pi T$ causes large truncation errors in $chi_0$. Keep `sw_chi0_tail=True` and raise `Nw`, or use the default `freq_grid='ir'`. For a dp model with `U` on $d$ orbitals only, zero out the $s, p$ rows and columns of `Umat`/`Jmat` (`orb_dep`) and restrict `chiolist` to $d$–$d$ pairs for both accuracy and speed.

- *Transport coefficients have wrong units*: Make sure `sw_unit=True` (setting it to `False` switches to dimensionless units).

- *The Hall coefficient changes sign with the $bold(k)$-mesh*: This is a typical sensitivity of $sigma^((1))$ on coarse meshes, not a bug. Run a sweep with `hall_mesh_list` and check the two diagnostics: if $N_"eff" < 10^3$, too few states lie in the Fermi window; if the cancellation ratio is $< 10^(-2)$, the system is near compensation and needs a much finer mesh than $sigma_(x x)$. Raising `tempK` also widens the Fermi window.

- *The Hall carrier density disagrees with experiment*: Compare it against the Luttinger volumes printed in the same output. If $n_e \/ n_h approx 1$, the metal is compensated and $n_H$ does not represent a simple carrier density (compare mobilities or fit a two-fluid model instead). Also verify `sw_soc` and check that $omega_c tau lt.tilde 0.1$ holds at the experimental field.

- *$R_H$ shows no temperature dependence*: This is expected with `tau_mode='const'` (see `tau_const`). Use `tau_mode='epa'` or another $bold(k)$-dependent $tau$ model to include temperature-dependent scattering.

= Appendix: Test Suite

`tests/` holds regression tests of the numerical kernels and physics benchmarks. Build the Fortran library first, then run from the repository root (no `pytest` needed):

```bash
python tests/run_all.py            # all files
python tests/run_all.py rpa        # only files whose name contains "rpa"
python tests/run_all.py --runslow  # include tests marked slow
```

With `pytest` installed, `pytest tests` works too. What each file covers is listed in `tests/README.md` and `Doc/internals_EN.typ`.
