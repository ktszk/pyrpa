"""
Fortran wrapper library.

Functions are organized in submodules by physical topic:
  _hamiltonian  : Hamiltonian, k-points, eigenvalues, velocities, mass tensor
  _green        : Green's functions, DOS, Pade analytic continuation
  _susceptibility: Susceptibility chi0, chi_s, chi_c
  _interaction  : Spin/charge/SOC interaction matrices
  _selfenergy   : Self-energy FLEX loop
  _eliashberg   : Linearized Eliashberg equation, gap function utilities
  _transport    : Boltzmann transport, conductivity, TDF
  _impurity     : Impurity Hamiltonian, CPA
  _eilenberger  : Quasiclassical Eilenberger / Riccati trajectory hot loops
  _grid         : Bilinear grid sampling and the Abrikosov LLL order parameter (vortex lattice)
  _freq         : Frequency grid of the convolution kernels (uniform Matsubara / IR basis)
  _kernels      : Bindings used by plibs only (homogeneous Eilenberger, band projection, CPA and
                  resolvents, surface / spin chords, ...); not re-exported, call libs.flibs._kernels
A kernel that cannot go on raises FortranError (a RuntimeError) instead of stopping the process.
"""
from ._loader import FortranError as FortranError   # re-exported: flibs.FortranError
from ._hamiltonian import *
from ._green import *
from ._susceptibility import *
from ._interaction import *
from ._selfenergy import *
from ._eliashberg import *
from ._transport import *
from ._impurity import *
from ._eilenberger import *
from ._grid import *
from ._freq import *
