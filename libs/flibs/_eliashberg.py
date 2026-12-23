import ctypes
import numpy as np
import libs.flibs._loader as _loader
from libs.flibs._green import _overlap_arg

# Public API of this submodule; keeps `from ._x import *` in __init__.py from
# re-exporting numpy, scipy, ctypes and the sibling packages imported above.
__all__ = [
    'linearized_eliashberg', 'linearized_eliashberg_soc', 'nonlinear_eliashberg', 'conv_delta_orb_to_band',
    'conv_delta_orb_to_band_soc', 'gen_Fk', 'gen_Fk_soc', 'get_initial_delta', 'get_band_to_orb_delta', 'remap_gap',
    'get_vdelta_nosym', 'linearized_eliashberg_nosym', 'linearized_eliashberg_nosym_scan',
    'gap_norms_nosym', 'conv_delta_orb_to_band_nosym'
]

# --- ctypes signatures: set once at import.
# All Fortran entry points are subroutines, so restype is always None.
_loader._lib.lin_eliash_v2.argtypes = [
    _loader.c_array(np.complex128),  # delta (out)
    _loader.c_array(np.complex128),  # chi (inout)
    _loader.c_array(np.complex128),  # Gk
    _loader.c_array(np.complex128),  # uni
    _loader.c_array(np.float64),     # init_delta
    _loader.c_array(np.float64),     # Smat
    _loader.c_array(np.float64),     # Cmat
    _loader.c_array(np.float64),     # vph (extra k-independent pairing, Nchi x Nchi x Nw)
    _loader.f_array(np.int64),       # olist
    _loader.c_array(np.float64),     # prt
    _loader.c_array(np.int64),       # iprm (inversion orbital permutation)
    _loader.c_array(np.int64),       # kmap
    _loader.c_array(np.int64),       # invk
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),         # temp, eps
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nkall, Nk
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nw, Nchi
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Norb, Nx
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Ny, Nz
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # itemax, gap_sym
    ctypes.POINTER(ctypes.c_int64),                             # arnoldi_m
    _loader.c_array(np.int64),                                  # c4map (full-BZ index of C4 k, 1-based)
    ctypes.POINTER(ctypes.c_int64),                             # c4par (0: no branch test, +-1: C4 even/odd)
    ctypes.POINTER(ctypes.c_double)                             # lambda_out (physical Eliashberg eigenvalue)
]
_loader._lib.lin_eliash_v2.restype = None
_loader._lib.lin_eliash_soc.argtypes = [
    _loader.c_array(np.complex128),  # delta (out)
    _loader.c_array(np.complex128),  # chi (inout)
    _loader.c_array(np.complex128),  # Gk
    _loader.c_array(np.complex128),  # uni
    _loader.c_array(np.float64),     # init_delta
    _loader.c_array(np.float64),     # Vmat
    _loader.c_array(np.float64),     # sgnsig
    _loader.c_array(np.float64),     # sgnsig2
    _loader.c_array(np.float64),     # prt
    _loader.f_array(np.int64),       # olist
    _loader.c_array(np.int64),       # slist
    _loader.c_array(np.int64),       # kmap
    _loader.c_array(np.int64),       # invk
    _loader.c_array(np.int64),       # invs
    _loader.c_array(np.int64),       # invschi
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),         # temp, eps
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nkall, Nk
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nw, Nchi
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Norb, Nx
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Ny, Nz
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # itemax, gap_sym
    ctypes.POINTER(ctypes.c_int64),                             # arnoldi_m
    ctypes.POINTER(ctypes.c_double)                             # lambda_out (out)
]
_loader._lib.lin_eliash_soc.restype = None
_loader._lib.get_vdelta_nosym.argtypes = [
    _loader.c_array(np.complex128),  # chi (inout: chi0 -> V_Delta)
    _loader.c_array(np.float64),     # Vmat
    _loader.f_array(np.int64),       # olist
    _loader.c_array(np.int64),       # slist
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nkall, Nw
    ctypes.POINTER(ctypes.c_int64),                             # Nchi
    ctypes.POINTER(ctypes.c_bool)                               # sw_dcsub
]
_loader._lib.get_vdelta_nosym.restype = None
_loader._lib.lin_eliash_nosym.argtypes = [
    _loader.c_array(np.complex128),  # delta (out)
    _loader.c_array(np.complex128),  # Vdelta (in)
    _loader.c_array(np.complex128),  # Gk
    _loader.c_array(np.complex128),  # init_delta
    _loader.c_array(np.float64),     # Vmat
    _loader.f_array(np.int64),       # olist
    _loader.c_array(np.int64),       # kmap
    _loader.c_array(np.int64),       # iQ
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),         # temp, eps
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nkall, Nw
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nchi, Norb
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nx, Ny
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nz, itemax
    ctypes.POINTER(ctypes.c_int64),                             # arnoldi_m
    ctypes.POINTER(ctypes.c_double)                             # lambda_out (out)
]
_loader._lib.lin_eliash_nosym.restype = None
# The scan passes [Nq, 3] in the iQ slot and returns eigenvalue, residual and lowest-w_n gap of every Q.
_loader._lib.lin_eliash_nosym_scan_v2.argtypes = _loader._lib.lin_eliash_nosym.argtypes[:-1] + [
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nq, branch
    _loader.c_array(np.int64), _loader.c_array(np.int64),                     # slist, invs
    _loader.c_array(np.complex128),   # lambda_q (out)
    _loader.c_array(np.float64),      # resid_q (out)
    _loader.c_array(np.complex128),   # gap_q (out)
    ctypes.POINTER(ctypes.c_int64)    # ibest (out, 1-based)
]
_loader._lib.lin_eliash_nosym_scan_v2.restype = None
_loader._lib.gap_norms_nosym.argtypes = [
    _loader.c_array(np.float64),     # norms (out)
    _loader.c_array(np.complex128),  # delta
    _loader.c_array(np.int64),       # kmap
    _loader.c_array(np.int64),       # slist
    _loader.c_array(np.int64),       # iQ
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Norb, Nkall
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nw, Nx
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64)            # Ny, Nz
]
_loader._lib.gap_norms_nosym.restype = None
_loader._lib.conv_delta_orb_to_band_nosym.argtypes = [
    _loader.c_array(np.complex128),  # deltab (out)
    _loader.c_array(np.complex128),  # delta
    _loader.c_array(np.complex128),  # uni
    _loader.c_array(np.int64),       # kmap
    _loader.c_array(np.int64),       # iQ
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Norb, Nkall
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nw, Nx
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64)            # Ny, Nz
]
_loader._lib.conv_delta_orb_to_band_nosym.restype = None
_loader._lib.eliashberg.argtypes = [
    _loader.c_array(np.complex128),              # delta (inout)
    _loader.c_array(np.complex128),              # sigmak (out/inout)
    _loader.c_array(np.complex128),              # Gk (inout)
    _loader.c_array(np.complex128),              # hamk
    _loader.c_array(np.float64),                 # Smat
    _loader.c_array(np.float64),                 # Cmat
    _loader.f_array(np.int64),                   # olist
    _loader.c_array(np.float64),                 # plist (= prt in Fortran)
    _loader.c_array(np.int64),                   # iprm (inversion orbital permutation)
    _loader.c_array(np.int64),                   # kmap
    _loader.c_array(np.int64),                   # invk
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),  # mu, temp, eps
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),     # Nkall, Nk, Nw
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),     # Nchi, Norb, Nx
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),     # Ny, Nz, itemax
    ctypes.POINTER(ctypes.c_int64),                                         # gap_sym
    ctypes.POINTER(ctypes.c_bool), ctypes.POINTER(ctypes.c_bool),                         # sw_sigma,sw_Vconst
    ctypes.POINTER(ctypes.c_int64),                                         # m_diis
    ctypes.POINTER(ctypes.c_double),                                        # gap_min
    ctypes.POINTER(ctypes.c_bool),                                          # sw_amp_newton
    ctypes.POINTER(ctypes.c_int64),                                         # sub_sigma
    ctypes.POINTER(ctypes.c_double),                                        # pp (linear mixing rate)
    ctypes.POINTER(ctypes.c_int64),                                         # status (out)
    _loader.c_array(np.complex128), ctypes.POINTER(ctypes.c_bool)           # overlap, nonorth
]
_loader._lib.eliashberg.restype = None
_loader._lib.conv_delta_orb_to_band.argtypes = [
    _loader.c_array(np.complex128),          # deltab (out)
    _loader.c_array(np.complex128),          # delta
    _loader.c_array(np.complex128),          # uni
    _loader.c_array(np.float64),             # prt
    _loader.c_array(np.int64),               # iprm (inversion orbital permutation)
    _loader.c_array(np.int64),               # invk
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),                   # Norb, Nkall
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64)  # Nk, Nw, gap_sym
]
_loader._lib.conv_delta_orb_to_band.restype = None
_loader._lib.conv_delta_orb_to_band_soc.argtypes = [
    _loader.c_array(np.complex128),  # deltab (out)
    _loader.c_array(np.complex128),  # delta
    _loader.c_array(np.complex128),  # uni
    _loader.c_array(np.int64),       # invk
    _loader.c_array(np.int64),       # invs
    _loader.c_array(np.int64),       # slist
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Norb, Nkall
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nk, Nw
    ctypes.POINTER(ctypes.c_int64)                              # gap_sym
]
_loader._lib.conv_delta_orb_to_band_soc.restype = None
_loader._lib.mkfk_trs_nsoc_.argtypes = [
    _loader.c_array(np.complex128),          # fk (out)
    _loader.c_array(np.complex128),          # Gk
    _loader.c_array(np.complex128),          # delta
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64)  # Nk, Nw, Norb
]
_loader._lib.mkfk_trs_nsoc_.restype = None
_loader._lib.mkfk_trs_soc_.argtypes = [
    _loader.c_array(np.complex128),  # fk (out)
    _loader.c_array(np.complex128),  # Gk
    _loader.c_array(np.complex128),  # delta
    _loader.c_array(np.float64),     # sgnsig
    _loader.c_array(np.int64),       # slist
    _loader.c_array(np.int64),       # invk
    _loader.c_array(np.int64),       # invs
    _loader.c_array(np.int64),       # idk (stored index of each k)
    _loader.c_array(np.int64),       # ipk (1: rebuilt from parity)
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nkall, Nk
    ctypes.POINTER(ctypes.c_int64),                                           # Ndk
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nw, Norb
    ctypes.POINTER(ctypes.c_int64)                              # gap_sym
]
_loader._lib.mkfk_trs_soc_.restype = None
_loader._lib.get_initial_delta_.argtypes = [
    _loader.c_array(np.complex128),  # delta (out)
    _loader.c_array(np.float64),     # init_delta
    _loader.c_array(np.complex128),  # uni
    _loader.c_array(np.int64),       # kmap
    _loader.c_array(np.int64),       # invk
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nkall, Nk
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nw, Norb
    ctypes.POINTER(ctypes.c_int64),                             # gap_sym
]
_loader._lib.get_initial_delta_.restype = None
_loader._lib.get_band_to_orb_delta.argtypes = [   # all three are built in Fortran order by the wrapper
    _loader.f_array(np.complex128),  # delta (out)
    _loader.f_array(np.complex128),  # init_delta
    _loader.f_array(np.complex128),  # uni
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nk, Norb
]
_loader._lib.get_band_to_orb_delta.restype = None
_loader._lib.remap_delta.argtypes = [
    _loader.c_array(np.complex128),  # delta (out)
    _loader.c_array(np.complex128),  # delta0
    _loader.c_array(np.float64),     # prt
    _loader.c_array(np.int64),       # iprm (inversion orbital permutation)
    _loader.c_array(np.int64),       # invk
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nkall, Nk
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nw, Norb
    ctypes.POINTER(ctypes.c_int64)                              # gap_sym
]
_loader._lib.remap_delta.restype = None


def linearized_eliashberg(chi: np.ndarray, Gk: np.ndarray, uni: np.ndarray, init_delta: np.ndarray,
                          Smat: np.ndarray, Cmat: np.ndarray, olist: np.ndarray, plist: np.ndarray,
                          kmap: np.ndarray, invk: np.ndarray, Nx: int, Ny: int, Nz: int,
                          temp: float, gap_sym: int, eps: float = 1.0e-5, itemax: int = 300,
                          arnoldi_m: int = 10, iperm: np.ndarray | None = None,
                          vph: np.ndarray | None = None,
                          overlap: np.ndarray | None = None, c4_map: np.ndarray | None = None,
                          c4_parity: int = 0) -> tuple[np.ndarray, float]:
    """
    @brief Solve the linearized Eliashberg gap equation (without SOC) to obtain the superconducting gap function.
    @param        chi: Irreducible susceptibility [Nchi, Nchi, Nw, Nk] complex128
    @param         Gk: Green's function on full k-grid [Norb, Norb, Nw, Nkall] complex128
    @param        uni: Eigenvector matrices [Nk, Norb, Norb] complex128
    @param init_delta: Initial gap function [Norb, Norb, Nw, Nkall] float64
    @param       Smat: Spin interaction matrix [Nchi, Nchi] float64
    @param       Cmat: Charge interaction matrix [Nchi, Nchi] float64
    @param      olist: Orbital-pair list of chi [Nchi, 2] int64 (1-based)
    @param      plist: Parity list for gap symmetry [Norb] float64
    @param       kmap: Full-to-reduced k-point mapping [Nkall] int64
    @param       invk: Inverse k-point mapping [Nkall] int64
    @param   Nx,Ny,Nz: k-grid dimensions
    @param       temp: Temperature in eV
    @param    gap_sym: Gap symmetry index (0=s, 1=dx2-y2, etc.)
    @param        eps: Convergence tolerance
    @param     itemax: Maximum number of iterations
    @param  arnoldi_m: Krylov subspace dimension (0 = power method, >0 = Arnoldi)
    @param      iperm: Orbital permutation of the inversion operator [Norb] int64.
                       None = identity, i.e. the diagonal-parity convention. Use
                       plibs.inversion_op() to obtain (plist, iperm) for multi-site cells.
    @param        vph: k-independent term added to the pairing interaction V_Delta(q, iv_j)
                       [Nchi, Nchi, Nw] float64 (j = 0: v = 0), in the channel gap_sym selects;
                       None = none.  plibs.epa_pairing_vertex builds the phonon one.
    @param    overlap: S(k) [Nk, Norb, Norb], or None for an orthogonal basis
    @param     c4_map: full-BZ index (0-based) of C4 k for every full-BZ point [Nkall] int64
                       (plibs.c4_kmap); needed only with c4_parity != 0
    @param  c4_parity: 0 (default) = largest eigenvalue.  +1 / -1 = largest eigenvalue whose
                       orbital trace Tr Delta(k, iw_0) is even / odd under C4 (A1g-like / B1g,B2g-like).
                       For models whose fitted hoppings break C4 slightly, where A1g and B1g are one
                       representation and the leading eigenvector need not be the channel wanted.
                       Arnoldi solver only (arnoldi_m > 0).  The seed (init_delta) must overlap the
                       requested branch: in an exactly C4-symmetric model a pure d seed never
                       leaves B1g, and the solver then warns and returns the largest eigenvalue.
    @return    delta: Linearized gap function [Norb, Norb, Nw, Nkall] complex128
    @return   lambda_eliash: Physical (largest) Eliashberg eigenvalue (>1 means T<Tc)
    """
    Norb, Nchi = len(Gk), len(Smat)
    Nkall, Nk, Nw = len(kmap), len(Gk[0, 0, 0]), len(Gk[0, 0])
    if c4_parity:
        if arnoldi_m <= 0:
            raise ValueError('c4_parity needs the Arnoldi solver (arnoldi_m > 0)')
        if c4_map is None or len(c4_map) != Nkall:
            raise ValueError('c4_parity needs c4_map with one entry per full-BZ k-point (plibs.c4_kmap)')
        c4map = np.ascontiguousarray(c4_map, dtype=np.int64) + 1   # Fortran is 1-based
    else:
        c4map = np.zeros(Nkall, dtype=np.int64)
    delta = np.zeros((Norb, Norb, Nw, Nk), dtype=np.complex128)
    lambda_out = ctypes.c_double(0.0)
    iprm = np.arange(Norb, dtype=np.int64) if iperm is None else np.asarray(iperm, dtype=np.int64)
    iprm = iprm + 1   # Fortran is 1-based
    # vph(Nw,Nchi,Nchi) in Fortran order is the C-order [Nchi, Nchi, Nw] array, vph[l, m, j] = vph(j, m, l)
    vph = np.zeros((Nchi, Nchi, Nw)) if vph is None else np.ascontiguousarray(vph, dtype=np.float64)
    if vph.shape != (Nchi, Nchi, Nw):
        raise ValueError(f'vph has shape {vph.shape}, expected {(Nchi, Nchi, Nw)}')
    if overlap is not None:
        ovlk, _ = _overlap_arg(np.empty((Nk, Norb, Norb), dtype=np.complex128), overlap)
        uni = np.ascontiguousarray(uni @ ovlk)
    _loader._lib.lin_eliash_v2(delta, chi, Gk, uni, init_delta, Smat, Cmat, vph, olist, plist, iprm, kmap, invk,
                            _loader.dbl(temp), _loader.dbl(eps), _loader.i64(Nkall),
                            _loader.i64(Nk), _loader.i64(Nw), _loader.i64(Nchi),
                            _loader.i64(Norb), _loader.i64(Nx), _loader.i64(Ny),
                            _loader.i64(Nz), _loader.i64(itemax), _loader.i64(gap_sym),
                            _loader.i64(arnoldi_m), c4map, _loader.i64(int(np.sign(c4_parity))),
                            ctypes.byref(lambda_out))
    return delta, lambda_out.value


def linearized_eliashberg_soc(chi: np.ndarray, Gk: np.ndarray, uni: np.ndarray, init_delta: np.ndarray,
                              Vmat: np.ndarray, sgnsig: np.ndarray, sgnsig2: np.ndarray, plist: np.ndarray,
                              slist: np.ndarray, olist: np.ndarray, kmap: np.ndarray, invk: np.ndarray,
                              invs: np.ndarray, invschi: np.ndarray, Nx: int, Ny: int, Nz: int, temp: float,
                              gap_sym: int, eps: float = 1.0e-4, itemax: int = 300,
                              arnoldi_m: int = 10,
                              overlap: np.ndarray | None = None) -> tuple[np.ndarray, float]:
    """
    @brief Solve the linearized Eliashberg gap equation with spin-orbit coupling (SOC).
    @param        chi: Irreducible susceptibility [Nchi, Nchi, Nw, Nk] complex128
    @param         Gk: Green's function on full k-grid [Norb, Norb, Nw, Nkall] complex128
    @param        uni: Eigenvector matrices [Nk, Norb, Norb] complex128
    @param init_delta: Initial gap function [Norb, Norb, Nw, Nkall] float64
    @param       Vmat: SOC interaction matrix [Nchi, Nchi] float64
    @param     sgnsig: Sign matrix for spin-spin product [Norb, Norb] float64
    @param    sgnsig2: Sign matrix for chi orbital mapping [Nchi, Nchi] float64
    @param      plist: Parity list for gap symmetry [Norb] float64
    @param      slist: Spin label list [Norb] int64
    @param      olist: Orbital-pair list of chi [Nchi, 2] int64 (1-based)
    @param       kmap: Full-to-reduced k-point mapping [Nkall] int64
    @param       invk: Inverse k-point mapping [Nkall] int64
    @param       invs: Inverse spin index mapping [Norb] int64
    @param    invschi: Inverse chi orbital mapping [Nchi] int64
    @param   Nx,Ny,Nz: k-grid dimensions
    @param       temp: Temperature in eV
    @param    gap_sym: Gap symmetry index
    @param        eps: Convergence tolerance
    @param     itemax: Maximum number of iterations
    @param  arnoldi_m: Krylov subspace dimension (0 = power method, >0 = Arnoldi)
    @param    overlap: S(k) [Nk, Norb, Norb], or None for an orthogonal basis
    @return     delta: Linearized gap function [Norb, Norb, Nw, Nkall] complex128
    @return   lambda_eliash: Physical (largest) Eliashberg eigenvalue (>1 means T<Tc)
    """
    Norb, Nchi = len(slist), len(Vmat)
    Nkall, Nk, Nw = len(kmap), len(Gk[0, 0, 0]), len(Gk[0, 0])
    delta = np.zeros((Norb, Norb, Nw, Nkall), dtype=np.complex128)
    lambda_out = ctypes.c_double(0.0)
    if overlap is not None:
        ovlk, _ = _overlap_arg(np.empty((Nk, Norb, Norb), dtype=np.complex128), overlap)
        uni = np.ascontiguousarray(uni @ ovlk)
    _loader._lib.lin_eliash_soc(delta, chi, Gk, uni, init_delta, Vmat, sgnsig, sgnsig2, plist, olist,
                                slist, kmap, invk, invs, invschi, _loader.dbl(temp),
                                _loader.dbl(eps), _loader.i64(Nkall), _loader.i64(Nk),
                                _loader.i64(Nw), _loader.i64(Nchi), _loader.i64(Norb),
                                _loader.i64(Nx), _loader.i64(Ny), _loader.i64(Nz),
                                _loader.i64(itemax), _loader.i64(gap_sym),
                                _loader.i64(arnoldi_m), ctypes.byref(lambda_out))
    return delta, lambda_out.value


def get_vdelta_nosym(chi: np.ndarray, Vmat: np.ndarray, olist: np.ndarray, slist: np.ndarray,
                     sw_dcsub: bool = False) -> np.ndarray:
    """
    @brief Turn chi0 (from get_chi0_nosym) into the interaction IN PLACE.
    The result does not depend on the pair momentum Q, so one call serves every Q of an FFLO scan.
    @param      chi: Irreducible susceptibility [Nchi, Nchi, Nw, Nkall] complex128 (overwritten)
    @param     Vmat: SOC-type interaction matrix [Nchi, Nchi] float64 (gen_Vmatrix / gen_Vmatrix_orb)
    @param    olist: Orbital-pair list of chi [Nchi, 2] int64 (1-based)
    @param    slist: Spin label of each spin-orbital [Norb] int64
    @param sw_dcsub: False (default) gives the pairing vertex V_Delta = -V/2 + V chi_RPA, which is
                     what the nosym Eliashberg solver needs.  True gives the self-energy vertex
                     V_sigma = -V + V chi_RPA - V_od chi0 V_od instead: same two channels as the
                     SOC code, since both are built from the same Vmat.  See get_V_soc_flex.
    @return     chi: The same array, now holding the interaction
    """
    Nchi, Nw, Nkall = len(chi), len(chi[0, 0]), len(chi[0, 0, 0])
    _loader._lib.get_vdelta_nosym(chi, Vmat, olist, slist, _loader.i64(Nkall), _loader.i64(Nw),
                                  _loader.i64(Nchi), ctypes.byref(ctypes.c_bool(sw_dcsub)))
    return chi


def linearized_eliashberg_nosym(Vdelta: np.ndarray, Gk: np.ndarray, init_delta: np.ndarray, Vmat: np.ndarray,
                                olist: np.ndarray, kmap: np.ndarray, Nx: int, Ny: int, Nz: int, temp: float,
                                iQ: tuple | np.ndarray = (0, 0, 0), eps: float = 1.0e-5, itemax: int = 300,
                                arnoldi_m: int = 30) -> tuple[np.ndarray, float]:
    """
    @brief Solve the linearized Eliashberg equation without any symmetry (no TRS/inversion, full BZ,
    spin-orbital basis) for pairs (k+Q,-k) with a fixed pair momentum Q on the k-mesh.
    No singlet/triplet projection is applied: the leading eigenvalue of the full kernel is returned.
    The transformed interaction is reused within this solve if its active blocks fit in
    PYRPA_NOSYM_CACHE_MB (default 512 MiB). Set it to 0 to keep only the block map.
    @param     Vdelta: Pairing interaction from get_vdelta_nosym [Nchi, Nchi, Nw, Nkall] complex128 (read only)
    @param         Gk: Green's function on the full k-grid [Norb, Norb, Nw, Nkall] complex128
    @param init_delta: Orbital-basis initial gap, frequency independent [Norb, Norb, Nkall] complex128
    @param       Vmat: SOC-type interaction matrix [Nchi, Nchi] float64
    @param      olist: Orbital-pair list of chi [Nchi, 2] int64 (1-based)
    @param       kmap: Integer mesh coordinates of each k-point [Nkall, 3] int64
    @param   Nx,Ny,Nz: k-grid dimensions
    @param       temp: Temperature in eV
    @param         iQ: Pair momentum in integer mesh units, Q=(iQ0/Nx, iQ1/Ny, iQ2/Nz); (0,0,0)=uniform pairing
    @param        eps: Convergence tolerance
    @param     itemax: Maximum number of iterations (power method)
    @param  arnoldi_m: Krylov subspace dimension (0 = power method, >0 = Arnoldi). A small leading
                       eigenvalue may need m >~ 60 for 1e-6 accuracy.
    @return     delta: Linearized gap function [Norb, Norb, Nw, Nkall] complex128 (w_n > 0)
    @return lambda_eliash: Physical (largest real part) Eliashberg eigenvalue (>1 means T<Tc)
    """
    delta, lambdas, _ = linearized_eliashberg_nosym_scan(Vdelta, Gk, init_delta, Vmat, olist, kmap, Nx, Ny, Nz,
                                                         temp, [iQ], eps, itemax, arnoldi_m)
    return delta, float(lambdas[0])


def linearized_eliashberg_nosym_scan(Vdelta: np.ndarray, Gk: np.ndarray, init_delta: np.ndarray, Vmat: np.ndarray,
                                    olist: np.ndarray, kmap: np.ndarray, Nx: int, Ny: int, Nz: int, temp: float,
                                    qlist: list | np.ndarray, eps: float = 1.0e-5, itemax: int = 300,
                                    arnoldi_m: int = 30, sw_detail: bool = False, branch: int = 0,
                                    slist: np.ndarray | None = None, invs: np.ndarray | None = None) -> tuple:
    """
    @brief Solve on the full BZ for a list of pair momenta sharing the same transformed interaction.
    Each solve starts from init_delta. The cache is local to this call and bounded by PYRPA_NOSYM_CACHE_MB.
    @param     Vdelta: Pairing interaction from get_vdelta_nosym [Nchi, Nchi, Nw, Nkall] complex128 (read only)
    @param         Gk: Green's function on the full k-grid [Norb, Norb, Nw, Nkall] complex128
    @param init_delta: Orbital-basis initial gap, frequency independent [Norb, Norb, Nkall] complex128
    @param       Vmat: SOC-type interaction matrix [Nchi, Nchi] float64
    @param      olist: Orbital-pair list of chi [Nchi, 2] int64 (1-based)
    @param       kmap: Integer mesh coordinates of each k-point [Nkall, 3] int64
    @param   Nx,Ny,Nz: k-grid dimensions
    @param       temp: Temperature in eV
    @param      qlist: Pair momenta in integer mesh units [Nq, 3] int64
    @param        eps: Convergence tolerance
    @param     itemax: Maximum number of iterations (power method)
    @param  arnoldi_m: Krylov subspace dimension (0 = power method, >0 = Arnoldi)
    @param  sw_detail: also return the dict described below
    @param     branch: 0 = largest Re(lambda) of the whole kernel; 1 / -1 = largest Re(lambda) whose gap has
                       more than 1/4 of its weight in the even-frequency spin singlet / triplet (Arnoldi
                       only; needs slist, invs). 1/4 keeps a pair of solutions merged by the field
    @param slist, invs: Spin label and 1-based opposite-spin partner of each spin-orbital [Norb] int64
    @return     delta: Gap function at the first maximum of lambdas [Norb, Norb, Nw, Nkall] complex128 (w_n > 0)
    @return   lambdas: Physical Eliashberg eigenvalue of each Q in input order [Nq] float64
    @return     ibest: Zero-based index of the first maximum in lambdas
    @return    detail: (sw_detail only) 'lambda' [Nq] complex128, 'residual' |A.x-lambda*x| [Nq] and
                       'gap' at the lowest w_n of every Q [Nq, Norb, Norb, Nkall] complex128. The kernel
                       is not Hermitian: without TRS two solutions can merge into a complex pair, whose
                       real part must not be read as a transition criterion.
    """
    qlist = np.ascontiguousarray(qlist, dtype=np.int64)
    if qlist.ndim != 2 or qlist.shape[1] != 3 or len(qlist) == 0:
        raise ValueError('linearized_eliashberg_nosym_scan: qlist must contain at least one three-component '
                         'pair momentum')
    if arnoldi_m <= 0 and itemax <= 0:
        raise ValueError('linearized_eliashberg_nosym_scan: the power method needs at least one iteration')
    olist = np.asfortranarray(olist, dtype=np.int64)
    Norb, ncol, Nw, Nkall = Gk.shape
    Nchi = len(olist)
    init = np.ascontiguousarray(init_delta, dtype=np.complex128)
    if Norb != ncol or min(Norb, Nw, Nchi) <= 0 or init.shape != (Norb, Norb, Nkall):
        raise ValueError('linearized_eliashberg_nosym_scan: init_delta and Gk must use the same spin-orbitals '
                         'and k-points')
    if olist.shape != (Nchi, 2) or Vmat.shape != (Nchi, Nchi) or Vdelta.shape != (Nchi, Nchi, Nw, Nkall):
        raise ValueError('linearized_eliashberg_nosym_scan: inconsistent interaction and orbital-pair dimensions')
    if min(Nx, Ny, Nz) <= 0 or Nkall != Nx*Ny*Nz or kmap.shape != (Nkall, 3):
        raise ValueError('linearized_eliashberg_nosym_scan: Gk and kmap must be on the full mesh')
    if np.any(kmap < 0) or np.any(kmap >= (Nx, Ny, Nz)) or np.any(olist < 1) or np.any(olist > Norb):
        raise ValueError('linearized_eliashberg_nosym_scan: kmap or olist index out of range')
    if branch == 0:
        slist, invs = np.ones(Norb, dtype=np.int64), np.arange(1, Norb+1, dtype=np.int64)
    elif slist is None or invs is None or len(slist) != Norb or len(invs) != Norb or arnoldi_m <= 0:
        raise ValueError('linearized_eliashberg_nosym_scan: following a channel needs the Arnoldi solver and '
                         'slist, invs of every spin-orbital')
    slist = np.ascontiguousarray(slist, dtype=np.int64)
    invs = np.ascontiguousarray(invs, dtype=np.int64)
    if np.any(invs < 1) or np.any(invs > Norb):
        raise ValueError('linearized_eliashberg_nosym_scan: invs index out of range')
    delta = np.empty_like(Gk, dtype=np.complex128, order='C')
    lambdas = np.zeros(len(qlist), dtype=np.complex128)
    resid = np.zeros(len(qlist), dtype=np.float64)
    gaps = np.zeros((len(qlist), Norb, Norb, Nkall), dtype=np.complex128)
    ibest = ctypes.c_int64()
    _loader._lib.lin_eliash_nosym_scan_v2(delta, Vdelta, Gk, init, Vmat, olist, kmap, qlist, _loader.dbl(temp),
                                       _loader.dbl(eps), _loader.i64(Nkall), _loader.i64(Nw), _loader.i64(Nchi),
                                       _loader.i64(Norb), _loader.i64(Nx), _loader.i64(Ny), _loader.i64(Nz),
                                       _loader.i64(itemax), _loader.i64(arnoldi_m), _loader.i64(len(qlist)),
                                       _loader.i64(branch), slist, invs,
                                       lambdas, resid, gaps, ctypes.byref(ibest))
    if sw_detail:
        return delta, lambdas.real.copy(), ibest.value-1, {'lambda': lambdas, 'residual': resid, 'gap': gaps}
    return delta, lambdas.real.copy(), ibest.value-1


def gap_norms_nosym(delta: np.ndarray, kmap: np.ndarray, slist: np.ndarray, Nx: int, Ny: int, Nz: int,
                    iQ: tuple | np.ndarray = (0, 0, 0)) -> np.ndarray:
    """
    @brief Squared gap norms on the full BZ using only fermion exchange for negative frequencies.
    @param   delta: Positive-frequency gap [Norb, Norb, Nw, Nkall] complex128
    @param    kmap: Integer mesh coordinates [Nkall, 3] int64
    @param   slist: Spin label of each orbital [Norb] int64
    @param Nx,Ny,Nz: k-grid dimensions
    @param      iQ: Pair momentum in integer mesh units
    @return  norms: Total, even-frequency, odd-frequency and equal-spin squared norms
    """
    delta = np.ascontiguousarray(delta, dtype=np.complex128)
    kmap = np.ascontiguousarray(kmap, dtype=np.int64)
    slist = np.ascontiguousarray(slist, dtype=np.int64)
    iQ = np.ascontiguousarray(iQ, dtype=np.int64)
    Norb, ncol, Nw, Nkall = delta.shape
    mesh = (Nx, Ny, Nz)
    if Norb != ncol or slist.shape != (Norb,) or iQ.shape != (3,):
        raise ValueError('gap_norms_nosym: delta must be square, with one spin label per orbital and a 3-vector iQ')
    if min(mesh) <= 0 or Nkall != Nx*Ny*Nz or kmap.shape != (Nkall, 3):
        raise ValueError('gap_norms_nosym: delta and kmap must be on the full mesh')
    if np.any(kmap < 0) or np.any(kmap >= mesh):
        raise ValueError('gap_norms_nosym: kmap coordinates outside the mesh')
    norms = np.empty(4, dtype=np.float64)
    _loader._lib.gap_norms_nosym(norms, delta, kmap, slist, iQ, _loader.i64(Norb), _loader.i64(Nkall),
                                _loader.i64(Nw), _loader.i64(Nx), _loader.i64(Ny), _loader.i64(Nz))
    return norms


def conv_delta_orb_to_band_nosym(delta: np.ndarray, uni: np.ndarray, kmap: np.ndarray, Nx: int, Ny: int, Nz: int,
                                 iQ: tuple | np.ndarray = (0, 0, 0)) -> np.ndarray:
    """
    @brief Convert the lowest-w_n gap to the band basis without symmetry: Delta_band(k) = U^+(k+Q) Delta(k) U^*(-k).
    Row n is band n at k+Q, column n' is band n' at -k.
    @param   delta: Gap function in orbital basis [Norb, Norb, Nw, Nkall] complex128
    @param     uni: Eigenvector matrices on the full k-grid [Nkall, Norb, Norb] complex128
    @param    kmap: Integer mesh coordinates of each k-point [Nkall, 3] int64
    @param Nx,Ny,Nz: k-grid dimensions
    @param      iQ: Pair momentum in integer mesh units
    @return deltab: Gap function in band basis [Norb, Norb, Nkall] complex128
    """
    Nkall, Nw, Norb = len(kmap), len(delta[0, 0]), len(delta)
    deltab = np.zeros((Norb, Norb, Nkall), dtype=np.complex128)
    _loader._lib.conv_delta_orb_to_band_nosym(deltab, delta, uni, kmap, np.asarray(iQ, dtype=np.int64),
                                              _loader.i64(Norb), _loader.i64(Nkall), _loader.i64(Nw),
                                              _loader.i64(Nx), _loader.i64(Ny), _loader.i64(Nz))
    return deltab


def nonlinear_eliashberg(delta_init: np.ndarray, Gk: np.ndarray, hamk: np.ndarray,
                         Smat: np.ndarray, Cmat: np.ndarray,
                         olist: np.ndarray, plist: np.ndarray, kmap: np.ndarray,
                         invk: np.ndarray, mu: float, temp: float, gap_sym: int,
                         Nx: int, Ny: int, Nz: int,
                         sw_sigma: bool = False, sw_Vconst: bool = False, eps: float = 1.0e-4,
                         itemax: int = 100, m_diis: int = 5,
                         gap_min: float = 1.0e-2,
                         sw_amp_newton: bool = True, iperm: np.ndarray | None = None,
                         sub_sigma: int = 1, pp: float = 0.3,
                         overlap: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """
    @brief Solve the non-linear FLEX-Eliashberg self-consistency loop (no SOC).
    Iteratively updates the gap Δ, normal/anomalous Green's functions G/F,
    irreducible χ_0_S = χ^GG + χ^FF, χ_0_C = χ^GG - χ^FF, and the FLEX
    vertices V_σ, V_Δ. Pulay/DIIS extrapolation is used for Δ mixing
    (linear mixing pp=0.3 falls back when m_diis<=1 or for the first iteration).
    Convergence: |Δ_new - Δ|_∞ / |Δ|_∞ < eps.

    @param    delta_init: Initial gap function [Norb, Norb, Nw, Nk] complex128.
                          Caller is responsible for providing a non-zero initial Δ.
                          Recommended sources:
                            - flibs.get_initial_delta(...) for a symmetry-adapted seed
                            - a converged linearized_eliashberg() output (scaled to a
                              physical magnitude, e.g. ~1.764·T) for a fast start
                          If the array is C-contiguous complex128 it is modified in place;
                          otherwise a contiguous copy is created.
    @param            Gk: Initial normal Green's function [Norb, Norb, Nw, Nk] complex128
                          (typically from flibs.gen_Green0 or a converged normal-state solution)
    @param          hamk: k-space Hamiltonian [Nk, Norb, Norb] complex128
    @param          Smat: Spin interaction matrix [Nchi, Nchi] float64
    @param          Cmat: Charge interaction matrix [Nchi, Nchi] float64
    @param         olist: Orbital index pairs for chi [Nchi, 2] int64
    @param         plist: Parity factors per orbital [Norb] float64
    @param          kmap: Full k-grid to irreducible-grid mapping [Nkall, 3] int64
    @param          invk: Inverse k-point list [Nkall, 3] int64
    @param            mu: Chemical potential in eV
    @param          temp: Temperature in eV
    @param       gap_sym: Gap symmetry (>=0 singlet, <0 triplet)
    @param      Nx,Ny,Nz: k-grid dimensions
    @param      sw_sigma: Include FLEX self-energy correction in the dressed G_0 (default False)
    @param     sw_Vconst: Use constant pairing interaction instead of FLEX vertices (default False)
    @param           eps: Convergence threshold on |Δ_new-Δ|/|Δ|
    @param        itemax: Maximum SCF iterations
    @param        m_diis: DIIS history length (m_diis<=1 → linear mixing only; default 5)
    @param       gap_min: Gap-collapse cutoff as a fraction of the initial |Δ|max (default 1e-2).
                          The loop stops early once |Δ|max falls below gap_min·|Δ_init|max,
                          i.e. the gap is decaying toward the trivial solution (T >= Tc).
                          Set gap_min<=0 to disable the early stop.
    @param sw_amp_newton: Enable the amplitude accelerator with adaptive anchoring (default True).
                        Near the bifurcated SC fixed point the slow mode is the gap amplitude.
                        The gap shape is anchored to the (normalized) seed eigenvector v0 (Δ=a·v0),
                        which suppresses drift onto the unphysical negative eigenmode; the v0-
                        projected gain g(a)=@<v0,M[a v0]@>/a follows the pitchfork form g(a)=λ0-c·a²,
                        and the amplitude is solved by the cubic root a*=sqrt((λ0-1)/c) (Phase 1).
                        Once |g-1|<2% it switches to DIIS to relax the shape (Phase 2), and after a
                        few polish steps re-anchors v0 to the relaxed shape and re-solves a
                        (adaptive anchoring), alternating until converged. Set False to use plain
                        DIIS/linear mixing throughout (uses m_diis).
    @param         iperm: orbital permutation of the inversion operator (None = identity)
    @param     sub_sigma: static part taken off Sigma after each update (sw_sigma), as in mkself: 0 none,
                          1 the Hermitian part of Sigma(k, iw_0) (default).  mu is fixed in this loop, so
                          without it the Hartree-Fock-like shift of Sigma moves the bands against mu and
                          changes the filling (the gap can then vanish for that reason alone).
    @param            pp: linear mixing rate of Delta (also the DIIS fallback) and of Sigma (sw_sigma); default
                          0.3.  Near a strongly coupled
                          solution the map has a large negative eigenvalue mu along the gap amplitude and
                          linear mixing converges only for pp < 2/(1-mu); if the residual decreases and then
                          grows again with an oscillating gap amplitude, lower pp (0.1-0.2).
    @param       overlap: S(k) [Nk, Norb, Norb], or None for an orthogonal basis
    @raise RuntimeError: the iteration diverged (non-finite Delta); nothing it holds is a solution.
                         Reaching itemax without convergence only prints a warning.
    @return      delta: Converged gap function [Norb, Norb, Nw, Nk] complex128
                        (same array as delta_init when contiguous; otherwise a new copy)
    @return     sigmak: FLEX self-energy [Norb, Norb, Nw, Nk] complex128
                        (zero array when sw_sigma=False)
    """
    if delta_init.dtype != np.complex128 or not delta_init.flags['C_CONTIGUOUS']:
        delta = np.ascontiguousarray(delta_init, dtype=np.complex128)
    else:
        delta = delta_init
    Norb, _, Nw, Nk = delta.shape
    Nkall, Nchi = len(kmap), len(Smat)
    sigmak = np.zeros((Norb, Norb, Nw, Nk), dtype=np.complex128)
    iprm = np.arange(Norb, dtype=np.int64) if iperm is None else np.asarray(iperm, dtype=np.int64)
    iprm = iprm + 1   # Fortran is 1-based
    status = ctypes.c_int64()
    ovlk, nonorth = _overlap_arg(hamk, overlap)
    _loader._lib.eliashberg(delta, sigmak, Gk, hamk, Smat, Cmat, olist, plist, iprm, kmap, invk, _loader.dbl(mu),
                            _loader.dbl(temp), _loader.dbl(eps), _loader.i64(Nkall), _loader.i64(Nk), _loader.i64(Nw),
                            _loader.i64(Nchi), _loader.i64(Norb), _loader.i64(Nx), _loader.i64(Ny), _loader.i64(Nz),
                            _loader.i64(itemax), _loader.i64(gap_sym), ctypes.byref(ctypes.c_bool(sw_sigma)),
                            ctypes.byref(ctypes.c_bool(sw_Vconst)), _loader.i64(m_diis), _loader.dbl(gap_min),
                            ctypes.byref(ctypes.c_bool(sw_amp_newton)), _loader.i64(sub_sigma), _loader.dbl(pp),
                            ctypes.byref(status), ovlk, ctypes.byref(ctypes.c_bool(nonorth)))
    if status.value == 3:
        raise RuntimeError('nonlinear_eliashberg diverged (non-finite Delta); try a smaller pp (0.1-0.2)')
    if status.value == 2:
        print(f'Warning: nonlinear_eliashberg did not converge in itemax = {itemax} iterations', flush=True)
    return delta, sigmak


def conv_delta_orb_to_band(delta: np.ndarray, uni: np.ndarray, invk: np.ndarray,
                           plist: np.ndarray, gap_sym: int | str | None, iperm: np.ndarray | None = None) -> np.ndarray:
    """
    @brief Convert the superconducting gap function from orbital basis to band basis (without SOC).
    @param   delta: Gap function in orbital basis [Norb, Norb, Nw, Nkall] complex128
    @param     uni: Eigenvector matrices [Nk, Norb, Norb] complex128
    @param    invk: Inverse k-point mapping [Nkall] int64
    @param   plist: Parity list for gap symmetry [Norb] float64
    @param gap_sym: Gap symmetry index
    @param   iperm: orbital permutation of the inversion operator (None = identity)
    @return deltab: Gap function in band basis [Norb, Norb, Nkall] complex128
    """
    Nkall, Nk, Nw, Norb = len(invk), len(uni), len(delta[0, 0]), len(delta)
    deltab = np.zeros((Norb, Norb, Nkall), dtype=np.complex128)
    iprm = np.arange(Norb, dtype=np.int64) if iperm is None else np.asarray(iperm, dtype=np.int64)
    iprm = iprm + 1   # Fortran is 1-based
    _loader._lib.conv_delta_orb_to_band(deltab, delta, uni, plist, iprm, invk, _loader.i64(Norb),
                                        _loader.i64(Nkall), _loader.i64(Nk),
                                        _loader.i64(Nw), _loader.i64(gap_sym))
    return deltab


def conv_delta_orb_to_band_soc(delta: np.ndarray, uni: np.ndarray, invk: np.ndarray,
                               invs: np.ndarray, slist: np.ndarray, gap_sym: int = 1) -> np.ndarray:
    """
    @brief Convert the superconducting gap function from orbital basis to band basis with SOC.
    Each band is paired with its Kramers partner; for a triplet (gap_sym<0, except -10) the d_z
    (Sz=0) component is returned, matching the triplet seed of linearized_eliashberg_soc.
    @param   delta: Gap function in orbital basis [Norb, Norb, Nw, Nkall] complex128
    @param     uni: Eigenvector matrices [Nk, Norb, Norb] complex128
    @param    invk: Inverse k-point mapping [Nkall] int64
    @param    invs: Inverse spin index mapping [Norb] int64
    @param   slist: Spin-orbit label for each orbital [Norb] int64
    @param gap_sym: Gap symmetry index; its sign selects singlet/triplet (default 1 = singlet)
    @return deltab: Gap function in band basis [Norb, Norb, Nkall] complex128
    """
    Nkall, Nk, Nw, Norb = len(invk), len(uni), len(delta[0, 0]), len(delta)
    deltab = np.zeros((Norb, Norb, Nkall), dtype=np.complex128)
    _loader._lib.conv_delta_orb_to_band_soc(deltab, delta, uni, invk, invs, slist, _loader.i64(Norb),
                                            _loader.i64(Nkall), _loader.i64(Nk), _loader.i64(Nw),
                                            _loader.i64(gap_sym))
    return deltab


def gen_Fk(Gk: np.ndarray, delta: np.ndarray, invk: np.ndarray) -> np.ndarray:
    """
    @brief Generate the anomalous Green's function Fk from G and delta (without SOC).
    @param     Gk: Normal Green's function [Norb, Norb, Nw, Nk] complex128
    @param  delta: Anomalous self-energy [Norb, Norb, Nw, Nkall] complex128
    @param   invk: Inverse k-point mapping [Nkall] int64
    @return    Fk: Anomalous Green's function [Norb, Norb, Nw, Nk] complex128
    """
    Nk, Nw, Norb = len(Gk[0, 0, 0]), len(delta[0, 0]), len(delta)
    Fk = np.zeros((Norb, Norb, Nw, Nk), dtype=np.complex128)
    _loader._lib.mkfk_trs_nsoc_(Fk, Gk, delta, _loader.i64(Nk), _loader.i64(Nw), _loader.i64(Norb))
    return Fk


def gen_Fk_soc(Gk: np.ndarray, delta: np.ndarray, invk: np.ndarray, invs: np.ndarray,
               slist: np.ndarray, gap_sym: int) -> np.ndarray:
    """
    @brief Generate the anomalous Green's function Fk from G and delta with SOC.
    @param     Gk: Normal Green's function [Norb, Norb, Nw, Nk] complex128
    @param  delta: Anomalous self-energy [Norb, Norb, Nw, Nkall] complex128
    @param   invk: Inverse k-point mapping [Nkall] int64
    @param   invs: Inverse spin index mapping [Norb] int64
    @param  slist: Spin-orbit label for each orbital [Norb] int64
    @param gap_sym: Gap symmetry index
    @return    Fk: Anomalous Green's function [Norb, Norb, Nw, Nkall] complex128
    """
    Nkall, Nk, Nw, Norb = len(invk), len(Gk[0, 0, 0]), len(delta[0, 0]), len(delta)
    Fk = np.zeros((Norb, Norb, Nw, Nkall), dtype=np.complex128)
    sgnsig = np.array([slist]).T.dot(np.array([slist])).astype(np.float64)
    idk = np.arange(1, Nkall + 1, dtype=np.int64)   # delta given on the full BZ: identity storage
    ipk = np.zeros(Nkall, dtype=np.int64)
    _loader._lib.mkfk_trs_soc_(Fk, Gk, delta, sgnsig, slist, invk, invs, idk, ipk, _loader.i64(Nkall),
                               _loader.i64(Nk), _loader.i64(Nkall), _loader.i64(Nw), _loader.i64(Norb),
                               _loader.i64(gap_sym))
    return Fk


def get_initial_delta(init_delta: np.ndarray, uni: np.ndarray, kmap: np.ndarray,
                      invk: np.ndarray, Nw: int, gap_sym: int) -> np.ndarray:
    """
    @brief Convert a band-basis initial gap function into an orbital-basis gap function,
    broadcast over Matsubara frequencies, and normalize.
    Applies U * diag(init_delta) * U† at each k-point, then normalises by the total norm.
    @param  init_delta: Band-basis initial gap amplitudes [Norb, Nk] float64
                        (matches get_initial_gap output; C-order [Norb,Nk] == Fortran dimension(Nk,Norb))
    @param         uni: Eigenvector matrices [Nk, Norb, Norb] complex128
    @param        kmap: Full k-grid to irreducible k-point mapping [Nkall, 3] int64
    @param        invk: Inverse k-point list [Nkall, 3] int64
    @param          Nw: Number of Matsubara frequency points
    @param     gap_sym: Gap symmetry index (0=s-wave diagonal, >0=singlet, <0=triplet)
    @return      delta: Orbital-basis gap function [Norb, Norb, Nw, Nk] complex128
    """
    Norb, Nk = init_delta.shape
    Nkall = len(kmap)
    delta = np.zeros((Norb, Norb, Nw, Nk), dtype=np.complex128)
    _loader._lib.get_initial_delta_(delta, init_delta, uni, kmap, invk, _loader.i64(Nkall), _loader.i64(Nk),
                                    _loader.i64(Nw), _loader.i64(Norb), _loader.i64(gap_sym))
    return delta


def get_band_to_orb_delta(init_delta: np.ndarray, uni: np.ndarray,
                          overlap: np.ndarray | None = None) -> np.ndarray:
    """
    @brief Transform the gap function from band-diagonal representation to orbital basis.
    The eigenvector matrices returned by get_eig/get_eigs are stored as row-eigenvectors,
    i.e. U(k) H(k) = E(k) U(k), and the orbital-basis pairing matrix is
    delta_orb(k) = U(k)^dagger * diag(delta_n(k)) * U(k),
    the form for which the BdG matrix of mkBdGhamk splits into the bands.
    In a non-orthogonal basis U is S-orthonormal and the covariant gap S delta_orb S is returned.
    @param init_delta: Band-diagonal gap amplitudes [Norb, Nk] complex128
                       (C-order [Norb, Nk] == Fortran dimension(Nk, Norb))
    @param       uni: Row-eigenvector matrices [Nk, Norb, Norb] complex128
    @param   overlap: overlap S(k) [Nk, Norb, Norb], or None for an orthogonal basis
    @return    delta: Gap function in orbital basis [Nk, Norb, Norb] complex128
                      (same layout as hamk from gen_ham; matches mkBdGhamk delta argument)
    """
    Norb, Nk = init_delta.shape
    # Fortran routine expects init_delta(Nk,Norb), uni(Norb,Norb,Nk),
    # and returns delta(Norb,Norb,Nk).
    init_delta_f = np.asfortranarray(init_delta.T)
    uni_f = np.asfortranarray(np.transpose(uni, (1, 2, 0)))
    delta_f = np.zeros((Norb, Norb, Nk), dtype=np.complex128, order='F')
    _loader._lib.get_band_to_orb_delta(delta_f, init_delta_f, uni_f, _loader.i64(Nk), _loader.i64(Norb))
    delta = np.ascontiguousarray(np.transpose(delta_f, (2, 0, 1)))
    if overlap is not None:
        delta = np.ascontiguousarray(overlap @ delta @ overlap)
    return delta


def remap_gap(delta0: np.ndarray, plist: np.ndarray, invk: np.ndarray, gap_sym: int | str | None,
              iperm: np.ndarray | None = None) -> np.ndarray:
    """
    @brief Remap the anomalous self-energy from the reduced k-grid to the full k-grid applying gap symmetry.
    @param  delta0: Anomalous self-energy on reduced k-grid [Norb, Norb, Nw, Nk] complex128
    @param   plist: Parity list for gap symmetry [Norb] float64
    @param    invk: Inverse k-point mapping [Nkall] int64
    @param gap_sym: Gap symmetry index
    @param   iperm: orbital permutation of the inversion operator (None = identity)
    @return  delta: Anomalous self-energy on full k-grid [Norb, Norb, Nw, Nkall] complex128
    """
    if delta0.ndim != 4:
        raise ValueError(f'remap_gap: delta0 must be [Norb, Norb, Nw, Nk], got shape {delta0.shape} '
                         '(slice a single frequency as delta0[:, :, :1, :], not delta0[:, :, 0, :])')
    delta0 = np.ascontiguousarray(delta0, dtype=np.complex128)
    Nkall, Nk, Norb = len(invk), len(delta0.T), len(plist)
    Nw = delta0.shape[2]
    delta = np.zeros((Norb, Norb, Nw, Nkall), dtype=np.complex128)
    iprm = np.arange(Norb, dtype=np.int64) if iperm is None else np.asarray(iperm, dtype=np.int64)
    iprm = iprm + 1   # Fortran is 1-based
    _loader._lib.remap_delta(delta, delta0, plist, iprm, invk, _loader.i64(Nkall), _loader.i64(Nk),
                             _loader.i64(Nw), _loader.i64(Norb), _loader.i64(gap_sym))
    return delta
