import ctypes
import numpy as np
from . import _kernels
import libs.flibs._loader as _loader

# Public API of this submodule; keeps `from ._x import *` in __init__.py from
# re-exporting numpy, scipy, ctypes and the sibling packages imported above.
__all__ = [
    'gen_imp_ham', 'gen_bdg_ham', 'dft_imp_ham', 'get_imp_spectrum', 'solve_cpa'
]

# --- ctypes signatures: set once at import.
# All Fortran entry points are subroutines, so restype is always None.
_loader._lib.gen_imp_ham.argtypes = [
    _loader.c_array(np.complex128),  # ham_imp (out)
    _loader.c_array(np.complex128),  # ham_r
    _loader.c_array(np.float64),     # rvec
    _loader.c_array(np.complex128),  # ham_i
    _loader.c_array(np.complex128),  # ham_ri
    _loader.c_array(np.int64),       # imp_list
    _loader.c_array(np.float64),     # rlist
    ctypes.POINTER(ctypes.c_double),                            # eps
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nimp, Nsite
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64)            # Nr, Norb
]
_loader._lib.gen_imp_ham.restype = None
_loader._lib.gen_bdg_ham.argtypes = [
    _loader.f_array(np.complex128),  # ham_bdg (out)
    _loader.f_array(np.complex128),  # ham_imp
    _loader.f_array(np.complex128),  # gap_imp
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64)            # Nsite, Norb
]
_loader._lib.gen_bdg_ham.restype = None
_loader._lib.get_dft_imp_ham.argtypes = [
    _loader.c_array(np.complex128),  # ham_k (out)
    _loader.c_array(np.complex128),  # ham_imp
    _loader.c_array(np.float64),     # klist
    _loader.c_array(np.float64),     # rlist
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nk, Nsite
    ctypes.POINTER(ctypes.c_int64)                              # Norb
]
_loader._lib.get_dft_imp_ham.restype = None
_loader._lib.get_spectrum_spaghetti.argtypes = [
    _loader.c_array(np.complex128),  # spa (out)
    _loader.c_array(np.complex128),  # uni
    _loader.c_array(np.float64),     # eigs
    _loader.c_array(np.float64),     # klist
    _loader.c_array(np.float64),     # rlist
    _loader.c_array(np.float64),     # wlist
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nw, Nk
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nsite, Norb
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)          # mu, eta
]
_loader._lib.get_spectrum_spaghetti.restype = None
_loader._lib.solve_cpa_array.argtypes = [
    _loader.c_array(np.complex128),  # sigma_cpa_w (inout)
    _loader.c_array(np.complex128),  # hamk
    _loader.c_array(np.complex128),  # VA
    _loader.c_array(np.complex128),  # VB
    ctypes.POINTER(ctypes.c_double),                            # x
    _loader.c_array(np.complex128),  # zlist
    ctypes.POINTER(ctypes.c_double),                            # pp
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nk, Norb
    ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),           # Nw, maxiter
    ctypes.POINTER(ctypes.c_double)                             # tol
]
_loader._lib.solve_cpa_array.restype = None


def gen_imp_ham(rvec: np.ndarray, ham_r: np.ndarray, ham_i: np.ndarray, ham_ri: np.ndarray,
                rlist: np.ndarray, imp_list: np.ndarray, eps: float = 1.0e-5) -> np.ndarray:
    """
    @brief Construct the real-space supercell Hamiltonian for a host crystal with embedded impurities.
    @param     rvec: Real-space displacement vectors [Nr, 3] float64
    @param    ham_r: Host-host hopping blocks H_rr(R) [Nr, Norb, Norb] complex128
    @param    ham_i: Impurity-impurity hopping blocks H_ii(R) [Nr, Norb, Norb] complex128
    @param   ham_ri: Cross-species hopping blocks H_ri(R) [Nr, Norb, Norb] complex128
    @param    rlist: Site positions in fractional coords [Nsite, 3] float64
    @param imp_list: 0-based impurity site indices [Nimp] int64
    @param      eps: Small tolerance for R-vector matching
    @return ham_imp: Impurity Hamiltonian [Norb*Nsite, Norb*Nsite] complex128
    """
    Nr, Nimp, Nsite = len(rvec), len(imp_list), len(rlist)
    Norb = ham_r.shape[1]
    ham_imp = np.zeros((Norb * Nsite, Norb * Nsite), dtype=np.complex128)
    _loader._lib.gen_imp_ham(ham_imp, ham_r, rvec, ham_i, ham_ri, imp_list, rlist, _loader.dbl(eps),
                             _loader.i64(Nimp), _loader.i64(Nsite),
                             _loader.i64(Nr), _loader.i64(Norb))
    return ham_imp


def gen_bdg_ham(ham: np.ndarray, gap: np.ndarray, Norb: int = 1) -> np.ndarray:
    """
    @brief Real-space Bogoliubov-de Gennes matrix [[H, D], [D^+, -H*]] of a supercell in the basis
    (c_up, c^+_down), for a spin-independent H.  Passed in Fortran order: a C-ordered buffer would
    silently exchange D and D^+.
    @param  ham: supercell Hamiltonian with mu subtracted [N, N], N = Norb*Nsite
    @param  gap: gap D_ij = Delta(i up, j down) [N, N]
    @param Norb: orbitals per site
    @return ham_bdg: [2N, 2N] complex128, Fortran-ordered
    """
    N = len(ham)
    if np.shape(ham) != (N, N) or np.shape(gap) != (N, N) or N % Norb:
        raise ValueError(f'gen_bdg_ham: H {np.shape(ham)} and gap {np.shape(gap)} must be square of the same '
                         f'size, a multiple of Norb={Norb}')
    ham_bdg = np.empty((2*N, 2*N), dtype=np.complex128, order='F')
    _loader._lib.gen_bdg_ham(ham_bdg, np.asfortranarray(ham, dtype=np.complex128),
                             np.asfortranarray(gap, dtype=np.complex128), _loader.i64(N//Norb), _loader.i64(Norb))
    return ham_bdg


def dft_imp_ham(ham_imp: np.ndarray, klist: np.ndarray, rlist: np.ndarray) -> np.ndarray:
    """
    @brief Fourier-transform the real-space impurity Hamiltonian to k-space.
    @param  ham_imp: Real-space impurity Hamiltonian [Norb*Nsite, Norb*Nsite] complex128
    @param    klist: k-point list [Nk, 3] float64
    @param    rlist: Impurity site positions [Nsite] float64
    @return   ham_k: k-space impurity Hamiltonian [Norb*Nk, Norb*Nk] complex128
    """
    Nk, Nsite = len(klist), len(rlist)
    Norb = int(len(ham_imp) / Nsite)
    ham_k = np.zeros((Norb * Nk, Norb * Nk), dtype=np.complex128)
    _loader._lib.get_dft_imp_ham(ham_k, ham_imp, klist, rlist, _loader.i64(Nk),
                                 _loader.i64(Nsite), _loader.i64(Norb))
    return ham_k


def get_imp_spectrum(uni: np.ndarray, eigs: np.ndarray, mu: float, wlist: np.ndarray,
                     klist: np.ndarray, rlist: np.ndarray, eta: float = 1.0e-3) -> np.ndarray:
    """
    @brief Compute the k- and frequency-resolved impurity spectral function A(k, w).
    @param     uni: Eigenvectors of the impurity Hamiltonian [Norb*Nsite, Norb*Nsite] complex128
    @param    eigs: Eigenvalues of the impurity Hamiltonian [Norb*Nsite] float64
    @param      mu: Chemical potential in eV
    @param   wlist: Real-frequency mesh [Nw] float64
    @param   klist: k-point list [Nk, 3] float64
    @param   rlist: Impurity site positions [Nsite] float64
    @param     eta: Lorentzian broadening parameter in eV
    @return spectrum: Impurity spectral function [Nk, Nw] complex128
    """
    Nw, Nk, Nsite = len(wlist), len(klist), len(rlist)
    Norb = int(len(eigs) / Nsite)
    spectrum = np.zeros((Nk, Nw), dtype=np.complex128)
    _loader._lib.get_spectrum_spaghetti(spectrum, uni, eigs, klist, rlist, wlist,
                                        _loader.i64(Nw), _loader.i64(Nk),
                                        _loader.i64(Nsite), _loader.i64(Norb),
                                        _loader.dbl(mu), _loader.dbl(eta))
    return spectrum


def solve_cpa(hamk: np.ndarray, VA: np.ndarray, VB: np.ndarray,
              x: float, zlist: np.ndarray, pp: float = 0.5,
              maxiter: int = 500, tol: float = 1.0e-10,
              sigma_init: np.ndarray | None = None,
              Ovlk: np.ndarray | None = None) -> np.ndarray:
    """
    @brief Run CPA self-consistent loop over an array of complex frequencies.
    @param   hamk: k-space Hamiltonian [Nk, Norb, Norb] complex128
    @param     VA: Onsite potential of species A [Norb, Norb] complex128
    @param     VB: Onsite potential of species B [Norb, Norb] complex128
    @param      x: Concentration of species A (0 < x < 1)
    @param  zlist: Complex frequency array [Nw] complex128
    @param     pp: Linear mixing parameter (default 0.5)
    @param maxiter: Maximum CPA iterations per frequency (default 500)
    @param    tol: Convergence tolerance (default 1e-10)
    @param sigma_init: Initial guess [Nw, Norb, Norb] complex128 (default: VCA = x*VA + (1-x)*VB)
    @param   Ovlk: overlap matrices [Nk, Norb, Norb]; None means identity
    @return sigma_cpa: Converged CPA self-energy [Nw, Norb, Norb] complex128
    """
    hamk = np.ascontiguousarray(hamk, complex)
    Nk, Norb, _ = hamk.shape
    Nw = len(zlist)
    if (not Nk or not Norb or hamk.shape[2] != Norb or np.shape(zlist) != (Nw,)
            or np.shape(VA) != (Norb, Norb) or np.shape(VB) != (Norb, Norb)
            or (sigma_init is not None and np.shape(sigma_init) != (Nw, Norb, Norb))):
        raise ValueError('solve_cpa: inconsistent Hamiltonian, potential or self-energy dimensions')
    VA_c = np.ascontiguousarray(VA, dtype=np.complex128)
    VB_c = np.ascontiguousarray(VB, dtype=np.complex128)
    zlist_c = np.ascontiguousarray(zlist, dtype=np.complex128)

    if sigma_init is not None:
        sigma_cpa = np.require(sigma_init, dtype=np.complex128, requirements=['C', 'W'])
    else:
        sigma_cpa = np.zeros((Nw, Norb, Norb), dtype=np.complex128)
        vca = x * VA_c + (1.0 - x) * VB_c
        sigma_cpa[:] = vca

    if Ovlk is not None:
        overlap = np.ascontiguousarray(Ovlk, dtype=np.complex128)
        if overlap.shape != hamk.shape:
            raise ValueError('solve_cpa: overlap must have the same shape as hamk')
        if not np.allclose(overlap, overlap.conj().transpose(0, 2, 1)):
            raise ValueError('solve_cpa: overlap must be Hermitian')
        np.linalg.cholesky(overlap)
        return _kernels.cpa_overlap(sigma_cpa, hamk, overlap, VA_c, VB_c, zlist_c, x, pp, tol, maxiter)

    _loader._lib.solve_cpa_array(sigma_cpa, hamk, VA_c, VB_c,
                                 _loader.dbl(x), zlist_c,
                                 _loader.dbl(pp),
                                 _loader.i64(Nk), _loader.i64(Norb),
                                 _loader.i64(Nw), _loader.i64(maxiter),
                                 _loader.dbl(tol))
    return sigma_cpa
