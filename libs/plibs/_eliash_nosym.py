#!/usr/bin/env python
# -*- coding:utf-8 -*-
"""
Linearized Eliashberg equation without any symmetry (no TRS / inversion): Zeeman field, FFLO.

Everything lives on the full Brillouin zone in the spin-orbital basis of the SOC code.  A spinless
(non-SOC) model is spin-doubled here, so a Zeeman field can be applied to either kind of model.
The Fortran kernels are in libs/src/f_eliash_nosym.f90.

Flow of calc_lin_eliash_nosym:
  H(k) (+ Zeeman) on the full mesh -> G0 -> chi0 (once) -> V_Delta (once)
  -> lin_eliash_nosym_scan over qlist -> lambda(Q) and the gap at the first maximum
  -> gap of every Q: singlet even-frequency part about the pair centre (gap_nosym_Q_*.npz, read by
     eil_gap_file) and its form factor on the Fermi surface compared between the Q
"""
import numpy as np
import libs.flibs as flibs
import libs.plibs._bands as _bands
import libs.plibs._freq_grid as _freq_grid
import libs.plibs._response as _response
import libs.plibs._wannier_io as _wannier_io

# Public API of this submodule; keeps `from ._x import *` in __init__.py from
# re-exporting numpy and the sibling packages imported above.
__all__ = [
    'spin_double_model', 'spin_double_chiolist', 'add_zeeman', 'nosym_initial_gap', 'gap_character_nosym',
    'nosym_gap_channels', 'centered_gap_wannier', 'nosym_gap_on_fs', 'calc_lin_eliash_nosym'
]

_PAULI = (np.array([[0, 1], [1, 0]], dtype=np.complex128),
          np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
          np.array([[1, 0], [0, -1]], dtype=np.complex128))


def spin_double_model(ham_r: np.ndarray, S_r: np.ndarray) -> tuple:
    """
    @brief Spin-double a spinless model: H(R) -> 1_2 (x) H(R), ordering (all up, all down) as main.py's SOC default.
    @param  ham_r: Real-space Hamiltonian blocks [Nr, Norb, Norb] complex128
    @param    S_r: Overlap blocks [Nr, Norb, Norb], or [] for an orthogonal basis
    @return ham_r2: Spin-doubled Hamiltonian [Nr, 2*Norb, 2*Norb] complex128
    @return   S_r2: Spin-doubled overlap (or [] unchanged)
    @return  slist: Spin label of each spin-orbital [2*Norb] int64 (+1 up, -1 down)
    @return   invs: 1-based index of the opposite-spin partner [2*Norb] int64
    """
    Norb = ham_r.shape[1]

    def double_blocks(blocks: np.ndarray) -> np.ndarray:
        out = np.zeros((len(blocks), 2*Norb, 2*Norb), dtype=np.complex128)
        out[:, :Norb, :Norb] = blocks
        out[:, Norb:, Norb:] = blocks
        return out

    ham_r2 = double_blocks(ham_r)
    S_r2 = S_r if len(S_r) == 0 else double_blocks(S_r)
    slist = np.concatenate([np.ones(Norb), -np.ones(Norb)]).astype(np.int64)
    invs = np.concatenate([np.arange(Norb, 2*Norb), np.arange(Norb)]).astype(np.int64) + 1
    return ham_r2, S_r2, slist, invs


def spin_double_chiolist(chiolist: np.ndarray, site: np.ndarray, Norb: int) -> tuple[np.ndarray, np.ndarray]:
    """
    @brief Spin-double a spinless orbital-pair list: each pair (a,b) on a site gives (a s, b s') for all s,s'.
    @param chiolist: Spinless orbital-pair list [Nchi, 2] int64 (1-based)
    @param     site: Site index of each pair [Nchi] int64
    @param     Norb: Number of spinless orbitals
    @return chiolist2: Spin-orbital pair list [4*Nchi, 2] int64 (1-based), FORTRAN-contiguous
    @return     site2: Site index of each spin-orbital pair [4*Nchi] int64
    """
    pairs, sites = [], []
    for s1 in (0, Norb):
        for s2 in (0, Norb):
            pairs.append(np.asarray(chiolist) + np.array([s1, s2]))
            sites.append(np.asarray(site))
    return (np.asfortranarray(np.concatenate(pairs).astype(np.int64)),
            np.concatenate(sites).astype(np.int64))


def add_zeeman(ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray, slist: np.ndarray, invs: np.ndarray,
               hvec: np.ndarray) -> np.ndarray:
    """
    @brief Add the Zeeman term H_Z = h.sigma (h in eV, i.e. g mu_B B/2 absorbed, spin only) to H(R).
    For an orthogonal basis it sits on R=0; with an overlap S(R) it is symmetrized as (Z S(R) + S(R) Z)/2,
    exact when S is spin diagonal with identical up/down blocks.
    @param  ham_r: Spin-orbital Hamiltonian [Nr, Norb, Norb] complex128 (not modified)
    @param    S_r: Overlap blocks [Nr, Norb, Norb], or [] for an orthogonal basis
    @param   rvec: R-vectors [Nr, 3]
    @param  slist: Spin label of each orbital [Norb] int64
    @param   invs: 1-based opposite-spin partner [Norb] int64
    @param   hvec: Zeeman field (hx, hy, hz) [eV]
    @return ham_r: New Hamiltonian with the Zeeman term [Nr, Norb, Norb] complex128
    """
    Norb = ham_r.shape[1]
    hs = sum(h*p for h, p in zip(hvec, _PAULI))   # 2x2 h.sigma, rows/cols (up, down)
    Z = np.zeros((Norb, Norb), dtype=np.complex128)
    for i in range(Norb):
        if slist[i] != 1:
            continue
        j = invs[i] - 1
        Z[i, i], Z[i, j], Z[j, i], Z[j, j] = hs[0, 0], hs[0, 1], hs[1, 0], hs[1, 1]
    out = np.array(ham_r, dtype=np.complex128, copy=True)
    if len(S_r) == 0:
        i0 = np.where(np.all(np.isclose(rvec, 0.0), axis=1))[0]
        if len(i0) != 1:
            raise ValueError('add_zeeman: rvec has no unique R=0 entry')
        out[i0[0]] += Z
    else:
        for ir, s in enumerate(S_r):
            out[ir] += 0.5*(Z @ s + s @ Z)
    return np.ascontiguousarray(out)


def _with_origin(ham_r: np.ndarray, rvec: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Append a zero R=0 block if the hopping list has none (all on-site energies zero)."""
    if np.any(np.all(np.isclose(rvec, 0.0), axis=1)):
        return ham_r, rvec
    return (np.ascontiguousarray(np.concatenate([ham_r, np.zeros((1,)+ham_r.shape[1:], dtype=ham_r.dtype)])),
            np.ascontiguousarray(np.vstack([rvec, np.zeros((1, 3))])))


def nosym_initial_gap(klist: np.ndarray, slist: np.ndarray, invs: np.ndarray, gap_sym: int) -> np.ndarray:
    """
    @brief Orbital-diagonal spin-orbital seed for lin_eliash_nosym: Delta_{a up, a down}(k) = f(k),
    Delta_{a down, a up}(k) = -f(k) (gap_sym>=0, singlet) or +f(k) (gap_sym<0, Sz=0 triplet),
    with f the gap_sym form factor of _response.get_initial_gap.  The solver does not project onto
    this channel; the seed only sets the starting vector.
    @param   klist: Full-mesh k-points in fractional coordinates [Nkall, 3]
    @param   slist: Spin label of each orbital [Norb] int64
    @param    invs: 1-based opposite-spin partner [Norb] int64
    @param gap_sym: Symmetry index (see _response.get_initial_gap); -10 superposes s, dx2-y2, dxy, px and py
                    so that no channel is orthogonal to the seed
    @return   init: Initial gap [Norb, Norb, Nkall] complex128
    """
    if gap_sym == -10:
        return sum(c*nosym_initial_gap(klist, slist, invs, g)
                   for c, g in ((1.0, 0), (0.9, 1), (0.8, 3), (0.7, -1), (0.6, -2)))
    Norb = len(slist)
    f = np.asarray(_response.get_initial_gap(klist, 1, gap_sym)[0], dtype=np.complex128)
    init = np.zeros((Norb, Norb, len(klist)), dtype=np.complex128)
    sgn = -1.0 if gap_sym >= 0 else 1.0
    for i in range(Norb):
        if slist[i] != 1:
            continue
        j = invs[i] - 1
        init[i, j] = f
        init[j, i] = sgn*f
    return init


def _full_mesh_bands(Nx: int, Ny: int, Nz: int, ham_r: np.ndarray, S_r: np.ndarray,
                     rvec: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return the full BZ bands in the kmap order used by the gap and its seed."""
    # Only the complete mesh is used, without identifying k and -k.
    _, kmap, _ = flibs.gen_irr_k_TRS(Nx, Ny, Nz)
    _, klist, eig, uni, _ = _bands.get_emesh(Nx, Ny, Nz, ham_r, S_r, rvec, None, sw_uni=True)
    # get_emesh varies kz fastest, whereas kmap varies kx fastest.
    order = np.ravel_multi_index(kmap.T, (Nx, Ny, Nz))
    return kmap, klist[order], eig[order], uni[order]


def _stoner_nosym(chi0: np.ndarray, Vmat: np.ndarray, kmap: np.ndarray) -> tuple[float, np.ndarray]:
    """Max over q of Re eig(-chi0(q,0) V) (same quantity as ckchi in the SOC code) and its q."""
    mats = -np.einsum('nl,lmq->qnm', Vmat, chi0[:, :, 0, :])  # (V chi0)^T has the same spectrum
    st = np.linalg.eigvals(mats).real.max(axis=1)
    iq = int(st.argmax())
    return float(st[iq]), kmap[iq]


def gap_character_nosym(delta: np.ndarray, kmap: np.ndarray, slist: np.ndarray, Nx: int, Ny: int, Nz: int,
                        iQ: tuple = (0, 0, 0)) -> dict:
    """
    @brief Frequency parity and spin structure of a nosym gap (diagnostic; the solver projects onto neither).
    The w_n<0 half follows from Pauli, Delta_ab(k,-iw) = -Delta_ba(-k-Q,iw), so the even/odd-frequency
    parts are (Delta(iw) +- Delta(-iw))/2.  Without TRS/inversion, even and odd frequency can mix.
    An odd-frequency leading solution usually signals a channel the TRS solvers exclude by construction.
    @param delta: Gap function [Norb, Norb, Nw, Nkall] complex128 (python index [b,a] = Delta_ab)
    @param  kmap: Integer mesh coordinates [Nkall, 3] int64
    @param slist: Spin label of each orbital [Norb] int64
    @param Nx,Ny,Nz: k-grid dimensions
    @param    iQ: Pair momentum in integer mesh units
    @return  info: dict with relative weights 'even_freq', 'odd_freq', 'equal_spin', 'opposite_spin'
    """
    norms = flibs.gap_norms_nosym(delta, kmap, slist, Nx, Ny, Nz, iQ)
    even, odd, eq = norms[1:]/norms[0]
    return {'even_freq': float(even), 'odd_freq': float(odd), 'equal_spin': float(eq), 'opposite_spin': float(1.0 - eq)}


def nosym_gap_channels(gap: np.ndarray, kmap: np.ndarray, slist: np.ndarray, invs: np.ndarray, mesh: tuple,
                       iQ: tuple = (0, 0, 0), hvec: np.ndarray | list = (0.0, 0.0, 0.0)) -> dict:
    """
    @brief Split a one-frequency nosym gap into spin singlet/triplet and even/odd frequency parts.
    The -iw_n partner follows from Pauli, Delta_ab(k,-iw) = -Delta_ba(-k-Q,iw).
    @param   gap: Gap at one w_n>0 [Norb, Norb, Nkall] complex128 (python index [b,a] = Delta_ab)
    @param  kmap: Integer mesh coordinates [Nkall, 3] int64
    @param slist: Spin label of each spin-orbital [Norb] int64
    @param  invs: 1-based opposite-spin partner [Norb] int64
    @param  mesh: (Nx, Ny, Nz)
    @param    iQ: Pair momentum in integer mesh units
    @param  hvec: Zeeman field; the triplet component along it is returned (z at zero field)
    @return dict: 'weight' of (singlet even, singlet odd, triplet even, triplet odd) frequency, sum 1;
                  even-frequency 'full' Delta_ab in the spin-orbital basis [Norb, Norb, Nkall], and
                  its 'singlet' and 'triplet' (d.h) parts in the orbital basis [Norb/2, Norb/2, Nkall]
    """
    kmap = np.asarray(kmap)
    look = np.empty(mesh, dtype=np.int64)
    look[tuple(kmap.T)] = np.arange(len(kmap))
    partner = look[tuple(((-kmap-np.asarray(iQ)) % np.asarray(mesh)).T)]
    D = np.asarray(gap).swapaxes(0, 1)              # Delta_ab
    neg = -D.swapaxes(0, 1)[:, :, partner]          # Delta_ab(k,-iw)
    up = np.flatnonzero(np.asarray(slist) == 1)
    dn = np.asarray(invs)[up]-1
    parts, weight = [], []
    for X in (0.5*(D+neg), 0.5*(D-neg)):
        singlet = 0.5*(X[np.ix_(up, dn)]-X[np.ix_(dn, up)])
        ws = 2.0*np.sum(np.abs(singlet)**2)
        parts.append((X, singlet))
        weight.append((ws, np.sum(np.abs(X)**2)-ws))
    even, singlet = parts[0]
    uu, dd = even[np.ix_(up, up)], even[np.ix_(dn, dn)]
    dvec = (0.5*(dd-uu), -0.5j*(uu+dd), 0.5*(even[np.ix_(up, dn)]+even[np.ix_(dn, up)]))
    h = np.asarray(hvec, dtype=np.float64)
    h = h/np.linalg.norm(h) if np.any(h != 0.0) else np.array([0.0, 0.0, 1.0])
    w = np.array([weight[0][0], weight[1][0], weight[0][1], weight[1][1]])
    return {'weight': w/w.sum(), 'full': even, 'singlet': singlet, 'triplet': sum(c*d for c, d in zip(h, dvec))}


def centered_gap_wannier(gap_ab: np.ndarray, kmap: np.ndarray, mesh: tuple, iQ: tuple = (0, 0, 0),
                         zero_tol: float = 1.0e-5) -> tuple[np.ndarray, np.ndarray]:
    """
    @brief Delta(R) of a gap relabelled from the pair (k+Q,-k) to its centre p = k+Q/2, (p+Q/2,-p+Q/2).
    Delta(p) = sum_R exp(-2 pi i p.R) Delta(R), the convention of gap_orbital_from_wannier. The half shift
    is a phase in R space, so Q/2 need not be a mesh vector. Nyquist terms are shared by +-N/2.
    @param   gap_ab: Delta_ab(k) [Na, Na, Nkall] complex128
    @param     kmap: Integer mesh coordinates [Nkall, 3] int64
    @param     mesh: (Nx, Ny, Nz)
    @param       iQ: Pair momentum in integer mesh units
    @param zero_tol: R-vectors whose largest component is below zero_tol*max|Delta(R)| are dropped
    @return    gapR: Delta_ab(R) [Na, Na, Nr] complex128
    @return    rvec: R-vectors [Nr, 3] int64
    """
    kmap = np.asarray(kmap)
    grid = np.zeros(gap_ab.shape[:2]+tuple(mesh), dtype=np.complex128)
    grid[:, :, kmap[:, 0], kmap[:, 1], kmap[:, 2]] = gap_ab
    gapR = np.fft.ifftn(grid, axes=(2, 3, 4)).reshape(gap_ab.shape[:2]+(-1,))
    rvec = np.stack(np.meshgrid(*[(np.arange(n)+(n-1)//2) % n-(n-1)//2 for n in mesh], indexing='ij'),
                    axis=-1).reshape(-1, 3)
    for ax, n in enumerate(mesh):
        if n % 2 == 0:
            edge = rvec[:, ax] == n//2
            gapR[:, :, edge] *= 0.5
            mirror = rvec[edge].copy()
            mirror[:, ax] = -n//2
            gapR = np.concatenate([gapR, gapR[:, :, edge]], axis=2)
            rvec = np.concatenate([rvec, mirror])
    amp = np.abs(gapR).max(axis=(0, 1))
    keep = amp > zero_tol*amp.max() if amp.max() > 0.0 else np.zeros(len(amp), dtype=bool)
    gapR, rvec = gapR[:, :, keep], rvec[keep]
    q = np.asarray(iQ, dtype=np.float64)/np.asarray(mesh)
    return np.ascontiguousarray(gapR*np.exp(1j*np.pi*(rvec @ q))), rvec.astype(np.int64)


def nosym_gap_on_fs(gapR: np.ndarray, rgap: np.ndarray, q: np.ndarray, kfrac: np.ndarray, evec: np.ndarray,
                    ham_r: np.ndarray, rvec: np.ndarray) -> np.ndarray:
    """
    @brief Intra-band form factor phi(p) = u^+(p+Q/2) Delta(p) u^*(-p+Q/2) of a spinless TRS model,
    where u^*(-k) = u(k). The phase is fixed by u^+(p+Q/2) u(p-Q/2) > 0, so the result does not depend on
    the phases of the eigenvectors and joins u^+ Delta u at Q=0. The band is followed by overlap from p.
    @param  gapR, rgap: Centred Delta_ab(R) [Norb, Norb, Nr] and its R-vectors [Nr, 3]
    @param           q: Pair momentum in fractional coordinates [3]
    @param kfrac, evec: Fermi-surface points [Nfs, 3] and eigenvectors u(p) [Nfs, Norb]
    @param ham_r, rvec: Spinless hopping model (orthogonal basis)
    @return        phi: Form factor [Nfs] complex128 (not normalized)
    """
    def follow(k: np.ndarray, target: np.ndarray) -> np.ndarray:
        _, uni = _bands.get_eigs(np.ascontiguousarray(k), ham_r, [], rvec)
        ib = np.abs(np.einsum('ia,iba->ib', target.conj(), uni)).argmax(axis=1)
        return uni[np.arange(len(k)), ib]

    phi = np.empty(len(kfrac), dtype=np.complex128)
    half = 0.5*np.asarray(q, dtype=np.float64)
    for i0 in range(0, len(kfrac), 4096):
        k, u = kfrac[i0:i0+4096], evec[i0:i0+4096]
        D = np.tensordot(np.exp(-2j*np.pi*(k @ rgap.T)), gapR, axes=(1, 2))
        ul, ur = follow(k+half, u), follow(k-half, u)
        ov = np.einsum('ia,ia->i', ul.conj(), ur)
        phi[i0:i0+4096] = np.einsum('ia,iab,ib->i', ul.conj(), D, ur)*np.exp(-1j*np.angle(ov))
    return phi


def calc_lin_eliash_nosym(Nx: int, Ny: int, Nz: int, Nw: int, ham_r: np.ndarray, S_r: np.ndarray,
                          rvec: np.ndarray, mu: float, temp: float, chiolist: np.ndarray, site: np.ndarray,
                          orb_dep: bool, U: float, J: float, gap_sym: int, sw_soc: bool,
                          slist: np.ndarray | None = None, invs: np.ndarray | None = None,
                          Umat: np.ndarray | None = None, Jmat: np.ndarray | None = None,
                          hvec: np.ndarray | list = (0.0, 0.0, 0.0), qlist: list | None = None,
                          init_delta: np.ndarray | None = None, eps: float = 1.0e-5, arnoldi_m: int = 60,
                          sw_out: bool = True, fill: float | None = None, mu_kmesh: int = 40,
                          avec: np.ndarray | None = None, fs_mesh: int = 120) -> dict:
    """
    @brief Solve the linearized Eliashberg equation without symmetry (Zeeman field / FFLO) for a list of Q.

    The model is put on the full k-mesh in the spin-orbital basis (a spinless model is spin-doubled
    first), the Zeeman term h.sigma is added, and chi0 -> V_Delta is built ONCE (RPA, bare G).  The
    gap equation is then solved for each pair momentum Q in qlist; pairs are (k+Q,-k), Q is an integer
    mesh vector, Q=(iQ0/Nx, iQ1/Ny, iQ2/Nz). PYRPA_NOSYM_CACHE_MB (default 512 MiB)
    limits the cache of transformed G blocks during chi0 and then the transformed interaction
    shared across Q. The first cache is released before the scan. Set the limit to 0 to disable both.

    Side effects: 'lambda_Q.dat' gets one line per Q (iQ, Q in reciprocal-lattice units, Re lambda,
    Im lambda, residual |A.x-lambda*x|, and the weights of the singlet/triplet, even/odd-frequency parts
    of the gap at the lowest w_n). A complex lambda is a pair of merged solutions: its real part is no
    transition criterion and its gap is a mixture of the two.
    With sw_out every Q gets 'gap_nosym_Q_<iQx>_<iQy>_<iQz>.npz', the static gap about the pair centre
    k+Q/2 in the format of output_gap_wannier (usable as eil_gap_file). Without SOC it holds the singlet
    even-frequency part in the spinless orbital basis ('gap'; 'gap_triplet' is the even-frequency triplet
    along the field), with SOC the whole even-frequency gap in the spin-orbital basis. If avec is given
    (no SOC, orthogonal basis) _output_gap_fs also compares the Q on the Fermi surface.
    With sw_out the gap of the Q with the largest lambda is saved to 'gap_nosym.npz' (orbital basis
    delta [Norb,Norb,Nw,Nkall], band basis deltab, kmap, iQ, slist, invs) and the kz=0 plane of its
    dominant orbital components at the lowest w_n is written to 'gap_nosym.dat'.

    The FLEX self-energy is not available without TRS: G is always the bare G0.

    Chemical potential: the Zeeman field moves the bands, so at a fixed electron count mu
    moves too.  With fill given and a non-zero field, mu is solved again for the Zeeman-split
    model, on the same mesh as get_mu (mu_kmesh^3) so that h=0 reproduces the mu passed in;
    without fill (or at h=0) the mu passed in is used as it is.

    @param Nx, Ny, Nz: k-mesh size
    @param      Nw: number of positive Matsubara frequencies
    @param   ham_r: hopping matrix H(R) [Nr, Norb, Norb] (spin-orbital if sw_soc, spinless otherwise)
    @param     S_r: overlap matrix S(R); [] for an orthogonal basis
    @param    rvec: R-vectors [Nr, 3]
    @param      mu: chemical potential [eV]
    @param    temp: temperature k_B*T [eV]
    @param chiolist: orbital-pair basis of chi [Nchi, 2] int64 (in the basis of ham_r)
    @param    site: site index of each pair [Nchi] int64
    @param orb_dep: True uses the orbital-dependent Umat/Jmat, False the scalar U/J
    @param    U, J: on-site Hubbard U and Hund J [eV]
    @param gap_sym: symmetry index of the seed (>=0 singlet, <0 Sz=0 triplet). No projection is applied, but
                    with Arnoldi the solution followed at every Q is the largest lambda whose gap has more than
                    1/4 of its weight in that spin character and even frequency; -10: the largest of all
    @param  sw_soc: True if ham_r is already spin-orbital (then slist/invs are required)
    @param slist, invs: spin label and 1-based opposite-spin partner (sw_soc only)
    @param Umat, Jmat: orbital-resolved U and J in the basis of ham_r (orb_dep only)
    @param    hvec: Zeeman field (hx, hy, hz) [eV], H_Z = h.sigma
    @param   qlist: list of integer pair momenta [(iQx, iQy, iQz), ...]; None = [(0, 0, 0)]
    @param init_delta: explicit seed [Norb, Norb, Nkall] in the spin-orbital basis (overrides gap_sym)
    @param     eps: convergence tolerance
    @param arnoldi_m: Krylov dimension (0 = power method); small lambda may need >~60
    @param  sw_out: write the gap of the best Q
    @param    fill: band filling as in main.py (per spin for a spinless model, total for sw_soc);
                    None keeps mu fixed
    @param mu_kmesh: linear k-mesh of the mu solve (get_mu's default)
    @param    avec: lattice vectors as rows [3, 3] for the Fermi-surface comparison (None: skipped)
    @param fs_mesh: 2D k-mesh of the Fermi-surface contours (Nz slices along kz)
    @return results: dict with 'qlist', 'lambda' (real part), 'lambda_complex', 'residual', 'channels'
                     [Nq, 4] (nosym_gap_channels weights), 'best_iQ', 'best_lambda', 'stoner', 'stoner_q',
                     'character' (gap_character_nosym of the best-Q gap), 'mu' (the one used)
    """
    ham_fs, rvec_fs, mu_fs = ham_r, rvec, mu   # zero-field model of the Fermi-surface comparison
    if sw_soc:
        if slist is None or invs is None:
            raise ValueError('calc_lin_eliash_nosym: sw_soc=True needs slist and invs')
        ham_s, S_s = ham_r, S_r
        olist, site_s = chiolist, site
        Umat_s, Jmat_s = Umat, Jmat
    else:
        ham_s, S_s, slist, invs = spin_double_model(ham_r, S_r)
        olist, site_s = spin_double_chiolist(chiolist, site, ham_r.shape[1])
        Umat_s = None if Umat is None else np.tile(Umat, (2, 2))
        Jmat_s = None if Jmat is None else np.tile(Jmat, (2, 2))
    hvec = np.asarray(hvec, dtype=np.float64)
    print(f'nosym Eliashberg: Zeeman h = ({hvec[0]:.4e}, {hvec[1]:.4e}, {hvec[2]:.4e}) eV', flush=True)
    if np.any(hvec != 0.0):
        if len(S_s) == 0:
            ham_s, rvec = _with_origin(ham_s, rvec)
        ham_s = add_zeeman(ham_s, S_s, rvec, slist, invs, hvec)
        if fill is not None:
            # same electron count in the Zeeman-split bands; the spin-doubled spinless model has
            # 2*fill electrons per cell (fill is per spin there), a spinful one fill
            nfill = fill if sw_soc else 2.0*fill
            Nkmu, eig_mu, _ = _bands.get_emesh(mu_kmesh, mu_kmesh, mu_kmesh, ham_s, S_s, rvec, np.eye(3))
            mu_h = _bands.calc_mu(eig_mu, Nkmu, nfill, temp)
            print(f'chem. pot. re-solved with the Zeeman field: {mu:.6f} -> {mu_h:.6f} eV '
                  f'(shift {mu_h-mu:+.3e} eV)', flush=True)
            mu = mu_h
    qlist = [(0, 0, 0)] if qlist is None else [tuple(int(x) for x in q) for q in qlist]

    kmap, klist, eig, uni = _full_mesh_bands(Nx, Ny, Nz, ham_s, S_s, rvec)
    Gk = flibs.gen_Green0(eig, uni, mu, temp, Nw)
    if orb_dep:
        Vmat = flibs.gen_Vmatrix_orb(olist, slist, site_s, invs, Umat_s, Jmat_s)
    else:
        Vmat = flibs.gen_Vmatrix(olist, slist, site_s, invs, U, J)

    chi = flibs.get_chi0_nosym(Gk, olist, kmap, temp, Nx, Ny, Nz)
    stoner, stoner_q = _stoner_nosym(chi, Vmat, kmap)
    print(f'Stoner factor = {stoner:.6f} at q = {stoner_q}', flush=True)
    if stoner >= 1.0:
        print('Warning: Stoner factor >= 1, the RPA normal state is magnetically unstable; '
              'lambda below is not meaningful', flush=True)
    Vdelta = flibs.get_vdelta_nosym(chi, Vmat, olist, slist)  # pairing channel; in place
    init = nosym_initial_gap(klist, slist, invs, gap_sym) if init_delta is None else init_delta

    delta, lambdas, ibest, detail = flibs.linearized_eliashberg_nosym_scan(
        Vdelta, Gk, init, Vmat, olist, kmap, Nx, Ny, Nz, temp, qlist, eps=eps, arnoldi_m=arnoldi_m, sw_detail=True,
        branch=0 if gap_sym == -10 or arnoldi_m <= 0 else (1 if gap_sym >= 0 else -1), slist=slist, invs=invs)
    best_iQ, best_lambda = qlist[ibest], float(lambdas[ibest])
    lamc, resid = detail['lambda'], detail['residual']
    mesh = (Nx, Ny, Nz)
    channels, wannier = [], []
    for iQ, lam, gap in zip(qlist, lamc, detail['gap']):
        ch = nosym_gap_channels(gap, kmap, slist, invs, mesh, iQ, hvec)
        channels.append(ch['weight'])
        if sw_out:
            wannier.append(_output_gap_centered(ch, kmap, mesh, iQ, lam, hvec, temp, Nw, sw_soc))
    channels = np.array(channels)
    for iQ, lam, res, w in zip(qlist, lamc, resid, channels):
        print(f'iQ = {iQ}: lambda_eliash = {lam.real:.6f}{lam.imag:+.6f}i, residual {res:.1e}; '
              f'singlet even/odd-w {w[0]:.4f}/{w[1]:.4f}, triplet even/odd-w {w[2]:.4f}/{w[3]:.4f}', flush=True)
        if abs(lam.imag) > max(1.0e-6, 10.0*res):
            print('  Warning: complex eigenvalue, two solutions have merged; do not read Re(lambda) as a transition '
                  'criterion nor this gap as a single pairing state', flush=True)
        if res > 1.0e-2*abs(lam):
            print('  Warning: the gap is not converged; raise arnoldi_m', flush=True)
    try:
        with open('lambda_Q.dat', 'w') as f:
            f.write(f'# iQx iQy iQz  Qx Qy Qz (r.l.u.)  Re(lambda) Im(lambda) residual  weights at the lowest w_n: '
                    f'singlet-even singlet-odd triplet-even triplet-odd   h=({hvec[0]} {hvec[1]} {hvec[2]}) eV\n')
            for iQ, lam, res, w in zip(qlist, lamc, resid, channels):
                f.write(f'{iQ[0]:4d} {iQ[1]:4d} {iQ[2]:4d} {iQ[0]/Nx:8.5f} {iQ[1]/Ny:8.5f} {iQ[2]/Nz:8.5f} '
                        f'{lam.real:14.8f} {lam.imag:14.8f} {res:10.2e} '+' '.join(f'{x:9.6f}' for x in w)+'\n')
    except OSError as e:
        print(f"Error: Failed to write 'lambda_Q.dat': {e}", flush=True)
    print(f'best iQ = {best_iQ}, lambda_eliash = {best_lambda:.6f}', flush=True)
    char = gap_character_nosym(delta, kmap, slist, Nx, Ny, Nz, best_iQ)
    print(f"gap character: even-freq {char['even_freq']:.4f}, odd-freq {char['odd_freq']:.4f}; "
          f"equal-spin {char['equal_spin']:.4f}, opposite-spin {char['opposite_spin']:.4f}", flush=True)
    if char['odd_freq'] > 0.5:
        print('Warning: the leading solution is mainly ODD-frequency (excluded by the TRS solvers); '
              'check the even-frequency candidates among the Ritz values', flush=True)
    if sw_out:
        _output_gap_nosym(delta, uni, kmap, Nx, Ny, Nz, best_iQ, slist, invs)
        if avec is not None:
            if sw_soc or len(S_r) > 0:
                print('gap comparison on the Fermi surface: only without SOC and in an orthogonal basis; skipped',
                      flush=True)
            else:
                _output_gap_fs(wannier, qlist, mesh, ham_fs, rvec_fs, avec, mu_fs, fs_mesh)
    return {'qlist': qlist, 'lambda': lambdas, 'lambda_complex': lamc, 'residual': resid, 'channels': channels,
            'best_iQ': best_iQ, 'best_lambda': best_lambda,
            'stoner': stoner, 'stoner_q': stoner_q, 'character': char, 'mu': mu}


def _output_gap_centered(ch: dict, kmap: np.ndarray, mesh: tuple, iQ: tuple, lam: complex, hvec: np.ndarray,
                         temp: float, Nw: int, sw_soc: bool) -> tuple:
    """Write the centred static gap of one Q in the output_gap_wannier format; return what was written."""
    gapR, rgap = centered_gap_wannier(ch['full'] if sw_soc else ch['singlet'], kmap, mesh, iQ)
    extra, trip = {}, None
    if not sw_soc:
        trip = centered_gap_wannier(ch['triplet'], kmap, mesh, iQ)
        extra = {'gap_triplet': trip[0], 'rvec_triplet': trip[1]}
    fname = 'gap_nosym_Q_'+'_'.join(str(x) for x in iQ)
    np.savez(fname, gap=gapR[:, :, None, :], rvec=rgap, iw=_freq_grid.fermion_frequencies(temp, Nw)[:1], temp=temp,
             orb_conv=np.array(_wannier_io.GAP_ORB_CONV), iQ=np.array(iQ), mesh=np.array(mesh), hvec=hvec,
             lambda_eliash=lam, weight=ch['weight'], **extra)
    return gapR, rgap, trip


def _output_gap_fs(wannier: list, qlist: list, mesh: tuple, ham_r: np.ndarray, rvec: np.ndarray, avec: np.ndarray,
                   mu: float, fs_mesh: int) -> None:
    """
    Compare the gaps of all Q on the zero-field Fermi surface with the Q=0 one (the first Q if absent).
    'gap_nosym_fs.npz'/'.dat': form factors normalized to <|phi|^2>=1, phase aligned with the reference.
    'gap_nosym_shape.dat': overlap |<phi_ref|phi>|, rms of the odd-parity triplet relative to the
    singlet, and mean and rms of phi on each band.
    """
    import libs.plibs._eilenberger as _eilenberger
    try:
        fs = _eilenberger.build_wannier_fs(rvec, ham_r, [], np.asarray(avec, dtype=np.float64), mu, mesh=fs_mesh,
                                           nkz=mesh[2])
    except ValueError as e:
        print(f'gap comparison on the Fermi surface skipped: {e}', flush=True)
        return
    nf, kf, band = fs['nf'], fs['kf'], fs['band']
    phis, phit = [], []
    for iQ, (gapR, rgap, trip) in zip(qlist, wannier):
        q = np.array(iQ)/np.array(mesh)
        phi, phi_t = (nosym_gap_on_fs(g, rg, q, kf, fs['evec'], ham_r, rvec) if len(rg) else
                      np.zeros(len(kf), dtype=np.complex128) for g, rg in ((gapR, rgap), trip))
        nrm = np.sqrt(np.sum(nf*np.abs(phi)**2))
        if nrm > 0.0:
            phi, phi_t = phi/nrm, phi_t/nrm
        phis.append(phi)
        phit.append(phi_t)
    phis, phit = np.array(phis), np.array(phit)
    iref = qlist.index((0, 0, 0)) if (0, 0, 0) in qlist else 0
    rot = np.exp(-0.5j*np.angle(np.sum(nf*phis[iref]**2)))      # reference as real as possible
    phis[iref], phit[iref] = phis[iref]*rot, phit[iref]*rot
    overlap = np.array([np.sum(nf*phis[iref].conj()*p) for p in phis])
    rot = np.exp(-1j*np.angle(overlap))[:, None]
    phis, phit, overlap = phis*rot, phit*rot, np.abs(overlap)
    trip_rms = np.sqrt(np.sum(nf*np.abs(phit)**2, axis=1))
    bands = np.unique(band)
    wb = [np.where(band == b, nf, 0.0)/nf[band == b].sum() for b in bands]
    mean = np.array([[np.sum(w*p).real for w in wb] for p in phis])
    rms = np.array([[np.sqrt(np.sum(w*np.abs(p)**2)) for w in wb] for p in phis])
    np.savez('gap_nosym_fs', qlist=np.array(qlist), mesh=np.array(mesh), kf=kf, band=band, nf=nf, phi=phis,
             phi_triplet=phit, overlap=overlap, triplet_rms=trip_rms, bands=bands, band_mean=mean, band_rms=rms)
    print(f'gap on the Fermi surface, reference iQ = {qlist[iref]} (phi normalized to <|phi|^2>=1):', flush=True)
    try:
        with open('gap_nosym_shape.dat', 'w') as f:
            f.write(f'# iQx iQy iQz  overlap with iQ={qlist[iref]}  rms(triplet)/rms(singlet)  mean(phi) rms(phi) of '
                    'bands (0-based) '+' '.join(str(b) for b in bands)+'\n')
            for iQ, ov, t, m, a in zip(qlist, overlap, trip_rms, mean, rms):
                print(f'  iQ = {iQ}: overlap {ov:.6f}, triplet/singlet {t:.4f}; band mean/rms '
                      + ', '.join(f'{b}: {x:+.3f}/{y:.3f}' for b, x, y in zip(bands, m, a)), flush=True)
                f.write(f'{iQ[0]:4d} {iQ[1]:4d} {iQ[2]:4d} {ov:10.6f} {t:10.6f}  '
                        + '  '.join(f'{x:10.6f} {y:10.6f}' for x, y in zip(m, a))+'\n')
        cols = np.column_stack([kf, band]+[c for p in phis for c in (p.real, p.imag)])
        np.savetxt('gap_nosym_fs.dat', cols, fmt=['%10.6f']*3+['%3d']+['%12.5e']*(2*len(phis)),
                   header='kx ky kz (fractional) band, then Re Im of phi for iQ = '+' '.join(map(str, qlist)))
    except OSError as e:
        print(f'Error: Failed to write the Fermi-surface gap: {e}', flush=True)


def _output_gap_nosym(delta: np.ndarray, uni: np.ndarray, kmap: np.ndarray, Nx: int, Ny: int, Nz: int,
                      iQ: tuple, slist: np.ndarray, invs: np.ndarray) -> None:
    """Save the gap of one Q (npz) and the kz=0 plane of its dominant orbital components (dat)."""
    deltab = flibs.conv_delta_orb_to_band_nosym(delta, uni, kmap, Nx, Ny, Nz, iQ)
    np.savez('gap_nosym', delta=delta, deltab=deltab, kmap=kmap, iQ=np.array(iQ), slist=slist, invs=invs)
    d0 = delta[:, :, 0, :]  # lowest w_n, [Norb, Norb, Nkall] (python index = Fortran transposed: d0[b,a]=D_ab)
    amp = np.abs(d0).max(axis=2)
    comps = [(a, b) for a in range(len(d0)) for b in range(len(d0)) if amp[b, a] > 1.0e-2*amp.max()]
    try:
        with open('gap_nosym.dat', 'w') as f:
            f.write(f'# iQ={tuple(iQ)}; kx ky then Re,Im of Delta_ab(k,iw_0) for (a,b) (1-based, spin-orbital): '
                    + ' '.join(f'({a+1},{b+1})' for a, b in comps) + '\n')
            for i, k in enumerate(kmap):
                if k[2] == 0:
                    vals = ' '.join(f'{d0[b, a, i].real:12.5e} {d0[b, a, i].imag:12.5e}' for a, b in comps)
                    f.write(f'{k[0]/Nx:7.4f} {k[1]/Ny:7.4f} {vals}\n')
    except OSError as e:
        print(f"Error: Failed to write 'gap_nosym.dat': {e}", flush=True)
