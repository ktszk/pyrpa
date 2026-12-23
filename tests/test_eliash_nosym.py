#!/usr/bin/env python
# -*- coding:utf-8 -*-
"""
Regression tests for the symmetry-free linearized Eliashberg solver (f_eliash_nosym.f90,
plibs._eliash_nosym: Zeeman field / FFLO pair momentum) and for the SOC solver fixes that
came out of cross-checking it against the no-SOC solver:

  * bare pairing term counted once, V_Delta = -V/2 + V chi V   (lin_eliash_soc, nosym)
  * triplet seed of lin_eliash_soc is a d_z, odd-parity triplet + parity projection
  * conv_delta_orb_to_band_soc is gauge covariant for triplets (gap_sym argument)

  * lin_eliash (no SOC) imposes inversion parity at the k=-k (TRIM) points, and both solvers run
    Arnoldi with a real inner product (their kernels are only real-linear), so the multi-orbital
    triplet (odd parity with an odd-frequency, orbital-antisymmetric admixture) is the exact
    eigenpair of the full kernel

Note on triplets in multi-orbital models: frequency parity is not a symmetry of the kernel there
(inter-orbital terms mix even and odd frequency); the multi-orbital triplet is checked against
the exact kernel projected on its true symmetry sector (Sz=0 triplet, odd parity).

Runs standalone (no pytest needed):  python tests/test_eliash_nosym.py
Also works under pytest if installed:  pytest tests/test_eliash_nosym.py
Requires the Fortran library libfmod.so (cd libs && make FC=ifx SL=MKL).
"""
import contextlib
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import _tools as T
import libs.flibs as F
import libs.plibs as P


# --------------------------------------------------------------------------- #
#  helpers
# --------------------------------------------------------------------------- #
_SX = np.array([[0, 1], [1, 0]], dtype=np.complex128)
_SY = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
_SZ = np.diag([1.0, -1.0]).astype(np.complex128)


def _full_mesh(Nx, Ny, Nz=1):
    """kmap of the complete mesh (gen_allk layout) and its fractional k-points."""
    _, kmap, _ = F.gen_irr_k_TRS(Nx, Ny, Nz)
    return kmap, kmap / np.array([Nx, Ny, Nz], dtype=np.float64)


def _rashba_zeeman_hk(klist, t=1.0, tp=-0.2, alpha=0.4, h=(0.0, 0.0, 0.15), shift=(0.0, 0.0)):
    """Spin-1/2 square lattice H(k+shift) = eps + Rashba + h.sigma: no TRS, no inversion."""
    kx = 2*np.pi*(klist[:, 0] + shift[0])
    ky = 2*np.pi*(klist[:, 1] + shift[1])
    eps = -2*t*(np.cos(kx) + np.cos(ky)) - 4*tp*np.cos(kx)*np.cos(ky)
    H = (eps[:, None, None]*np.eye(2) + alpha*(np.sin(ky)[:, None, None]*_SX - np.sin(kx)[:, None, None]*_SY)
         + h[0]*_SX + h[1]*_SY + h[2]*_SZ)
    return np.ascontiguousarray(H.astype(np.complex128))


def _spin_half(U):
    """Spin-orbital index lists and vertex of a single orbital with spin."""
    slist = np.array([1, -1], dtype=np.int64)
    invs = np.array([2, 1], dtype=np.int64)
    olist, site = P.get_chi_orb_list(2, [2])
    return slist, invs, olist, site, F.gen_Vmatrix(olist, slist, site, invs, U, 0.0)


def _nosym_inputs(Gk, olist, Vmat, kmap, Nx, Ny, temp, slist, seed=0, chi=None):
    """Build the Q-independent interaction and seed once for a set of solves."""
    rng = np.random.default_rng(seed)
    shape = (len(Gk), len(Gk), len(kmap))
    init = rng.standard_normal(shape) + 1j*rng.standard_normal(shape)
    with T.silence():
        if chi is None:
            chi = F.get_chi0_nosym(Gk, olist, kmap, temp, Nx, Ny, 1)
        vd = F.get_vdelta_nosym(chi, Vmat, olist, slist)   # overwrites chi
    return dict(Vdelta=vd, Gk=Gk, init_delta=init, Vmat=Vmat, olist=olist, kmap=kmap, Nx=Nx, Ny=Ny, Nz=1, temp=temp)


def _nosym_lambda(inputs, iQ=(0, 0, 0), m=60):
    """Leading lambda of the nosym kernel at one pair momentum for inputs from _nosym_inputs."""
    with T.silence():
        return F.linearized_eliashberg_nosym(**inputs, iQ=iQ, eps=1e-10, arnoldi_m=m)[1]


def _bruteforce_chi0_kernel(GF, VF, olist, temp, kmap, Nx, Ny, iQ):
    """Independent numpy implementation, in Fortran index space ([k, w, a, b] = X_ab(k, iw)),
    on the same circular 2Nw Matsubara grid as the FFT kernels:
      chi(q,v,m,l) = -(T/N) sum_{k,w} G_{l1 m1}(k+q,w+v) G_{m2 l2}(k,w)
      V_Delta = -V/2 + V (1 + chi V)^-1 chi V   (Nyquist slot -V/2)
      F(k,w)  = -G(k+Q,w) Delta(k,w) G^T(-k,-w),  Delta_ab(k,-w) = -Delta_ba(-k-Q,w)
      Delta'_ad(k,w) = -(T/N) sum_{q,v,b,c} V_Delta[q,v,m(c,d),l(a,b)] F_bc(k-q,w-v)
    Returns chi0 (v >= 0 half) and the kernel matrix on the stored w > 0 components."""
    Nk, Nw, Norb, _ = GF.shape
    N2, Nchi = 2*Nw, len(olist)
    ol = olist - 1
    idx = {(kmap[i, 0], kmap[i, 1]): i for i in range(Nk)}
    sh = lambda s, a: np.array([idx[((s*kmap[i, 0] + a[0]) % Nx, (s*kmap[i, 1] + a[1]) % Ny)] for i in range(Nk)])
    kadd = np.array([[idx[((kmap[a, 0] + kmap[b, 0]) % Nx, (kmap[a, 1] + kmap[b, 1]) % Ny)] for b in range(Nk)]
                     for a in range(Nk)])
    ksub = np.array([[idx[((kmap[a, 0] - kmap[b, 0]) % Nx, (kmap[a, 1] - kmap[b, 1]) % Ny)] for b in range(Nk)]
                     for a in range(Nk)])
    km, kq, kmq = sh(-1, (0, 0)), sh(1, iQ), sh(-1, (-iQ[0], -iQ[1]))
    Gf = np.zeros((Nk, N2, Norb, Norb), complex)
    Gf[:, :Nw] = GF
    for p in range(Nw, N2):
        Gf[:, p] = np.conj(np.swapaxes(GF[:, N2 - 1 - p], 1, 2))
    w = temp/Nk
    chi = np.zeros((Nk, N2, Nchi, Nchi), complex)
    pn = (np.arange(N2)[:, None] + np.arange(N2)[None, :]) % N2
    for q in range(Nk):
        Gkq = Gf[kadd[:, q]]
        for n in range(N2):
            Tm = np.einsum('kpac,kpdb->abcd', Gkq[:, pn[n]], Gf)
            chi[q, n] = -w*Tm[ol[None, :, 0], ol[None, :, 1], ol[:, None, 0], ol[:, None, 1]]
    Vd = np.empty_like(chi)
    eye = np.eye(Nchi)
    for q in range(Nk):
        for n in range(N2):
            if n == Nw:
                Vd[q, n] = -0.5*VF
                continue
            c1 = chi[q, n] @ VF
            Vd[q, n] = -0.5*VF + VF @ np.linalg.solve(eye + c1, c1)
    ichi = -np.ones((Norb, Norb), int)
    for l in range(Nchi):
        ichi[ol[l, 0], ol[l, 1]] = l
    Vt = np.zeros((Nk, N2, Norb, Norb, Norb, Norb), complex)            # [q, v, a, b, c, d]
    for a in range(Norb):
        for b in range(Norb):
            for c in range(Norb):
                for d in range(Norb):
                    Vt[:, :, a, b, c, d] = Vd[:, :, ichi[c, d], ichi[a, b]]
    pm = (np.arange(N2)[:, None] - np.arange(N2)[None, :]) % N2
    mw = N2 - 1 - np.arange(N2)
    dim = Nk*Nw*Norb*Norb
    K = np.zeros((dim, dim), complex)
    for col in range(dim):
        D = np.zeros(dim, complex)
        D[col] = 1.0
        D = D.reshape(Nk, Nw, Norb, Norb)
        Df = np.zeros((Nk, N2, Norb, Norb), complex)
        Df[:, :Nw] = D
        for p in range(Nw, N2):
            Df[:, p] = -np.swapaxes(D[kmq, N2 - 1 - p], 1, 2)
        Ff = -np.einsum('kpab,kpbc,kpdc->kpad', Gf[kq], Df, Gf[km][:, mw])
        new = np.empty((Nk, Nw, Norb, Norb), complex)
        for k in range(Nk):
            Fs = Ff[ksub[k]]
            for p in range(Nw):
                new[k, p] = -w*np.einsum('qnabcd,qnbc->ad', Vt, Fs[:, pm[p]])
        K[:, col] = new.reshape(-1)
    return chi[:, :Nw], K


def _two_orbital_dxz_dyz(t1=0.5, t2=0.05, t4=0.1):
    """dxz/dyz-like two-orbital model with inter-orbital hybridization -4 t4 sin kx sin ky."""
    H = {}

    def add(R, a, b, v):
        H.setdefault(R, np.zeros((2, 2), complex))[a, b] += v
    add((0, 0), 0, 0, 0.0)
    for s in (1, -1):
        add((s, 0), 0, 0, -t1); add((0, s), 0, 0, -t2)
        add((s, 0), 1, 1, -t2); add((0, s), 1, 1, -t1)
    for (rx, ry), v in (((1, 1), t4), ((-1, -1), t4), ((1, -1), -t4), ((-1, 1), -t4)):
        add((rx, ry), 0, 1, v); add((rx, ry), 1, 0, v)
    rvec = np.array([[*R, 0] for R in H], dtype=np.float64)
    return rvec, np.ascontiguousarray(np.array([H[R] for R in H]))


def _nosoc_pairs(grid, N, temp, Gk, uni, olist, Smat, Cmat, branches, eps=1e-10, m=80):
    """Solve each requested channel from the same normal state. The solver overwrites chi."""
    klist, kmap, invk = grid
    n = len(Gk)
    with T.silence():
        chi, _ = F.get_chi0(Smat, Cmat, Gk, olist, kmap, invk, temp, N, N, 1)
        return {gs: F.linearized_eliashberg(chi.copy(), Gk, uni, P.get_initial_gap(klist, n, gs),
                                            Smat, Cmat, olist, np.ones(n), kmap, invk, N, N, 1, temp,
                                            gs, eps=eps, arnoldi_m=m) for gs in branches}


def _soc_pairs(grid, N, temp, Gk, uni, ol2, slist, invs, Vmat, branches, eps=1e-10, m=80):
    """Solve each requested channel of lin_eliash_soc from the same normal state. The solver overwrites chi."""
    klist, kmap, invk = grid
    n = len(slist)
    with T.silence():
        chi, sg, sg2, isc = F.get_chi0_soc(Vmat, Gk, ol2, slist, kmap, invk, invs, temp, N, N, 1)
        pairs = {}
        for gs in branches:
            seed = P.get_initial_gap(klist, n, 1 if gs > 0 else -1)
            pairs[gs] = F.linearized_eliashberg_soc(chi.copy(), Gk, uni, seed, Vmat, sg, sg2, np.ones(n),
                                                    slist, ol2, kmap, invk, invs, isc, N, N, 1, temp, gs,
                                                    eps=eps, arnoldi_m=m)
    return pairs


def _minus_k(kmap, N):
    """Full-list index of -k on the N x N x 1 mesh."""
    flat = {tuple(k): i for i, k in enumerate(kmap)}
    return np.array([flat[tuple((-k) % [N, N, 1])] for k in kmap])


def _compare_interaction_cache(Nw, temp, dimensions):
    """Compare cached and uncached chi0 and gap solves in a tilted field."""
    from unittest.mock import patch

    Nx, Ny = 6, 5
    kmap, klist = _full_mesh(Nx, Ny)
    eig, uni = F.get_eig(_rashba_zeeman_hk(klist, h=(0.07, 0.12, 0.15)))
    Gk = F.gen_Green0(eig, uni, -0.3, temp, Nw)
    slist, _, olist, _, Vmat = _spin_half(1.2)
    with patch.dict(os.environ, PYRPA_NOSYM_CACHE_MB='0'):
        reference = F.get_chi0_nosym(Gk, olist, kmap, temp, Nx, Ny, 1)
    with patch.dict(os.environ, PYRPA_NOSYM_CACHE_MB='8'):
        chi = F.get_chi0_nosym(Gk, olist, kmap, temp, Nx, Ny, 1)
        # The two legs need different sets of ordered G_ab for a partial pair list.
        subset = np.asfortranarray(olist[::2])
        partial = F.get_chi0_nosym(Gk, subset, kmap, temp, Nx, Ny, 1)
    np.testing.assert_allclose(chi, reference, atol=1e-13, rtol=1e-12)
    np.testing.assert_allclose(partial, reference[::2, ::2], atol=1e-13, rtol=1e-12)
    inputs = _nosym_inputs(Gk, olist, Vmat, kmap, Nx, Ny, temp, slist, seed=133, chi=chi)
    original = inputs['Vdelta'].copy()

    for invalid in ([], [(1, 2)], [1, 2, 0]):
        T.assert_raises(ValueError, F.linearized_eliashberg_nosym_scan, **inputs, qlist=invalid)
    # An error after planning the FFT must leave subsequent solves usable.
    bad = dict(inputs, init_delta=np.zeros_like(inputs['init_delta']))
    with T.silence():
        T.assert_raises(F.FortranError, F.linearized_eliashberg_nosym_scan, **bad, qlist=[(0, 0, 0), (1, 0, 0)])
    for m in dimensions:
        qlist = [(1, -2, 0), (2, 1, 0)]
        with T.silence(), patch.dict(os.environ, PYRPA_NOSYM_CACHE_MB='0'):
            pairs = [F.linearized_eliashberg_nosym(**inputs, iQ=q, arnoldi_m=m, itemax=5) for q in qlist]
        # Reverse the order for Arnoldi to test selection of both the first and last gap.
        if m:
            qlist.reverse()
            pairs.reverse()
        with T.silence(), patch.dict(os.environ, PYRPA_NOSYM_CACHE_MB='8'):
            gap, got, ibest = F.linearized_eliashberg_nosym_scan(**inputs, qlist=qlist, arnoldi_m=m, itemax=5)
        assert np.array_equal(inputs['Vdelta'], original)
        lam = [pair[1] for pair in pairs]
        np.testing.assert_allclose(got, lam, atol=1e-12, rtol=1e-11)
        assert ibest == np.argmax(lam)
        ref = pairs[ibest][0]
        phase = np.vdot(gap, ref)
        np.testing.assert_allclose(gap*(phase/abs(phase)), ref, atol=1e-10, rtol=1e-9)


def _triplet_basis(km, Nw):
    """Basis of the odd-parity Sz=0 triplet sector, including odd-frequency admixtures."""
    def proj(v):                                # Sz=0, spin-swap symmetric, odd parity
        D = v.reshape(len(km), Nw, 4, 4).copy()
        D[:, :, :2, :2] = 0
        D[:, :, 2:, 2:] = 0
        sw = D.copy()
        sw[:, :, :2, 2:], sw[:, :, 2:, :2] = D[:, :, 2:, :2], D[:, :, :2, 2:]
        D = 0.5*(D + sw)
        return (0.5*(D - D[km])).reshape(-1)
    u, sv, _ = np.linalg.svd(np.array([proj(e) for e in np.eye(len(km)*Nw*4*4)]).T)
    return u[:, sv > 0.5]


def _check_triplet(pair, K, B, invk, trim, J):
    """Embed the spinless solver's gap in the full kernel and check the leading triplet."""
    d, lam = pair
    A = np.array([(1 if s == 0 else -1)*d[:, :, :, ik - 1].transpose(2, 1, 0) for ik, s, _ in invk])
    assert np.abs(A[trim]).max() < 1e-12*np.abs(A).max()                 # odd parity at TRIM
    Ad = np.conj(np.swapaxes(A, 2, 3))
    assert np.linalg.norm(A - np.vdot(Ad, A)/abs(np.vdot(Ad, A))*Ad) < 1e-12*np.linalg.norm(A)
    X = np.zeros((*A.shape[:2], 4, 4), complex)
    X[:, :, :2, 2:] = X[:, :, 2:, :2] = A                             # Sz=0 triplet, d_z
    x = X.reshape(-1)
    kx = K @ x
    assert np.linalg.norm(kx - lam*x) < 1e-10*np.linalg.norm(kx), (J, lam)
    assert abs(lam - np.linalg.eigvals(B.conj().T @ K @ B).real.max()) < 1e-9, (J, lam)


# --------------------------------------------------------------------------- #
#  tests
# --------------------------------------------------------------------------- #
def test_nosym_full_mesh_bands_follow_kmap():
    """Check spin doubling and the FFT-to-gap permutation for a non-orthogonal basis (S != 1) on a 3D mesh."""
    from libs.plibs._eliash_nosym import _full_mesh_bands

    mesh = (12, 10, 6)
    rng = np.random.default_rng(381)
    half = rng.integers(-12, 13, size=(20, 3)).astype(float)
    r = np.concatenate([np.zeros((1, 3)), half, -half])
    a = 0.05*(rng.normal(size=(21, 2, 2)) + 1j*rng.normal(size=(21, 2, 2)))
    # -R carries the conjugate transpose of R, so H(k) and S(k) are Hermitian.
    h = np.concatenate([a[:1] + a[:1].conj().transpose(0, 2, 1), a[1:], a[1:].conj().transpose(0, 2, 1)])
    s = 0.01*h
    s[0] = np.eye(2)
    h2, s2, slist, invs = P.spin_double_model(h, s)
    np.testing.assert_array_equal(h2, np.kron(np.eye(2), h))
    np.testing.assert_array_equal(s2, np.kron(np.eye(2), s))
    h2 = P.add_zeeman(h2, s2, r, slist, invs, [0.07, 0.12, 0.15])
    kmap, k, e, u = _full_mesh_bands(*mesh, h2, s2, r)
    km_ref, k_ref = _full_mesh(*mesh)
    np.testing.assert_array_equal(kmap, km_ref)
    np.testing.assert_allclose(k, k_ref, atol=2e-16, rtol=0)
    er, ur = P.get_eigs(k_ref, h2, s2, r)
    np.testing.assert_allclose(e, er, atol=2e-13, rtol=1e-13)
    # Compare G0 so the arbitrary phases of the band eigenvectors cancel.
    np.testing.assert_allclose(F.gen_Green0(e, u, -0.3, 0.06, 2), F.gen_Green0(er, ur, -0.3, 0.06, 2),
                               atol=2e-12, rtol=1e-12)


def test_gap_character_nosym_full_mesh():
    """Independent complex amplitudes at every k, with a shuffled 3D mesh and mixed spin labels."""
    rng = np.random.default_rng(2026)
    mesh = (9, 8, 7)
    kmap = np.indices(mesh).reshape(3, -1).T
    order = rng.permutation(len(kmap))
    slist = np.array([1, -1, -1, 1])
    shape = (4, 4, 9, *mesh)
    gap = rng.normal(size=shape) + 1j*rng.normal(size=shape)
    delta = np.ascontiguousarray(gap.reshape(4, 4, 9, -1)[..., order])
    delta.setflags(write=False)
    total = np.sum(abs(gap)**2)
    equal = np.sum(abs(gap[np.equal.outer(slist, slist)])**2)/total
    for q in [(0, 0, 0), (2, -1, 3)]:
        # Work on the rectangular mesh directly, independently of the kmap lookup.
        neg = -gap.swapaxes(0, 1)
        for axis, (n, shift) in enumerate(zip(mesh, q), start=3):
            neg = np.take(neg, (-np.arange(n)-shift) % n, axis=axis)
        even = np.sum(abs(0.5*(gap+neg))**2)/total
        odd = np.sum(abs(0.5*(gap-neg))**2)/total
        info = P.gap_character_nosym(delta, kmap[order], slist, *mesh, q)
        ref = dict(even_freq=even, odd_freq=odd, equal_spin=equal, opposite_spin=1.-equal)
        assert info.keys() == ref.keys()
        for key in ref:
            np.testing.assert_allclose(info[key], ref[key], atol=1e-14, rtol=1e-13)
    np.testing.assert_array_equal(delta, gap.reshape(4, 4, 9, -1)[..., order])


def test_gap_character_nosym_pauli_exchange():
    """Only the exchanged pair at -k-Q contributes to the negative frequency, without conjugation."""
    kmap, _ = _full_mesh(5, 1)
    slist = np.array([1, -1])
    delta = np.zeros((2, 2, 1, 5), complex)
    delta[1, 0, 0, kmap[:, 0] == 1] = 1.+2.j
    for sign, even in [(0, 0.5), (-1, 1.), (1, 0.)]:
        delta[0, 1, 0, kmap[:, 0] == 3] = sign*(1.+2.j)  # -1-1 = 3 mod 5
        info = P.gap_character_nosym(delta, kmap, slist, 5, 1, 1, (1, 0, 0))
        assert info == dict(even_freq=even, odd_freq=1.-even, equal_spin=0., opposite_spin=1.)
    T.assert_raises(ValueError, P.gap_character_nosym, delta, kmap+1, slist, 5, 1, 1)
    T.assert_raises(ValueError, P.gap_character_nosym, delta, kmap, slist[:1], 5, 1, 1)


def test_nosym_chi0_and_kernel_match_bruteforce_without_symmetry():
    """Rashba + Zeeman (no TRS, no inversion): chi0 and the leading eigenvalue of the
    nosym kernel equal an independent numpy implementation, also at finite Q."""
    Nx = Ny = 4
    Nw, temp, mu, U = 4, 0.1, -0.3, 2.0
    kmap, klist = _full_mesh(Nx, Ny)
    eig, uni = F.get_eig(_rashba_zeeman_hk(klist))
    Gk = F.gen_Green0(eig, uni, mu, temp, Nw)
    slist, invs, olist, site, Vmat = _spin_half(U)
    with T.silence():
        chi = F.get_chi0_nosym(Gk, olist, kmap, temp, Nx, Ny, 1)
    inputs = _nosym_inputs(Gk, olist, Vmat, kmap, Nx, Ny, temp, slist, chi=chi.copy())
    GF, VF = Gk.transpose(3, 2, 1, 0), Vmat.T
    qlist = [(0, 0, 0), (1, 2, 0)]
    with T.silence():
        _, lambdas, ibest = F.linearized_eliashberg_nosym_scan(**inputs, qlist=qlist, eps=1e-10, arnoldi_m=80)
    assert ibest == np.argmax(lambdas)
    for iQ, lam in zip(qlist, lambdas):
        chib, K = _bruteforce_chi0_kernel(GF, VF, olist, temp, kmap, Nx, Ny, iQ[:2])
        assert np.abs(chi.transpose(3, 2, 1, 0) - chib).max() < 1e-13
        ev = np.linalg.eigvals(K)
        lam_ref = ev[np.argmax(ev.real)]
        assert abs(lam_ref.imag) < 1e-12
        assert abs(lam - lam_ref.real) < 1e-11, (iQ, lam, lam_ref)


def test_nosym_interaction_cache():
    """Power iteration and a resolved Arnoldi pair, both on the same interaction."""
    _compare_interaction_cache(8, 0.06, (0, 40))


def test_one_orbital_singlet_and_triplet_nosoc_soc_and_nosym(tmp_path):
    """tx != ty mixes d and s, so a double-counted bare term would split the singlet eigenvalues.
    A p_x seed must stay in the odd-parity Sz=0 triplet sector with even frequency."""
    N, Nw, temp, mu, U = 8, 32, 0.05, 0.2, 2.0
    md = T.one_orbital_square(Nx=N, Ny=N, Nw=Nw, temp=temp, mu=mu, tx=1.0, ty=0.5, U=U)
    grid = md['klist'], md['kmap'], md['invk']
    normal = _nosoc_pairs(grid, N, temp, md['Gk'], md['uni'], md['olist'], md['Smat'], md['Cmat'], (1, -1))
    ham2, _, slist, invs = P.spin_double_model(md['ham_r'], [])
    ol2, site2 = P.spin_double_chiolist(md['olist'], md['site'], 1)
    eig2, uni2 = P.get_eigs(md['klist'], ham2, [], md['rvec'])
    Gk2 = F.gen_Green0(eig2, uni2, mu, temp, Nw)
    Vmat = F.gen_Vmatrix(ol2, slist, site2, invs, U, 0.0)
    soc = _soc_pairs(grid, N, temp, Gk2, uni2, ol2, slist, invs, Vmat, (1, -1))
    for gs, tol in ((1, 1e-9), (-1, 1e-10)):
        assert abs(normal[gs][1] - soc[gs][1]) < tol, (gs, normal[gs][1], soc[gs][1])
    d = soc[-1][0]
    ch = P.gap_character_nosym(d, md['kmap'], slist, N, N, 1)
    assert ch['even_freq'] > 0.999 and ch['equal_spin'] < 1e-12
    assert np.linalg.norm(d + d[..., _minus_k(md['kmap'], N)]) < 1e-8*np.linalg.norm(d)

    lam_n = normal[1][1]
    with contextlib.chdir(tmp_path), T.silence():
        res = P.calc_lin_eliash_nosym(N, N, 1, Nw, md['ham_r'], [], md['rvec'], mu, temp, md['olist'],
                                      md['site'], False, U, 0.0, 1, False, arnoldi_m=80, eps=1e-10, sw_out=False)
    if res['character']['even_freq'] > 0.99:   # leading solution is the even-frequency singlet
        assert abs(res['best_lambda'] - lam_n) < 1e-8, (res['best_lambda'], lam_n)
    else:                                        # an odd-frequency state leads: it must lie above
        assert res['best_lambda'] > lam_n


def test_zeeman_field_resolves_mu_at_fixed_filling(tmp_path):
    """With fill given, the nosym driver re-solves mu for the Zeeman-split bands: a vanishing
    field returns the mu of get_mu for the spinless model (spin doubling, fill per spin), and a
    finite field keeps the electron count 2*fill on the same mesh."""
    md = T.one_orbital_square(Nx=8, Ny=8, Nw=16, temp=0.05, mu=0.0, tx=1.0, ty=0.7)
    temp, fill, h = 0.05, 0.4, 0.3
    mu0 = P.get_mu(md['ham_r'], [], md['rvec'], np.eye(3), temp, fill)
    run = lambda hv, f: P.calc_lin_eliash_nosym(8, 8, 1, 16, md['ham_r'], [], md['rvec'], mu0, temp, md['olist'],
                                                md['site'], False, 1.0, 0.0, 1, False, hvec=hv, arnoldi_m=10,
                                                sw_out=False, fill=f)
    with contextlib.chdir(tmp_path), T.silence():
        r_tiny = run((0.0, 0.0, 1.0e-9), fill)
        r_h = run((0.0, 0.0, h), fill)
    assert abs(r_tiny['mu']-mu0) < 1e-6
    # electron count of the Zeeman-split bands at the re-solved mu, on get_mu's mesh
    ham2, _, sl, iv = P.spin_double_model(md['ham_r'], [])
    ham2 = P.add_zeeman(ham2, [], md['rvec'], sl, iv, np.array([0.0, 0.0, h]))
    Nk, eig, _ = P.get_emesh(40, 40, 40, ham2, [], md['rvec'], np.eye(3))
    n = F.get_ffermi(eig, r_h['mu'], temp).sum()/Nk
    assert abs(n-2*fill) < 1e-8, n
    assert abs(r_h['mu']-mu0) > 1e-4                 # this band is not particle-hole symmetric: mu moves


def test_multiorbital_triplet_eigenpair_and_soc_branch_tracking():
    """Check both solvers against the full kernel at zero SOC. For finite SOC, gap_sym=±1
    must follow the singlet/triplet branch continuously even if an odd-frequency state leads
    the parity sector. gap_sym=-10 must follow the largest eigenvalue of the entire kernel."""
    N, Nw, temp, mu, U = 4, 4, 0.1, 0.35, 1.0
    rvec, ham_r = _two_orbital_dxz_dyz()
    ham0, _, slist, invs = P.spin_double_model(ham_r, [])
    r0 = np.flatnonzero(~rvec.any(axis=1))[0]
    olist, site = P.get_chi_orb_list(2, [2])
    ol2, site2 = P.spin_double_chiolist(olist, site, 2)
    grid = klist, kmap, invk = F.gen_irr_k_TRS(N, N, 1)
    km = _minus_k(kmap, N)
    trim = np.all((2*kmap) % [N, N, 1] == 0, axis=1)
    B = _triplet_basis(km, Nw)
    eig, uni = P.get_eigs(klist, ham_r, [], rvec)
    Gk = F.gen_Green0(eig, uni, mu, temp, Nw)

    def singlet_weight(X):
        ud, du = X[:, :, :2, 2:], X[:, :, 2:, :2]
        ws = np.linalg.norm(ud - du)**2
        return ws/(ws + np.linalg.norm(ud + du)**2
                   + 2*np.linalg.norm(X[:, :, :2, :2])**2 + 2*np.linalg.norm(X[:, :, 2:, 2:])**2)

    lam = {}
    for lso in (0.0, 1e-8, 0.2):
        ham2 = ham0.copy()
        ham2[r0] += 0.5*lso*np.kron(_SZ, _SY)
        eig2, uni2 = P.get_eigs(klist, ham2, [], rvec)
        Gk2 = F.gen_Green0(eig2, uni2, mu, temp, Nw)
        ef, uf = P.get_eigs(kmap/np.array([N, N, 1]), ham2, [], rvec)
        Gf = F.gen_Green0(ef, uf, mu, temp, Nw)
        # J=0 is an additional triplet regression at zero SOC only.
        for J in ((0.0, 0.3) if lso == 0 else (0.3,)):
            Vmat = F.gen_Vmatrix(ol2, slist, site2, invs, U, J)
            _, K = _bruteforce_chi0_kernel(Gf.transpose(3, 2, 1, 0), Vmat.T, ol2, temp, kmap, N, N, (0, 0))
            branches = (-1,) if J == 0 else (1, -1, -10)
            soc = _soc_pairs(grid, N, temp, Gk2, uni2, ol2, slist, invs, Vmat, branches, eps=1e-12, m=200)
            if lso == 0:
                S, C = F.gen_SCmatrix(olist, site, U, J)
                normal = _nosoc_pairs(grid, N, temp, Gk, uni, olist, S, C, (-1,) if J == 0 else (1, -1),
                                      eps=1e-12, m=200)
                _check_triplet(normal[-1], K, B, invk, trim, J)
                for gs, (_, ln) in normal.items():
                    assert abs(soc[gs][1] - ln) < (1e-10 if gs == -1 else 1e-9), (J, gs, soc[gs][1], ln)
            for gs, (d, lm) in soc.items():
                X = d.transpose(3, 2, 1, 0)
                x = X.reshape(-1)
                kx = K @ x
                assert np.linalg.norm(kx - lm*x) < 1e-10*np.linalg.norm(kx), (J, lso, gs)
                if gs == -10:
                    assert abs(lm - np.linalg.eigvals(K).real.max()) < 1e-9, (lso, lm)
                else:
                    assert np.linalg.norm(X - gs*X[km]) < 1e-12*np.linalg.norm(X), (J, lso, gs)
                    w = singlet_weight(X)
                    assert (w > 0.5) == (gs > 0), (J, lso, gs, w)
                    if J == 0.3:
                        lam[lso, gs] = lm
    for gs in (1, -1):
        assert abs(lam[0.0, gs] - lam[1e-8, gs]) < 1e-7, (gs, lam[0.0, gs], lam[1e-8, gs])  # continuous


def test_soc_band_gap_is_gauge_covariant_with_physical_parity():
    """conv_delta_orb_to_band_soc must not depend on the basis chosen inside Kramers-degenerate
    band pairs, for singlets and triplets; the band gap is even (singlet) / odd (triplet) in k."""
    rvec, ham_r = _two_orbital_dxz_dyz()
    rng = np.random.default_rng(1)
    N = 8
    grid = klist, kmap, invk = F.gen_irr_k_TRS(N, N, 1)
    km = _minus_k(kmap, N)
    ham2, _, slist, invs = P.spin_double_model(ham_r, [])
    ol2, site2 = P.spin_double_chiolist(*P.get_chi_orb_list(2, [2]), 2)
    eig, uni = P.get_eigs(klist, ham2, [], rvec)
    Gk = F.gen_Green0(eig, uni, 0.35, 0.03, 32)
    Vmat = F.gen_Vmatrix(ol2, slist, site2, invs, 1.0, 0.3)
    soc = _soc_pairs(grid, N, 0.03, Gk, uni, ol2, slist, invs, Vmat, (1, -1))
    for gs, (delta, _) in soc.items():
        uni_b = uni.copy()
        for k in range(len(uni)):
            for j in range(0, uni.shape[1], 2):               # rows of uni[k] are the eigenvectors
                q, _ = np.linalg.qr(rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2)))
                uni_b[k][j:j+2, :] = q.T @ uni[k][j:j+2, :]
        bA = F.conv_delta_orb_to_band_soc(delta, uni, invk, invs, slist, gs)
        bB = F.conv_delta_orb_to_band_soc(delta, uni_b, invk, invs, slist, gs)
        dA = np.array([bA[n, n] for n in range(len(bA))])
        dB = np.array([bB[n, n] for n in range(len(bB))])
        assert np.abs(np.abs(dA) - np.abs(dB)).max() < 1e-12 * max(1.0, np.abs(dA).max()) + 1e-14
        assert np.linalg.norm(dA - gs*dA[:, km]) < 1e-10*np.linalg.norm(dA)


def test_fflo_pair_momentum_obeys_gauge_shift():
    """H_A(k) = H(k+A) shifts both pair partners by A: lambda_{H_A}(Q) = lambda_H(Q+2A)."""
    Nx = Ny = 8
    Nw, temp, mu, U = 16, 0.05, -0.6, 2.0
    kmap, klist = _full_mesh(Nx, Ny)
    slist, invs, olist, site, Vmat = _spin_half(U)
    A = (1, 2)
    inputs = {}
    for lab, shift in (('H', (0.0, 0.0)), ('HA', (A[0]/Nx, A[1]/Ny))):
        eig, uni = F.get_eig(_rashba_zeeman_hk(klist, tp=-0.25, alpha=0.3, h=(0, 0, 0.1), shift=shift))
        g = F.gen_Green0(eig, uni, mu, temp, Nw)
        inputs[lab] = _nosym_inputs(g, olist, Vmat, kmap, Nx, Ny, temp, slist)
    for Q in ((0, 0), (1, 1)):
        la = _nosym_lambda(inputs['HA'], iQ=(*Q, 0), m=80)
        lb = _nosym_lambda(inputs['H'], iQ=(Q[0] + 2*A[0], Q[1] + 2*A[1], 0), m=80)
        assert abs(la - lb) < 1e-9, (Q, la, lb)


def test_calc_lin_eliash_nosym_zeeman_spin_rotation_and_pauli_suppression(tmp_path):
    """Without SOC the Zeeman direction is irrelevant (hx = hz), and the field suppresses the
    singlet lambda; also exercises the plibs flow (spin doubling, Zeeman term, Q loop, output)."""
    md = T.one_orbital_square(Nx=16, Ny=16, Nw=64, temp=0.04, mu=-0.6, tx=1.0, ty=1.0)
    rvec = np.vstack([md['rvec'], [[1, 1, 0], [1, -1, 0], [-1, 1, 0], [-1, -1, 0]]])
    ham_r = np.ascontiguousarray(np.concatenate([md['ham_r'], np.full((4, 1, 1), 0.25, dtype=np.complex128)]))
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        lam = {}
        with T.silence():
            for lab, h in (('0', (0, 0, 0)), ('z', (0, 0, 0.1)), ('x', (0.1, 0, 0))):
                r = P.calc_lin_eliash_nosym(16, 16, 1, 64, ham_r, [], rvec, -0.6, 0.04, md['olist'], md['site'],
                                            False, 2.0, 0.0, 1, False, hvec=h, qlist=[[0, 0, 0], [1, 0, 0]],
                                            arnoldi_m=60, eps=1e-10, sw_out=(lab == 'z'))
                lam[lab] = r['best_lambda']
                assert r['character']['even_freq'] > 0.99
        assert os.path.exists('lambda_Q.dat') and os.path.exists('gap_nosym.npz')
        table = np.loadtxt('lambda_Q.dat')
        np.testing.assert_array_equal(table[:, :3], [[0, 0, 0], [1, 0, 0]])
        with np.load('gap_nosym.npz') as saved:
            np.testing.assert_array_equal(saved['iQ'], table[np.argmax(table[:, 6]), :3])
        assert abs(table[:, 6].max() - lam['z']) < 1e-8
    finally:
        os.chdir(cwd)
    assert abs(lam['x'] - lam['z']) < 1e-9, lam
    assert lam['z'] < lam['0'], lam


def test_nosym_gap_is_an_eigenvector_at_finite_q():
    """The returned gap satisfies K.x = lambda*x of the brute-force kernel. Small lambda takes the deflated
    second pass, whose raw solution misses the component along the negative eigenvector at Q != 0."""
    N, Nw, temp, mu, U = 4, 4, 0.1, -0.3, 2.0
    kmap, klist = _full_mesh(N, N)
    eig, uni = F.get_eig(_rashba_zeeman_hk(klist))
    Gk = F.gen_Green0(eig, uni, mu, temp, Nw)
    slist, invs, olist, site, Vmat = _spin_half(U)
    inputs = _nosym_inputs(Gk, olist, Vmat, kmap, N, N, temp, slist)
    qlist = [(1, 2, 0), (0, 0, 0)]
    kernels = [_bruteforce_chi0_kernel(Gk.transpose(3, 2, 1, 0), Vmat.T, olist, temp, kmap, N, N, q[:2])[1]
               for q in qlist]
    for m, eps, tol in ((80, 1e-10, 1e-12), (0, 1e-7, 1e-5)):
        with T.silence():
            delta, lam, ibest, det = F.linearized_eliashberg_nosym_scan(**inputs, qlist=qlist, eps=eps, arnoldi_m=m,
                                                                        itemax=2000, sw_detail=True)
        assert np.all(lam < 0.1)                    # both solved by the deflated pass
        np.testing.assert_array_equal(det['gap'][ibest], delta[:, :, 0])
        x = delta.transpose(3, 2, 1, 0).reshape(-1)
        assert np.linalg.norm(kernels[ibest] @ x - lam[ibest]*x) < tol*np.linalg.norm(x), m
        assert det['residual'].max() < tol, det['residual']
        with T.silence():
            x = F.linearized_eliashberg_nosym(**inputs, iQ=qlist[0], eps=eps, arnoldi_m=m, itemax=2000)[0]
        x = x.transpose(3, 2, 1, 0).reshape(-1)
        assert np.linalg.norm(kernels[0] @ x - lam[0]*x) < tol*np.linalg.norm(x), m


def test_nosym_scan_follows_the_requested_channel():
    """branch=1/-1 returns the largest eigenvalue of the brute-force kernel among the eigenvectors with
    more than 1/4 of singlet/triplet even-frequency weight, branch=0 the largest of all, also for a weakly spin-mixing model at Q != 0."""
    N, Nw, temp, mu, U = 4, 4, 0.1, -0.3, 2.0
    kmap, klist = _full_mesh(N, N)
    kx, ky = 2*np.pi*klist[:, 0], 2*np.pi*klist[:, 1]
    hk = np.zeros((len(klist), 2, 2), dtype=np.complex128)
    e = -2*(np.cos(kx)+0.7*np.cos(ky))
    hk[:, 0, 0], hk[:, 1, 1] = e+0.05, e-0.05
    hk[:, 0, 1] = 0.02*(np.sin(ky)+1j*np.sin(kx))
    hk[:, 1, 0] = hk[:, 0, 1].conj()
    eig, uni = F.get_eig(hk)
    Gk = F.gen_Green0(eig, uni, mu, temp, Nw)
    slist, invs, olist, site, Vmat = _spin_half(U)
    inputs = _nosym_inputs(Gk, olist, Vmat, kmap, N, N, temp, slist)
    iQ, found = (1, 0, 0), {}
    K = _bruteforce_chi0_kernel(Gk.transpose(3, 2, 1, 0), Vmat.T, olist, temp, kmap, N, N, iQ[:2])[1]
    ev, vec = np.linalg.eig(K)
    for i in np.argsort(-ev.real):
        x = vec[:, i].reshape(len(kmap), Nw, 2, 2).transpose(3, 2, 1, 0)
        w = sum(P.nosym_gap_channels(x[:, :, j], kmap, slist, invs, (N, N, 1), iQ)['weight']
                * np.linalg.norm(x[:, :, j])**2 for j in range(Nw))/np.linalg.norm(x)**2
        found.setdefault(0, ev[i])
        for lab, c in ((1, 0), (-1, 2)):
            if w[c] > 0.25:
                found.setdefault(lab, ev[i])
    for lab in (0, 1, -1):
        with T.silence():
            _, lam, _, det = F.linearized_eliashberg_nosym_scan(**inputs, qlist=[iQ], eps=1e-10, arnoldi_m=120,
                                                                sw_detail=True, branch=lab, slist=slist, invs=invs)
        assert abs(lam[0] - found[lab].real) < 1e-7 and det['residual'][0] < 1e-7, (lab, lam, found)
    assert len({round(v.real, 9) for v in found.values()}) > 1, found
    T.assert_raises(ValueError, F.linearized_eliashberg_nosym_scan, **inputs, qlist=[iQ], branch=1)


def test_centered_gap_wannier_shifts_to_the_pair_centre():
    """A gap known as a function of the centre p = k+Q/2 is recovered at any p, for even and odd meshes
    and for Q/2 off the mesh."""
    rng = np.random.default_rng(5)
    R = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0], [1, 1, 0], [-1, 0, 1]])
    A = rng.normal(size=(2, 2, len(R))) + 1j*rng.normal(size=(2, 2, len(R)))
    f = lambda p: np.tensordot(A, np.exp(-2j*np.pi*(R @ np.asarray(p).T)), axes=(2, 0))
    for mesh in ((6, 5, 4), (5, 8, 3)):
        kmap = np.stack(np.meshgrid(*map(np.arange, mesh), indexing='ij'), axis=-1).reshape(-1, 3)
        kmap = kmap[rng.permutation(len(kmap))]
        for iQ in ((0, 0, 0), (1, 0, 0), (3, -1, 1)):
            q = np.array(iQ)/np.array(mesh)
            gR, rv = P.centered_gap_wannier(f(kmap/np.array(mesh)+0.5*q), kmap, mesh, iQ, zero_tol=1e-12)
            p = rng.random((7, 3))
            got = np.tensordot(gR, np.exp(-2j*np.pi*(rv @ p.T)), axes=(2, 0))
            np.testing.assert_allclose(got, f(p), atol=1e-12)


def test_nosym_gap_output_for_eilenberger(tmp_path):
    """Two-orbital FFLO scan: the exported singlet even-frequency gap is Delta_ab(p) = Delta_ba(-p) about the
    pair centre, its Fermi-surface form factor is even and gauge invariant, the Q=0 file reproduces the
    projection of the Eilenberger code, and a triplet part appears only with the field.
    The hopping list has no R=0 entry in the one-orbital case: the Zeeman term must still work."""
    N, Nw, temp, mu = 8, 16, 0.05, 0.35
    rvec, ham_r = _two_orbital_dxz_dyz()
    olist, site = P.get_chi_orb_list(2, [2])
    qlist = [(0, 0, 0), (1, 0, 0)]
    out = {}
    with contextlib.chdir(tmp_path), T.silence():
        for h in (0.0, 0.1):
            res = P.calc_lin_eliash_nosym(N, N, 1, Nw, ham_r, [], rvec, mu, temp, olist, site, False, 1.0, 0.1, 1,
                                          False, hvec=(h, 0.0, 0.0), qlist=qlist, arnoldi_m=60, avec=np.eye(3),
                                          fs_mesh=40)
            files = []
            for q in qlist:
                with np.load('gap_nosym_Q_%d_%d_%d.npz' % q) as z:
                    files.append({k: z[k] for k in z.files})
            with np.load('gap_nosym_fs.npz') as z:
                out[h] = res, files, {k: z[k] for k in z.files}
            if h == 0.0:
                fs = P.build_wannier_fs(rvec, ham_r, [], np.eye(3), mu, mesh=40, gauge='trs',
                                        gap_orbital=P.gap_orbital_from_wannier('gap_nosym_Q_0_0_0'))
        md = T.one_orbital_square(Nx=8, Ny=8, Nw=8, temp=0.1, mu=0.0)
        off = np.any(md['rvec'] != 0, axis=1)
        for hop, rv in ((md['ham_r'], md['rvec']), (np.ascontiguousarray(md['ham_r'][off]), md['rvec'][off])):
            r = P.calc_lin_eliash_nosym(8, 8, 1, 8, hop, [], rv, -0.3, 0.1, md['olist'], md['site'], False, 1.0, 0.0,
                                        1, False, hvec=(0, 0, 0.2), arnoldi_m=30, sw_out=False, fill=0.4)
            out.setdefault('hop', []).append(r['best_lambda'])
        # gap_sym=-10: the largest lambda of all channels, whichever seed found it
        args = (8, 8, 1, 8, md['ham_r'], [], md['rvec'], -0.3, 0.1, md['olist'], md['site'], False, 1.0, 0.0)
        lam = {g: P.calc_lin_eliash_nosym(*args, g, False, arnoldi_m=60, sw_out=False)['best_lambda']
               for g in (0, 1, 3, -1, -2, -10)}
    assert abs(out['hop'][0] - out['hop'][1]) < 1e-12
    assert lam[-10] > max(lam.values()) - 1e-8, lam
    for h in (0.0, 0.1):
        res, files, fsgap = out[h]
        assert res['residual'].max() < 1e-6, res['residual']
        assert np.allclose(res['channels'].sum(axis=1), 1.0)
        assert (res['channels'][:, 2:].sum(axis=1) < 1e-10).all() == (h == 0.0), res['channels']
        p = np.random.default_rng(1).random((5, 3))
        for z in files:
            D = lambda k: np.tensordot(z['gap'][:, :, 0], np.exp(-2j*np.pi*(z['rvec'] @ k.T)), axes=(2, 0))
            np.testing.assert_allclose(D(p), D(-p).swapaxes(0, 1), atol=1e-4*abs(z['gap']).max()*len(z['rvec']))
        _, uni = P.get_eigs(fsgap['kf'], ham_r, [], rvec)
        u = uni[np.arange(len(uni)), fsgap['band']]
        for q, z in zip(qlist, files):
            f1 = P.nosym_gap_on_fs(z['gap'][:, :, 0], z['rvec'], np.array(q)/N, fsgap['kf'], u, ham_r, rvec)
            ph = np.exp(1j*np.arange(len(u)))[:, None]
            f2 = P.nosym_gap_on_fs(z['gap'][:, :, 0], z['rvec'], np.array(q)/N, -fsgap['kf'], (ph*u).conj(), ham_r, rvec)
            np.testing.assert_allclose(f1, f2, atol=1e-3*abs(f1).max())
        assert abs(fsgap['overlap'][0] - 1.0) < 1e-12 and fsgap['overlap'][1] < 1.0 + 1e-12
    c = np.sum(fs['nf']*fs['phi'].conj()*out[0.0][2]['phi'][0])
    assert abs(abs(c) - 1.0) < 1e-10                # the same form factor up to a phase


# --------------------------------------------------------------------------- #
#  standalone runner (no pytest required)
# --------------------------------------------------------------------------- #
if __name__ == '__main__':
    sys.exit(T.run_standalone(globals()))
