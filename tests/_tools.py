#!/usr/bin/env python
# -*- coding:utf-8 -*-
"""
Shared utilities for the pyrpa test-suite.

Import from a test file living in tests/ as

    import _tools as T

(the directory of the test file is on sys.path both under pytest and when the
file is executed directly).  Contents:

  * output control ........ silence()
  * distributions ......... fermi
  * model builders ........ one_orbital_square, two_orbital_square,
                            band_diagonal_model, mlo_model, cylindrical_fs,
                            full_grid_dispersion
  * exact references ...... exact_chi0_1orb (Lindhard bubble)
  * numerics .............. band_diag_reference, rel_err
  * physics assertions .... assert_hermitian, assert_positive_semidefinite,
                            assert_raises
  * runner ................ run_standalone (shared "no pytest needed" driver),
                            slow (marker for long-running tests, see --runslow)

Requires the Fortran library libfmod.so (cd libs && make FC=ifx SL=MKL).
"""
import contextlib
import inspect
import io
import os
import sys
import tempfile
import time
import pathlib
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import libs.flibs as F
import libs.plibs as P


# --------------------------------------------------------------------------- #
#  output control
# --------------------------------------------------------------------------- #
@contextlib.contextmanager
def silence():
    """Context manager that swallows stdout of the wrapped block at the
    file-descriptor level, so progress lines printed by the Fortran library
    (which bypass sys.stdout) are silenced too.  Python-level prints inside
    the block are also swallowed."""
    sys.stdout.flush()
    saved = os.dup(1)
    devnull = os.open(os.devnull, os.O_WRONLY)
    try:
        os.dup2(devnull, 1)
        with contextlib.redirect_stdout(io.StringIO()):
            yield
    finally:
        sys.stdout.flush()
        os.dup2(saved, 1)
        os.close(saved)
        os.close(devnull)


# --------------------------------------------------------------------------- #
#  distributions
# --------------------------------------------------------------------------- #
def fermi(e, temp, mu=0.0):
    """Overflow-safe Fermi function f((e-mu)/T), element-wise."""
    x = np.atleast_1d(np.asarray(e - mu, dtype=np.float64)) / temp
    out = np.empty_like(x)
    pos = x > 0
    out[pos] = np.exp(-x[pos]) / (1.0 + np.exp(-x[pos]))
    out[~pos] = 1.0 / (1.0 + np.exp(x[~pos]))
    return out.reshape(np.shape(e - mu)) if np.ndim(e - mu) else out[0]


# --------------------------------------------------------------------------- #
#  model builders
# --------------------------------------------------------------------------- #
def full_grid_dispersion(ham_r, rvec, Nx, Ny, Nz=1):
    """Band energies on the full (unreduced) k-grid, shape [Nx,Ny,Nz,Norb].
    Index [ix,iy,iz] corresponds to k = (ix/Nx, iy/Ny, iz/Nz)."""
    ix, iy, iz = np.meshgrid(np.arange(Nx), np.arange(Ny), np.arange(Nz),
                             indexing='ij')
    kf = np.stack([ix.ravel() / Nx, iy.ravel() / Ny, iz.ravel() / Nz], axis=1)
    hk = F.gen_ham(kf, ham_r, rvec)
    ek = np.linalg.eigvalsh(hk)
    return ek.reshape(Nx, Ny, Nz, hk.shape[1])


def one_orbital_square(Nx=8, Ny=8, Nz=1, Nw=64, temp=0.1, mu=0.0,
                       tx=1.0, ty=0.5, U=0.0, J=0.0):
    """One-orbital square-lattice tight-binding bundle for RPA/FLEX tests.

    Nearest-neighbour hoppings -tx (x) and -ty (y); ty != tx keeps the C4
    breaking that exercises the k-map symmetry code.  Returns a dict with
    everything the flibs chi0/FLEX entry points need, plus eps_full
    [Nx,Ny,Nz] for exact references (exact_chi0_1orb)."""
    rvec = np.array(
        [[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]],
        dtype=np.float64,
    )
    ham_r = np.array(
        [[[0.0]], [[-tx]], [[-tx]], [[-ty]], [[-ty]]],
        dtype=np.complex128,
    )
    klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, Nz)
    hamk = F.gen_ham(klist, ham_r, rvec)
    eig, uni = F.get_eig(hamk)
    Gk = F.gen_Green0(eig, uni, mu=mu, temp=temp, Nw=Nw)
    olist, site = P.get_chi_orb_list(1, [1])
    Smat, Cmat = F.gen_SCmatrix(olist, site, U=U, J=J)
    eps_full = full_grid_dispersion(ham_r, rvec, Nx, Ny, Nz)[..., 0]
    plist = np.array([1.0], dtype=np.float64)
    return dict(
        Nx=Nx, Ny=Ny, Nz=Nz, Nw=Nw, temp=temp, mu=mu, rvec=rvec, ham_r=ham_r,
        klist=klist, kmap=kmap, invk=invk, hamk=hamk, eig=eig, uni=uni,
        Gk=Gk, olist=olist, site=site, Smat=Smat, Cmat=Cmat, plist=plist,
        eps_full=eps_full,
    )


def two_orbital_square(Nx=8, Ny=8, Nz=1, Nw=64, temp=0.1, mu=0.0,
                       t1=1.0, t2=0.5, de=0.4, V=0.2, U=0.0, J=0.0):
    """Two-orbital square-lattice bundle: diagonal hoppings -t1/-t2, crystal
    field de on orbital 2 and a constant on-site hybridization V.  The bands
    are exactly e_pm(k) = (e1+e2)/2 +- sqrt(((e1-e2)/2)^2 + V^2) with
    e1 = -2 t1 (cx+cy), e2 = -2 t2 (cx+cy) + de, so eigen-decomposition
    dependent code can be checked against a closed form."""
    rvec = np.array(
        [[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]],
        dtype=np.float64,
    )
    onsite = np.array([[0.0, V], [V, de]])
    hop = lambda t1_, t2_: np.diag([-t1_, -t2_]).astype(np.complex128)
    ham_r = np.array(
        [onsite, hop(t1, t2), hop(t1, t2), hop(t1, t2), hop(t1, t2)],
        dtype=np.complex128,
    )
    klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, Nz)
    hamk = F.gen_ham(klist, ham_r, rvec)
    eig, uni = F.get_eig(hamk)
    Gk = F.gen_Green0(eig, uni, mu=mu, temp=temp, Nw=Nw)
    olist, site = P.get_chi_orb_list(2, [2])
    Smat, Cmat = F.gen_SCmatrix(olist, site, U=U, J=J)
    plist = np.array([1.0, 1.0], dtype=np.float64)
    return dict(
        Nx=Nx, Ny=Ny, Nz=Nz, Nw=Nw, temp=temp, mu=mu, rvec=rvec, ham_r=ham_r,
        t1=t1, t2=t2, de=de, V=V,
        klist=klist, kmap=kmap, invk=invk, hamk=hamk, eig=eig, uni=uni,
        Gk=Gk, olist=olist, site=site, Smat=Smat, Cmat=Cmat, plist=plist,
    )


def band_diagonal_model(Nk, Norb, seed=0, Ewidth=0.6):
    """Random band-diagonal model for transport tests: sorted eigenvalues,
    the Kubo velocity vk [Nk,Norb,Norb,3] (purely band-diagonal, so no
    interband channel) and the Boltzmann velocity veloc [Nk,Norb,3] holding
    the same diagonal entries."""
    rng = np.random.default_rng(seed)
    eig = np.sort(rng.uniform(-Ewidth, Ewidth, size=(Nk, Norb)),
                  axis=1).astype(np.float64)
    vdiag = rng.standard_normal((Nk, Norb, 3))
    vk = np.zeros((Nk, Norb, Norb, 3), dtype=np.complex128)
    for n in range(Norb):
        vk[:, n, n, :] = vdiag[:, n, :]
    veloc = np.ascontiguousarray(vdiag, dtype=np.float64)
    return eig, vk, veloc


def mlo_model(Norb=4, seed=0, ovl=0.30):
    """Random NON-ORTHOGONAL (MLO-like) tight-binding model, as read by ftype 3/4:
    returns (rvec, ham_r, S_r, Norb, Nr) for the generalized problem H C = eps S C.

    H(R) is a random Hermitian model on {0,+-x,+-y,+-z} obeying the reality condition
    A(-R) = A(R)^H of a Wannier/MLO model, so H(k) comes out Hermitian.

    S(R) cannot be random: get_eig_mlo canonically orthogonalizes S(k) and DISCARDS
    directions with a non-positive overlap eigenvalue, so a random S would silently
    produce zero eigenvector columns.  S is therefore built as a Gram matrix,
    S(k) = B(k)^H B(k) + eta, i.e. S(R) = sum_{R1-R2=R} B(R2)^H B(R1) + eta delta_{R,0},
    which is positive definite for every k by construction (and Hermitian-symmetric
    in R, S(-R) = S(R)^H, as gen_ham requires).
    """
    rng = np.random.default_rng(seed)

    def _rand(scale):
        return scale * (rng.normal(size=(Norb, Norb)) + 1j * rng.normal(size=(Norb, Norb)))

    dirs = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    neg = lambda R: tuple(-c for c in R)

    hdict = {}
    h0 = _rand(0.30)
    hdict[(0, 0, 0)] = h0 + h0.conj().T
    for R in dirs[1:]:
        t = _rand(0.30)
        hdict[R] = t
        hdict[neg(R)] = t.conj().T

    B = {R: _rand(ovl) for R in dirs}
    B[(0, 0, 0)] = B[(0, 0, 0)] + np.eye(Norb)
    sdict = {}
    for R1 in dirs:
        for R2 in dirs:
            dR = tuple(a - b for a, b in zip(R1, R2))
            sdict[dR] = sdict.get(dR, 0.0) + B[R2].conj().T @ B[R1]
    sdict[(0, 0, 0)] = sdict[(0, 0, 0)] + 1.0e-2 * np.eye(Norb)

    rlist = sorted(set(hdict) | set(sdict))
    Nr = len(rlist)
    rvec = np.ascontiguousarray(np.array(rlist, dtype=np.float64))
    ham_r = np.zeros((Nr, Norb, Norb), dtype=np.complex128)
    S_r = np.zeros((Nr, Norb, Norb), dtype=np.complex128)
    for j, R in enumerate(rlist):
        if R in hdict:
            ham_r[j] = hdict[R]
        if R in sdict:
            S_r[j] = sdict[R]
    return rvec, np.ascontiguousarray(ham_r), np.ascontiguousarray(S_r), Norb, Nr


def cylindrical_fs(Nb=120, gap_sym='d'):
    """Synthetic cylindrical Fermi surface for the Eilenberger solvers:
    uniform weights and the FS-normalized form factor <phi^2> = 1.
    gap_sym in {'s', 'd', 'dxy'}."""
    beta = np.linspace(0.0, 2.0 * np.pi, Nb, endpoint=False)
    wf = np.ones(Nb)
    if gap_sym == 's':
        phi = np.ones(Nb)
    elif gap_sym == 'd':
        phi = np.sqrt(2.0) * np.cos(2.0 * beta)
    elif gap_sym == 'dxy':
        phi = np.sqrt(2.0) * np.sin(2.0 * beta)
    else:
        raise ValueError(gap_sym)
    return wf, phi


# --------------------------------------------------------------------------- #
#  exact references (single orbital)
# --------------------------------------------------------------------------- #
def exact_chi0_1orb(eps_full, qlist, mlist, temp, mu):
    """Exact Matsubara bubble chi0(q, i nu_m) of a single-orbital model, in
    the code sign convention chi = -T sum_w G(k+q, iw+inu) G(k, iw) > 0.

    eps_full : [Nx,Ny,Nz] dispersion on the full grid (full_grid_dispersion)
    qlist    : fractional q-vectors [Nq,3] (e.g. the irreducible klist)
    mlist    : bosonic indices m (nu_m = 2 pi m T); code index j = m+1

    Returns chi_ex [Nq, len(mlist)] complex.  The exact frequency sum is the
    Lindhard form sum_k (f(e_k+q) - f(e_k))/(i nu + e_k - e_k+q) with the
    degenerate m=0 limit f(1-f)/T, so this is free of any Matsubara cutoff."""
    eps_full = np.asarray(eps_full, dtype=np.float64)
    Nx, Ny, Nz = eps_full.shape
    fk = fermi(eps_full, temp, mu)
    out = np.zeros((len(qlist), len(mlist)), dtype=complex)
    for iq, q in enumerate(qlist):
        sh = tuple(-int(round(q[d] * n)) % n for d, n in enumerate((Nx, Ny, Nz)))
        eq = np.roll(eps_full, shift=sh, axis=(0, 1, 2))     # e(k+q)
        fq = np.roll(fk, shift=sh, axis=(0, 1, 2))
        for jm, m in enumerate(mlist):
            de = 1j * 2.0 * np.pi * m * temp + eps_full - eq
            deg = (m == 0) & (np.abs(eq - eps_full) < 1e-9)
            safe = np.where(np.abs(de) < 1e-30, 1.0, de)
            val = np.where(deg, fk * (1.0 - fk) / temp, (fq - fk) / safe)
            out[iq, jm] = val.sum() / (Nx * Ny * Nz)
    return out


# --------------------------------------------------------------------------- #
#  numerics
# --------------------------------------------------------------------------- #
def band_diag_reference(data, mesh, k, u):
    """Interpolate the periodic orbital matrix at each k and project onto the band diagonal."""
    grid = data.reshape(*mesh, *data.shape[1:])
    projected = []
    for point, vec in zip(k, u):
        x = point * mesh
        base = np.floor(x).astype(int)
        frac = x - base
        mat = sum(np.prod(np.where(c, frac, 1 - frac)) * grid[tuple((base + c) % mesh)]
                  for c in np.ndindex(2, 2, 2))
        projected.append(np.einsum('na,abe,nb->ne', vec, mat, vec.conj()))
    return np.array(projected)


def rel_err(a, b):
    """max|a-b| / max|b| over the whole arrays."""
    return np.abs(np.asarray(a) - np.asarray(b)).max() / np.abs(b).max()


# --------------------------------------------------------------------------- #
#  physics assertions
# --------------------------------------------------------------------------- #
def assert_hermitian(m, tol=1e-10, msg='matrix'):
    """Assert m[..., i, j] == conj(m[..., j, i]) within tol (absolute)."""
    m = np.asarray(m)
    dev = np.abs(m - np.conj(np.swapaxes(m, -1, -2))).max()
    assert dev < tol, f"{msg} is not Hermitian: max deviation {dev:.3e} >= {tol:.1e}"


def assert_positive_semidefinite(m, tol=1e-10, msg='matrix'):
    """Assert every [..., :, :] block is Hermitian positive semi-definite
    (eigenvalues > -tol).  Physical static susceptibilities chi(q, nu=0) of a
    stable normal state must pass this."""
    assert_hermitian(m, tol=max(tol, 1e-8), msg=msg)
    ev = np.linalg.eigvalsh(np.asarray(m))
    assert ev.min() > -tol, \
        f"{msg} is not positive semi-definite: min eigenvalue {ev.min():.3e}"
    return ev


def assert_raises(exc, fn, *args, **kwargs):
    """Minimal pytest.raises stand-in that also works in the standalone
    runner (no pytest import).  Returns the caught exception."""
    try:
        fn(*args, **kwargs)
    except exc as e:
        return e
    raise AssertionError(f"{fn} did not raise {exc.__name__}")


# --------------------------------------------------------------------------- #
#  standalone runner
# --------------------------------------------------------------------------- #
def slow(fn):
    """Mark a long-running test.  It is skipped by default -- under pytest (conftest.py)
    and by run_standalone / run_all.py alike -- and runs only with --runslow.  Usable
    without pytest installed: the pytest marker is attached only when pytest imports."""
    fn.slow = True
    try:
        import pytest
    except ImportError:
        return fn
    return pytest.mark.slow(fn)


def skip(reason):
    """Skip the running test (e.g. an optional package is missing): raises unittest.SkipTest,
    which run_standalone reports as SKIP and pytest as skipped."""
    raise unittest.SkipTest(reason)


def run_standalone(namespace, argv=None):
    """Shared 'no pytest required' driver: run every test_* callable in
    namespace (a module's globals()), report PASS/FAIL with timings and
    return a shell exit code.  Supplies a temporary directory to tests with
    a tmp_path parameter.  Optional argv (default sys.argv[1:]): substring
    filters, only tests whose name contains one of them are run; the flag
    --runslow also runs the tests marked with slow (skipped otherwise).  A test that calls
    skip() is reported as SKIP; skipped tests do not count as failures.

    Usage at the end of a test module:

        if __name__ == '__main__':
            import _tools
            sys.exit(_tools.run_standalone(globals()))
    """
    if argv is None:
        argv = sys.argv[1:]
    runslow = '--runslow' in argv
    argv = [a for a in argv if a != '--runslow']
    tests = [v for k, v in sorted(namespace.items())
             if k.startswith('test_') and callable(v)]
    if argv:
        tests = [t for t in tests if any(s in t.__name__ for s in argv)]
    width = max((len(t.__name__) for t in tests), default=10) + 2
    npass = nskip = 0
    for t in tests:
        if getattr(t, 'slow', False) and not runslow:
            print(f"  SKIP  {t.__name__:{width}s} (slow: add --runslow to run)", flush=True)
            nskip += 1
            continue
        t0 = time.time()
        try:
            kwargs = {}
            with contextlib.ExitStack() as st:
                if 'tmp_path' in inspect.signature(t).parameters:
                    td = st.enter_context(tempfile.TemporaryDirectory())
                    kwargs['tmp_path'] = pathlib.Path(td)
                t(**kwargs)
            print(f"  PASS  {t.__name__:{width}s} ({time.time()-t0:5.1f}s)",
                  flush=True)
            npass += 1
        except unittest.SkipTest as e:
            print(f"  SKIP  {t.__name__:{width}s} ({e})", flush=True)
            nskip += 1
        except Exception as e:
            print(f"  FAIL  {t.__name__:{width}s} ({time.time()-t0:5.1f}s)"
                  f"  -> {type(e).__name__}: {e}", flush=True)
    nrun = len(tests) - nskip
    print(f"\n{npass}/{nrun} passed" + (f"  ({nskip} skipped)" if nskip else ""))
    return 0 if npass == nrun else 1
