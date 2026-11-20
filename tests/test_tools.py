#!/usr/bin/env python
# -*- coding:utf-8 -*-
"""
Self-tests of the shared test utilities (tests/_tools.py) -- these double as
usage examples.  Every reference implemented in _tools is checked against
either a closed form or the Fortran library itself, so a silent breakage of
the tooling cannot invalidate the rest of the suite unnoticed.

Runs standalone (no pytest needed):  python tests/test_tools.py
Also works under pytest if installed:  pytest tests/test_tools.py
Requires the Fortran library libfmod.so (cd libs && make FC=ifx SL=MKL).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import _tools as T
import libs.flibs as F


# --------------------------------------------------------------------------- #
#  distributions
# --------------------------------------------------------------------------- #
def test_fermi_bose_identities():
    temp = 0.03
    e = np.array([-50.0, -1.0, 0.0, 1.0, 50.0])
    f = T.fermi(e, temp)
    assert np.isfinite(f).all() and (f >= 0).all() and (f <= 1).all()
    # particle-hole symmetry f(e) + f(-e) = 1 and the T->0 step
    assert abs(T.fermi(0.7, temp) + T.fermi(-0.7, temp) - 1.0) < 1e-14
    assert T.fermi(50.0, temp) < 1e-300 or T.fermi(50.0, temp) == 0.0
    assert abs(T.fermi(0.0, temp, mu=0.0) - 0.5) < 1e-14
    # Bose: n(w) + n(-w) = -1, and n(w) ~ T/w - 1/2 for w << T
    w = np.array([0.5, 1.0, 2.0])
    assert np.abs(T.bose(w, temp) + T.bose(-w, temp) + 1.0).max() < 1e-12
    assert abs(T.bose(1e-6, temp) - (temp / 1e-6 - 0.5)) < 1e-3
    # Matsubara grids
    wl = T.fermionic_matsubara(temp, 4)
    assert np.allclose(wl, np.pi * temp * np.array([1, 3, 5, 7]))
    assert np.allclose(T.bosonic_matsubara(temp, 3),
                       2.0 * np.pi * temp * np.array([0, 1, 2]))


# --------------------------------------------------------------------------- #
#  model builders
# --------------------------------------------------------------------------- #
def test_one_orbital_bundle_green_is_free():
    """Gk of the bundle must equal 1/(iw + mu - eps) exactly."""
    md = T.one_orbital_square(Nx=4, Ny=4, Nw=8, temp=0.1, mu=0.2)
    wl = T.fermionic_matsubara(md['temp'], md['Nw'])
    eps = md['eig'][:, 0]
    Gref = 1.0 / (1j * wl[:, None] + md['mu'] - eps[None, :])
    assert np.abs(md['Gk'][0, 0] - Gref).max() < 1e-12
    # dispersion helper must agree with the reduced-grid eigenvalues at k=0
    assert abs(md['eps_full'][0, 0, 0] - (-2 * 1.0 - 2 * 0.5)) < 1e-12
    T.assert_green_causal(md['Gk'])


def test_two_orbital_bundle_matches_closed_form_bands():
    """Eigenvalues must be (e1+e2)/2 +- sqrt(((e1-e2)/2)^2 + V^2)."""
    md = T.two_orbital_square(Nx=4, Ny=4, Nw=4, t1=1.0, t2=0.5, de=0.4, V=0.2)
    for ik, k in enumerate(md['klist']):
        cx, cy = np.cos(2 * np.pi * k[0]), np.cos(2 * np.pi * k[1])
        e1 = -2.0 * md['t1'] * (cx + cy)
        e2 = -2.0 * md['t2'] * (cx + cy) + md['de']
        rt = np.sqrt(0.25 * (e1 - e2) ** 2 + md['V'] ** 2)
        ref = np.array([0.5 * (e1 + e2) - rt, 0.5 * (e1 + e2) + rt])
        assert np.abs(np.sort(md['eig'][ik]) - ref).max() < 1e-10
    T.assert_hermitian(md['hamk'], msg='two-orbital hamk')
    T.assert_green_causal(md['Gk'])


# --------------------------------------------------------------------------- #
#  exact chi0 reference vs the Fortran library
# --------------------------------------------------------------------------- #
def test_two_pole_green_reduces_to_free():
    md = T.one_orbital_square(Nx=4, Ny=4, Nw=16, temp=0.05, mu=0.3)
    G = T.two_pole_green(md['eig'], md['temp'], md['mu'], md['Nw'], a=0.0)
    assert np.abs(G - md['Gk']).max() < 1e-12
    # finite a: still causal, and the two pole weights sum to 1
    E, W = T.two_pole_poles_weights(md['eig'][:, 0], a=0.5, delta=0.2)
    assert np.abs(W.sum(axis=0) - 1.0).max() < 1e-12
    Gi = T.two_pole_green(md['eig'], md['temp'], md['mu'], md['Nw'],
                          a=0.5, delta=0.2)
    T.assert_green_causal(Gi)


def test_exact_chi0_q0_sum_rule_and_tail_kernel():
    """exact_chi0_1orb against two independent checks: the closed-form
    q=0, nu=0 value sum_k f(1-f)/T, and the tail-corrected Fortran kernel
    (machine-exact at q=0, O(1/Nw^2) close elsewhere)."""
    md = T.one_orbital_square(Nx=8, Ny=8, Nw=256, temp=0.04, mu=0.3)
    mlist = [0, 1, 2]
    chi_ex = T.exact_chi0_1orb(md['eps_full'], md['klist'], mlist,
                               md['temp'], md['mu'])
    # closed form at q=0, nu=0
    f = T.fermi(md['eps_full'], md['temp'], md['mu'])
    ref00 = (f * (1.0 - f)).sum() / md['temp'] / md['eps_full'].size
    iq0 = int(np.where((np.abs(md['klist']) < 1e-12).all(axis=1))[0][0])
    assert abs(chi_ex[iq0, 0] - ref00) < 1e-12 * max(1.0, abs(ref00))
    # against the Fortran tail-corrected chi0 (O(1/Nw^2) truncation error)
    Gk = T.two_pole_green(md['eig'], md['temp'], md['mu'], md['Nw'])
    with T.silence():
        chi, _ = F.get_chi0_tail(md['Smat'], md['Cmat'], Gk, md['eig'],
                                 md['uni'], md['olist'], md['kmap'],
                                 md['invk'], md['mu'], md['temp'],
                                 md['Nx'], md['Ny'], md['Nz'])
    err = max(np.abs(chi[0, 0, m, :] - chi_ex[:, jm]).max()
              for jm, m in enumerate(mlist))
    assert err < 5e-3 * np.abs(chi_ex).max()


def test_exact_chi0_two_pole_against_sharp_cutoff_extrapolation():
    """With the interacting two-pole G the exact reference must be the
    Nw -> infinity limit of the plain sharp-cutoff convolution: the error
    halves when Nw doubles (O(1/Nw)) and fit_power_order sees slope ~1."""
    md = T.one_orbital_square(Nx=8, Ny=8, temp=0.04, mu=0.3)
    a, delta, mlist = 0.5, 0.2, [0, 1]
    chi_ex = T.exact_chi0_1orb(md['eps_full'], md['klist'], mlist,
                               md['temp'], md['mu'], a=a, delta=delta)
    nws, errs = [64, 128, 256], []
    for Nw in nws:
        Gk = T.two_pole_green(md['eig'], md['temp'], md['mu'], Nw,
                              a=a, delta=delta)
        with T.silence():
            chi, _ = F.get_chi0(md['Smat'], md['Cmat'], Gk, md['olist'],
                                md['kmap'], md['invk'], md['temp'],
                                md['Nx'], md['Ny'], md['Nz'])
        errs.append(max(np.abs(chi[0, 0, m, :] - chi_ex[:, jm]).max()
                        for jm, m in enumerate(mlist)))
    order = T.fit_power_order(nws, errs)
    assert 0.8 < order < 1.3, f"sharp-cutoff order {order:.2f}, expected ~1"


# --------------------------------------------------------------------------- #
#  numerics helpers
# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
#  physics assertions
# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
#  standalone runner (no pytest required)
# --------------------------------------------------------------------------- #

def test_runtime_dispatch_requires_the_versioned_solver(tmp_path):
    from unittest.mock import patch
    from libs.flibs import _loader

    stale = tmp_path / 'libfmod_znver3.so'
    generic = tmp_path / 'libfmod.so'
    stale.touch()
    generic.touch()
    libraries = {str(stale): object(), str(generic): _loader._lib}
    with patch.object(_loader, '_LIB_DIR', tmp_path), patch.object(_loader, '_cpu_flags', return_value={'avx2'}), \
         patch.object(_loader, '_CheckedCDLL', side_effect=libraries.__getitem__):
        assert _loader._load_library() is _loader._lib
        generic.unlink()
        error = T.assert_raises(OSError, _loader._load_library)
        assert stale.name in str(error) and 'incompatible ABI' in str(error)


def test_runtime_arch_dispatch_never_offers_an_illegal_library():
    """`make auto` builds one libfmod_<-march>.so per CPU type in the cluster and
    _loader.py picks at import.  The one failure that must not happen is offering an
    AVX-512 build to a CPU without AVX-512: that is a SIGILL at the first vector
    instruction, not an exception.  Check the ranking on both node classes of a mixed
    Zen 3 / Zen 4 cluster, plus the plain-`make` fallback."""
    import libs.flibs._loader as _loader

    zen3, zen4 = {'sse2', 'avx', 'avx2'}, {'sse2', 'avx', 'avx2', 'avx512f'}
    built = ['libfmod', 'libfmod_znver3', 'libfmod_znver4']

    assert 'libfmod_znver4' not in _loader._select_library(built, zen3)   # the SIGILL case
    assert _loader._select_library(built, zen3)[0] == 'libfmod_znver3'
    assert _loader._select_library(built, zen4)[0] == 'libfmod_znver4'    # use AVX-512 where safe
    # the generic build of a plain `make` is usable everywhere but always last,
    # since its ARCH is whatever the person who built it happened to pick
    assert _loader._select_library(built, zen4)[-1] == 'libfmod'
    assert _loader._select_library(['libfmod'], zen3) == ['libfmod']
    assert _loader._select_library(['libfmod_znver4'], zen3) == []        # nothing usable
    # an unknown -march is offered, but only behind everything recognised
    mixed = _loader._select_library(['libfmod_znver3', 'libfmod_futurearch'], zen3)
    assert mixed[0] == 'libfmod_znver3' and 'libfmod_futurearch' in mixed
    # Intel: make auto / dispatch build the x86-64 levels; x86-64-v4 needs the whole AVX-512 set
    v3 = {'sse2', 'avx', 'avx2', 'fma', 'bmi1', 'bmi2', 'f16c', 'movbe'}
    v4 = v3 | {'avx512f', 'avx512bw', 'avx512cd', 'avx512dq', 'avx512vl'}
    intel = ['libfmod_x86-64-v3', 'libfmod_x86-64-v4']
    assert _loader._select_library(intel, v4)[0] == 'libfmod_x86-64-v4'
    assert _loader._select_library(intel, v3) == ['libfmod_x86-64-v3']
    assert _loader._select_library(intel, v3 | {'avx512f'}) == ['libfmod_x86-64-v3']   # AVX-512F alone (KNL-like)
    assert _loader._select_library(['libfmod_sapphirerapids'], v4) == []                # no AMX, BF16, VNNI


def test_gfortran_build_gets_its_runtime_environment(tmp_path):
    """A gfortran build (libgomp, libgfortran) next to numpy's libiomp5 needs OMP_WAIT_POLICY=PASSIVE and an
    unbuffered stdout; an Intel build is left alone, and a value the user set is kept."""
    import libs.flibs._loader as _loader
    gnu, intel = tmp_path/'libfmod_gnu.so', tmp_path/'libfmod_intel.so'
    gnu.write_bytes(b'\x7fELF...libgomp.so.1\x00...libgfortran.so.5\x00...')
    intel.write_bytes(b'\x7fELF...libiomp5.so\x00...')
    keys = ('OMP_WAIT_POLICY', 'GFORTRAN_UNBUFFERED_PRECONNECTED')
    saved = {k: os.environ.pop(k, None) for k in keys}
    try:
        _loader._gfortran_runtime_env(intel)
        assert not any(k in os.environ for k in keys)
        _loader._gfortran_runtime_env(gnu)
        assert os.environ['OMP_WAIT_POLICY'] == 'PASSIVE' and os.environ['GFORTRAN_UNBUFFERED_PRECONNECTED'] == 'y'
        os.environ['OMP_WAIT_POLICY'] = 'ACTIVE'
        _loader._gfortran_runtime_env(gnu)
        assert os.environ['OMP_WAIT_POLICY'] == 'ACTIVE'
    finally:
        for k, v in saved.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v


if __name__ == '__main__':
    sys.exit(T.run_standalone(globals()))
