"""Small independent references for the streaming and projected Fortran kernels."""
import sys

import numpy as np
import _tools as T
from libs import flibs
from libs.flibs import _kernels as K
from libs.plibs import _calc, _conductivity, _symmetry
from libs.plibs import _eilenberger as E
from libs.plibs import _eilenberger_surface as S
from libs.plibs import _eilenberger_vortex as V


def test_mass_batch_inverse():
    # Three independent cosine dispersions give an invertible diagonal Hessian at Gamma.
    r = np.vstack((np.eye(3), -np.eye(3)))
    h = np.tile(np.diag([-1., -2.]).astype(complex), (6, 1, 1))
    k = np.array([[0., 0., 0.], [0.12, 0.07, 0.1]])
    eig, u = flibs.get_eig(flibs.gen_ham(k, h, r))
    inv = flibs.get_mass(k, h, r, np.eye(3), u, True, None, eig)
    mass = flibs.get_mass(k, h, r, np.eye(3), u, False, None, eig)
    np.testing.assert_allclose(inv @ mass, np.broadcast_to(np.eye(3), mass.shape), atol=1e-13)


def test_flex_projection():
    rng = np.random.default_rng(129)
    u = rng.normal(size=(7, 3, 3)) + 1j*rng.normal(size=(7, 3, 3))
    k = rng.uniform(-1, 2, (7, 3))
    for mesh in [(2, 3, 1), (3, 2, 4)]:
        shape = (*mesh, 3, 3, 6)
        sig = rng.normal(size=shape) + 1j*rng.normal(size=shape)
        result = _conductivity._band_diag_linear(sig.reshape(-1, 3, 3, 6), mesh, k, u)
        for i, v in enumerate(k):
            x = v * mesh
            base = np.floor(x).astype(int)
            frac = x-base
            mat = np.zeros((3, 3, 6), complex)
            for c in np.ndindex(2, 2, 2):
                mat += np.prod(np.where(c, frac, 1-frac))*sig[tuple((base+c) % mesh)]
            ref = np.einsum('na,abe,nb->ne', u[i], mat, u[i].conj())
            np.testing.assert_allclose(result[i], ref, atol=1e-13)


def test_uniform_impurities():
    om = np.array([0.03, 0.09, 0.15]) + 0.02j
    phi = np.array([0., 1., 1j, -0.5+0.3j])
    weights = np.array([2., 3., 1., 7.])
    for method in ('normalization', 'riccati'):
        d = 0.04*phi
        wt, sf = om.copy(), np.zeros_like(om)
        for _ in range(3):
            g, f = E._homogeneous_gf(wt, d[:, None]+sf, method)
            ag, af = (np.average(v, axis=0, weights=weights) for v in (g, f))
            pref = 0.002*1.25/(0.25 + ag**2 + abs(af)**2)
            wt, sf = om + pref*ag, pref*af
        ref = E._homogeneous_gf(wt, d[:, None]+sf, method)
        got = E.solve_quasiclassical(om, d, weights, 0.002, 0.5, method, itemax=3)
        np.testing.assert_allclose(got, ref, atol=2e-13)
        damp = 0.04
        for _ in range(4):
            _, f = E.solve_quasiclassical(om, damp*phi, weights, 0.002, 0.5, method)
            damp = 0.5*(damp+E.gap_kernel(f, phi, weights, 0.01, 0.7))
        actual = E.solve_gap(0.01, weights, phi, om.real, 0.002, 0.5, 0.7, method,
                             h=0.02, itemax=4, damp_init=0.04)
        np.testing.assert_allclose(actual, damp, atol=1e-13)


def test_streamed_resolvents():
    rng = np.random.default_rng(91)
    h = rng.normal(size=(5, 2, 2)) + 1j*rng.normal(size=(5, 2, 2))
    h += h.conj().swapaxes(1, 2)
    s = np.eye(2) + 0.04*h
    z = 0.3 + 1j*np.arange(1, 4)
    sig = rng.normal(size=(3, 2, 2))*0.1j
    for overlap in (None, s):
        metric = np.eye(2) if overlap is None else s
        g = np.linalg.inv(z[:, None, None, None]*metric-h-sig[:, None])
        expected = -np.trace(metric @ g, axis1=-2, axis2=-1).imag.T/np.pi
        actual = K.resolvent(h, overlap, sig, z, trace=True)
        np.testing.assert_allclose(actual, expected, atol=1e-14)
        sigma = sig[:, None] + h[None]*0.01
        full = _calc._green_at(sigma.transpose(2, 3, 0, 1), h, 0.3, z.imag, overlap)
        expected = np.linalg.inv(z[:, None, None, None]*metric-h-sigma)
        np.testing.assert_allclose(full.transpose(2, 3, 0, 1), expected, atol=1e-14)
    T.assert_raises(RuntimeError, flibs.solve_cpa, h, np.zeros((2, 2)), np.eye(2), 0.5, z,
                    maxiter=0, Ovlk=s)
    T.assert_raises(np.linalg.LinAlgError, K.resolvent, h*0, s, sig*0, z*0, trace=True)


def test_surface_chord_inputs():
    amp = np.linspace(0.01, 0.03, 7)
    po, pi = np.array([1., 1j]), np.array([1j, -1.])
    step = np.array([0.2, 0.3])
    om = np.array([0.1, 0.3, 0.5]) + 0.02j
    for dirty in (False, True):
        wt = om + amp[:, None] if dirty else om
        sf = amp[:, None]*om if dirty else None
        go, fo, gi, fi = S._surface_chords(amp, po, pi, wt, 1., 1., 1/step, sf)
        freq = np.broadcast_to(wt, (7, 3))
        om3 = np.broadcast_to(np.concatenate((freq[::-1], freq))[:, None], (14, 2, 3))
        dd = np.concatenate((amp[::-1, None]*pi, amp[:, None]*po))
        d3 = np.broadcast_to(dd[:, :, None], om3.shape)
        if dirty:
            d3 = d3 + np.concatenate((sf[::-1], sf))[:, None]
        g, f = flibs.riccati_chords(np.ascontiguousarray(om3), np.ascontiguousarray(d3), 1., step)
        np.testing.assert_allclose([go, fo, gi, fi], [g[7:], f[7:], g[:7][::-1], f[:7][::-1]], atol=1e-13)


def test_projected_spin_chords():
    rng = np.random.default_rng(314)
    path = (rng.normal(size=(7, 5, 2, 2)) + 1j*rng.normal(size=(7, 5, 2, 2)))*0.01
    om = np.array([0.1, 0.3, 0.5], complex)
    shift = 0.01j*rng.normal(size=(7, 5))
    sd = rng.normal(size=(3, 2, 2)) + 1j*rng.normal(size=(3, 2, 2))
    _, f = flibs.matrix_riccati_chords(om+shift[:, :, None], path, 1.3, 0.2)
    ref = np.einsum('aij,scwji->asc', sd, f)
    for center in (False, True):
        actual = K.spin_project(om, shift, path, sd, 1.3, 0.2, center=center)
        np.testing.assert_allclose(actual, ref[:, 3] if center else ref, atol=2e-13)


def test_symmetry_representatives():
    rot = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]])
    ops = [(np.linalg.matrix_power(rot, i), None) for i in range(4)]
    mesh = (5, 5, 2)
    irr, k, inv = _symmetry.gen_irr_k_symm(*mesh, ops)
    assert len(irr) == 14
    reps = np.rint(irr*mesh).astype(int)
    for point, (index, op) in zip(k, inv):
        np.testing.assert_array_equal(ops[op][0] @ reps[index] % mesh, point)


def test_london_fourier_sum():
    x, y = np.meshgrid(np.arange(5)*0.12, np.arange(6)*0.23)
    v = np.array([[0., 0.], [0.7, -0.2]])
    actual = V._lattice_QB(x, y, np.eye(2)[0], np.eye(2)[1], 3., 2., 0.5, v, nmax=2)
    ref = np.zeros((3, *x.shape))
    ref[2] = 1
    for m, n in np.ndindex(5, 5):
        a, b = m-2, n-2
        if a == b == 0:
            continue
        k2 = a*a+b*b
        for dx, dy in v:
            phase = a*(x-dx) + b*(y-dy)
            coef = np.exp(-0.125*k2)/(1+4*k2)
            ref[0] -= b*coef*4*np.pi/3*np.sin(phase)
            ref[1] += a*coef*4*np.pi/3*np.sin(phase)
            ref[2] += coef*np.cos(phase)/len(v)
    np.testing.assert_allclose(actual, ref, atol=1e-13)


if __name__ == '__main__':
    sys.exit(T.run_standalone(globals()))
