#!/usr/bin/env python
# -*- coding:utf-8 -*-
"""
Tests for the BdG equations of an impurity supercell (libs/plibs/_bdg.py, flibs.gen_bdg_ham).

Runs standalone (no pytest needed):  python tests/test_bdg.py
Requires the Fortran library libfmod.so (cd libs && make FC=ifx SL=MKL).
"""
import contextlib
import os
import sys
import numpy as np
import scipy.optimize as scopt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import _tools
import libs.flibs as F
import libs.plibs as P
import libs.plibs._bdg as B

RV = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]], float)
HOP = np.array([0, -1, -1, -1, -1], complex)[:, None, None]


def _setup(n, gap_sym, amp, sites=(), V=0.0):
    H, rlist = P.impurity_supercell(HOP, RV, [n, n, 1], list(sites), V)
    with _tools.silence():
        klist, dk = P.sc_gap_on_mesh(n, n, 1, HOP, [], RV, gap_sym, amp)
    return H, P.gap_supercell(klist, dk, [n, n, 1]), rlist


def _two_orbital(rng, cplx):
    """Hoppings (R-vectors, H(R)) of a 2-orbital model without inversion, and a general gap Delta(R)."""
    rv, h, d = [(0, 0, 0)], [np.diag([0.3, -0.2])+0j], [np.diag([0.2, -0.1])+0j]
    for R in ((1, 0, 0), (0, 1, 0), (1, 1, 0)):
        m = rng.normal(size=(2, 2))+(1j*rng.normal(size=(2, 2)) if cplx else 0.0)
        g = 0.2*(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))
        rv += [R, tuple(-x for x in R)]
        h += [m, m.conj().T]
        d += [g, g.T]
    return np.array(rv, float), np.array(h), np.array(d)


def test_bdg_matrix_matches_k_space():
    """gen_bdg_ham of a pristine supercell has the spectrum of [[H(k), D(k)], [D(k)^+, -H(-k)^T]], also for complex
    hoppings and gaps (where exchanging D and D^+ would show), and gap_supercell folds Delta(k) as Delta(R)."""
    rng = np.random.default_rng(0)
    cell = [5, 4, 1]
    kl = np.array([[i/5, j/4, 0] for i in range(5) for j in range(4)])
    for cplx in (False, True):
        rv, h, d = _two_orbital(rng, cplx)
        H = P.impurity_supercell(h, rv, cell, [], 0.0)[0]
        D = P.impurity_supercell(d, rv, cell, [], 0.0)[0]
        M = F.gen_bdg_ham(H, D, 2)
        assert np.array_equal(M, np.block([[H, D], [D.conj().T, -H.conj()]]))
        ft = lambda a, k: np.tensordot(np.exp(-2j*np.pi*k @ rv.T), a, axes=1)
        Dk = ft(d, kl)
        ref = np.linalg.eigvalsh(np.block([[ft(h, kl), Dk], [Dk.conj().swapaxes(1, 2), -ft(h, -kl).swapaxes(1, 2)]]))
        assert np.allclose(np.linalg.eigvalsh(M), np.sort(ref.ravel()), atol=1e-12)
        assert np.allclose(P.gap_supercell(kl, Dk, cell), D, atol=1e-13)
    _tools.assert_raises(ValueError, F.gen_bdg_ham, H, D[:-1], 2)


def test_clean_gap_equation():
    """Without impurities the self-consistent bond / on-site gaps solve the BCS equation in k space at finite T."""
    n, T, mu = 14, 0.02, -0.3
    k = 2*np.pi*np.arange(n)/n
    x, y = np.meshgrid(k, k)
    e = -2*(np.cos(x)+np.cos(y))-mu
    for gap_sym, V0, V1, form, weight in ((0, 2.0, 0.0, np.ones_like(x), np.ones_like(x)),
                                          (1, 0.0, 1.5, 2*(np.cos(x)-np.cos(y)), np.cos(x))):
        V = max(V0, V1)

        def residual(d):
            E = np.sqrt(e**2+(d*form)**2)
            return V*np.mean(weight*form*np.tanh(0.5*E/T)/(2*E))-1.0
        ref = scopt.brentq(residual, 1e-6, 2.0)
        H, D, _ = _setup(n, gap_sym, 0.4)
        r = P.solve_bdg(H, D, T, 0.0, 1, mu, P.pairing_supercell(1, [n, n, 1], V0, V1), fix_mu=True, eps=1e-8, verbose=False)
        d = np.abs(r['delta'])
        assert r['converged'] and np.allclose(d[d > 1e-9], ref, rtol=1e-6), (gap_sym, d.max(), ref)
        assert np.allclose(r['eig'], -r['eig'][::-1], atol=1e-10)
    # above Tc the gap is exactly zero; a seed without any pair to act on is refused
    r = P.solve_bdg(H, D, 1.0, 0.0, 1, mu, P.pairing_supercell(1, [n, n, 1], 0.0, 1.5), fix_mu=True, verbose=False)
    assert r['converged'] and not np.any(r['delta'])
    _tools.assert_raises(ValueError, P.solve_bdg, H, D, T, 0.0, 1, mu, P.pairing_supercell(1, [n, n, 1], 1.0))


def test_impurity_state_and_filling():
    """Fixed s-wave gap: the in-gap level of one impurity is that of the T-matrix.  Self-consistent d-wave gap with
    impurities: every bond satisfies the gap equation, the filling is the requested one, the gap is suppressed at the
    impurities and not a pure d wave around them, and dn/dmu is the derivative of the filling."""
    n, mu, d0, V = 20, -0.6, 0.5, 6.0
    H, D, _ = _setup(n, 0, d0, [0], V)
    r = P.solve_bdg(H, D, 1e-3, 0.0, 1, mu, fix_mu=True, verbose=False)
    k = 2*np.pi*np.arange(n)/n
    x, y = np.meshgrid(k, k)
    e = -2*(np.cos(x)+np.cos(y))-mu

    def det(w):
        den = w*w-e*e-d0*d0
        g = np.array([[np.mean((w+e)/den), np.mean(d0/den)], [np.mean(d0/den), np.mean((w-e)/den)]])
        return np.linalg.det(np.eye(2)-V*np.diag([1.0, -1.0]) @ g)
    edge = np.sqrt(e*e+d0*d0).min()
    w = np.linspace(0.0, edge*(1-1e-7), 3000)
    s = np.array([det(a) for a in w])
    i = np.flatnonzero(s[:-1]*s[1:] < 0)[0]
    level = scopt.brentq(det, w[i], w[i+1], xtol=1e-14)
    assert level < edge-1e-4 and abs(r['eig'][r['eig'] > 0].min()-level) < 1e-9

    n, T, sites = 12, 0.02, [0, 40, 77]
    H, D, _ = _setup(n, 1, 0.4, sites, 3.0)
    Vm = P.pairing_supercell(1, [n, n, 1], 0.0, 1.5)
    r = P.solve_bdg(H, D, T, 0.42, 1, -0.3, Vm, eps=1e-7, verbose=False)
    N = n*n
    u, v, f = r['uni'][:N], r['uni'][N:], 1/(np.exp(r['eig']/T)+1)
    assert r['converged'] and np.allclose(-Vm*((u*f) @ v.conj().T), r['delta'], atol=1e-6*np.abs(r['delta']).max())
    assert abs((np.abs(u)**2 @ f).mean()-0.42) < 1e-6
    d = np.abs(r['delta'])
    bulk = d.max()
    assert all(d[s].max() < 0.6*bulk for s in sites)
    bonds = r['delta'][1:N-1][:, :].real
    assert np.abs(bonds.sum(axis=1)).max() > 1e-2*bulk                # extended-s admixture (zero for a pure d wave)
    fills = []
    for dm in (-1e-4, 1e-4):
        eig, uni = B._diagonalize(H, r['delta'], r['mu']+dm, 1)
        fills.append(B._filling(eig, uni, T, N, False)[0])
    slope = B._filling(r['eig'], r['uni'], T, N)[1]
    assert abs((fills[1]-fills[0])/2e-4/slope-1.0) < 1e-4


def test_driver(tmp_path):
    """calc_bdg_impurity: temperature sweep through Tc, LDOS sum rule, translation invariance without impurities, unfolded
    particle-hole symmetric gap, and a two-orbital gap with inter-orbital attraction."""
    kpath = ([[0, 0, 0], [.5, .5, 0]], 20, np.eye(3))
    with contextlib.chdir(tmp_path), _tools.silence():
        r = P.calc_bdg_impurity(HOP, RV, [10, 10, 1], [33], 4.0, 0.45, [0.4, 0.02, 0.1, 0.6], 0, 0.4, V_onsite=2.0,
                                kpath=kpath, ewin=40.0, nw=4001, eta=0.05)
        assert all(os.path.getsize(f) > 100 for f in ('bdg_temp.dat', 'bdg_gap.dat', 'bdg_dos.dat', 'bdg_levels.dat'))
        assert np.load('bdg_impurity.npz')['order'].shape == (100,)
        c = P.calc_bdg_impurity(HOP, RV, [8, 8, 1], [], 0.0, 0.45, [0.02], 1, [0.4], V_onsite=0.0, V_bond=1.5)
        h2 = np.zeros((5, 2, 2), complex)
        h2[:, 0, 0], h2[:, 1, 1], h2[0, 0, 1], h2[0, 1, 0] = HOP[:, 0, 0], 0.5*HOP[:, 0, 0], 0.3, 0.3
        m = P.calc_bdg_impurity(h2, RV, [6, 6, 1], [5], np.diag([3.0, 0.0]), 0.9, [0.02], 0, 0.3,
                                V_onsite=[[1.5, 0.5], [0.5, 1.5]])
        x = P.calc_bdg_impurity(h2, RV, [6, 6, 1], [5], 1.0, 0.9, [0.02], 0, 0.3)
    assert np.all(np.diff(r['sweep'][:, 0]) > 0) and r['sweep'][0, 1] > 0.1 and r['sweep'][-1, 3] == 0.0
    assert abs(r['order'][33]) < 0.5*np.abs(r['order']).max()
    assert np.allclose(np.trapezoid(r['ldos'][:, 0], r['wlist'], axis=1), 1.0, atol=3e-3)
    assert r['Akw'].shape == (len(r['spa_length']), 4001)
    assert np.ptp(np.abs(c['order'])) < 1e-6 and np.allclose(c['bond_gap'][:, 1], -c['bond_gap'][:, 2], atol=1e-7)
    assert np.allclose(m['delta'], m['delta'].T, atol=1e-6) and np.abs(m['delta'].reshape(36, 2, 36, 2)[0, 0, 0, 1]) > 1e-3
    assert np.allclose(x['delta'], 0.3*np.eye(72)) and abs(x['sweep'][0, 5]-0.9) < 1e-5


if __name__ == '__main__':
    sys.exit(_tools.run_standalone(globals()))
