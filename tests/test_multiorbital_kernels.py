"""End-to-end checks of native kernels with hybridized tight-binding models."""
from pathlib import Path
import sys

import numpy as np
import _tools as T
from libs import flibs as F, plibs as P
from libs.plibs import _calc, _conductivity
from libs.plibs import _eilenberger as E


def _model(kind):
    if kind == 'five':
        # Synthetic 3D crystal with five mixed bands and finite z velocities.
        r = np.vstack((np.zeros(3), np.eye(3), -np.eye(3)))
        onsite = np.diag(np.linspace(-0.6, 0.6, 5))
        onsite += np.diag(np.full(4, 0.13), 1) + np.diag(np.full(4, 0.13), -1)
        hop = [np.diag(np.linspace(-1., -0.65, 5)), np.diag(np.linspace(-0.5, -0.8, 5)),
               np.diag(np.linspace(-0.07, -0.15, 5))]
        return r, np.array([onsite, *hop, *hop], complex)
    filename = 'square_2orb_soc.hop' if kind == 'soc' else 'square_2orb.hop'
    r, h, _, _ = P.import_hoppings(str(Path(__file__).resolve().parents[1]/'inputs'/filename), 1)
    if kind == 'soc':
        # The bundled spinful hopping is spin diagonal. Add Rashba coupling
        # 0.16 (sin(2 pi ky) sigma_x - sin(2 pi kx) sigma_y) tensor I_orb.
        sx = np.array([[0, 1], [1, 0]])
        sy = np.array([[0, -1j], [1j, 0]])
        for i, (x, y, _) in enumerate(r):
            if abs(x)+abs(y) == 1:
                h[i] += 0.08j*np.kron(y*sx-x*sy, np.eye(2))
    return r, h


def _evaluate(kind):
    r, h = _model(kind)
    n = h.shape[1]
    soc = kind == 'soc'
    mu = -0.43
    rng = np.random.default_rng(82)
    k = rng.random((48, 3))
    ham = F.gen_ham(k, h, r)
    np.testing.assert_allclose(ham, ham.conj().swapaxes(1, 2), atol=1e-13)
    eig, u = P.get_eigs(k, h, [], r)
    assert np.max(np.abs(u[..., 0]*u[..., 1])) > 0.05
    if soc:
        assert abs(ham[:, :2, 2:]).max() > 0.1
        tr = np.kron([[0., 1.], [-1., 0.]], np.eye(2))
        np.testing.assert_allclose(tr @ ham.conj() @ tr.T, F.gen_ham(-k, h, r), atol=1e-13)
        assert np.max(eig[:, 1]-eig[:, 0]) > 0.1

    # Real-space orbital-selective pairing, with a finite inter-orbital term.
    gap = np.diag(np.linspace(1., -0.6, 2 if soc else n))
    gap[0, 1] = gap[1, 0] = 0.17
    if soc:
        gap = np.kron([[0., -1.], [1., 0.]], gap)
    fs = E.build_wannier_fs(r, h, [], np.eye(3), mu, mesh=48, nkz=4 if kind == 'five' else 1,
                            gap_orbital=gap, gauge='soc' if soc else 'trs',
                            spin_map=E.spin_pair_map(n) if soc else None)
    assert len(np.unique(fs['band'])) == n
    phi, w = fs['phi'], fs['nf']
    assert phi.real.min() < 0 < phi.real.max()
    np.testing.assert_allclose(w @ abs(phi)**2, 1., atol=1e-13)
    temp, wc, coupling = 0.003, 0.18, 0.86
    om = E.matsubara(temp, wc)
    rho = np.array(E.superfluid_density_fs(coupling, temp, wc, fs, 0))
    assert rho[0] > 0 and np.all(rho[1:3] > 0)
    if kind == 'five':
        assert rho[3] > 0
    d = rho[0]
    den = np.sqrt(om**2 + abs(d*phi[:, None])**2)
    residual = 2*coupling*temp*np.sum((w*abs(phi)**2)[:, None]/den)
    np.testing.assert_allclose(residual, 1, atol=2e-8, rtol=0)
    dirty = E.solve_gap(temp, w, phi, om, 0.0003, 0.5, coupling, h=0.0001)
    assert 0 < dirty < d

    # Non-orthogonal CPA with off-diagonal scattering. Check the t-matrix
    # residual independently, then project the self-energy on actual bands.
    metric = np.eye(n) + 0.035*ham
    va = np.zeros((n, n), complex)
    vb = np.diag(np.linspace(-0.2, 0.3, n)).astype(complex)
    vb[0, 1], vb[1, 0] = 0.07j, -0.07j
    z = np.linspace(-0.7, 0.7, 7)+0.22j
    sigma = F.solve_cpa(ham, va, vb, 0.4, z+mu, Ovlk=metric)
    assert abs(sigma[:, 0, 1]).max() > 0.01
    for zi, si in zip(z+mu, sigma):
        g = np.linalg.inv(zi*metric-ham-si).mean(axis=0)
        a, b = va-si, vb-si
        t = 0.4*a @ np.linalg.inv(np.eye(n)-g@a)+0.6*b @ np.linalg.inv(np.eye(n)-g@b)
        assert np.linalg.norm(t) < 1e-9
    mesh = (3, 4, 2)
    data = sigma.transpose(1, 2, 0)[None]*(1+0.1*rng.random((24, 1, 1, 1)))
    diag = _conductivity._band_diag_linear(data, mesh, k, u)
    projected = []
    for point, vec in zip(k, u):
        idx = np.floor(point*mesh).astype(int)
        frac = point*mesh-idx
        mat = sum(np.prod(np.where(c, frac, 1-frac))*data[np.ravel_multi_index((idx+c) % mesh, mesh)]
                  for c in np.ndindex(2, 2, 2))
        projected.append(np.diagonal(vec @ mat.transpose(2, 0, 1) @ vec.conj().T, axis1=1, axis2=2).T)
    np.testing.assert_allclose(diag, projected, atol=1e-13, rtol=1e-12)
    path = [[0., 0., 0.], [0.5, 0., 0.], [0.5, 0.5, 0.]]
    # The same metric S(k) = I + 0.035 H(k) on the symmetry path.
    rp = np.vstack((r, np.zeros(3)))
    hp = np.concatenate((h, np.zeros((1, n, n), complex)))
    sp = np.concatenate((0.035*h, np.eye(n)[None]))
    spectrum, _, _ = _calc.calc_cpa_Akw(path, 12, np.eye(3), hp, rp, mu, sigma, z.real, z, S_r=sp)
    kp, _, _ = P.mk_klist(path, 12, np.eye(3))
    hk = F.gen_ham(kp, h, r)
    sk = np.eye(n)+0.035*hk
    gk = np.linalg.inv((z+mu)[:, None, None, None]*sk-hk-sigma[:, None])
    ref = -np.trace(sk @ gk, axis1=2, axis2=3).imag.T/np.pi
    np.testing.assert_allclose(spectrum, ref, atol=1e-12, rtol=1e-12)
    assert np.all(spectrum > 0)
    return dict(rho=rho, dirty=dirty, sigma=sigma, diag=diag, spectrum=spectrum)


def test_two_orbital():
    _evaluate('two')


def test_two_orbital_rashba():
    _evaluate('soc')


def test_five_orbital_3d():
    _evaluate('five')


def test_spectrum_frequency_selection():
    from unittest.mock import patch
    from tempfile import TemporaryDirectory

    r, h = _model('two')
    om = (2*np.arange(64)+1)*np.pi*0.03
    rng = np.random.default_rng(42)
    shape = (2, 2, len(om), len(r))
    sig = .001*(rng.normal(size=shape)+1j*rng.normal(size=shape))
    args = ([[0., 0., 0.], [.5, 0., 0.]], 4, np.eye(3), 0., h, [], r, -2., 2., .05, 20, .03)
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/'self.npz'
        for mode in ('uniform', 'ir', 'maxent'):
            data = dict(rvec=r, temp=.03, mu=0.)
            if mode != 'ir':
                data.update(sigma=sig, iw=om)
            if mode != 'uniform':
                data.update(sigma_ir=sig[:, :, ::4], iw_ir=om[::4])
            np.savez(path, **data)
            archive = np.load(path)
            with patch.object(np, 'load', return_value=archive), \
                 patch.object(F, 'gen_green', wraps=F.gen_green) as green, \
                 patch.object(F, 'pade_with_trace') as pade, \
                 patch.object(_calc._maxent, 'maxent_trace_spectrum') as maxent:
                P.spectrum_on_path(*args, sw_maxent=mode == 'maxent')
            if mode == 'ir':
                green.assert_not_called()
                np.testing.assert_array_equal(pade.call_args.args[1], 1j*om[::4])
            elif mode == 'uniform':
                klist = _calc._lattice.mk_klist(*args[:3])[0]
                phase = np.exp(-2j*np.pi*klist.dot(r.T))
                ref = np.einsum('mnwr,kr->mnwk', sig[:, :, :40], phase)
                np.testing.assert_allclose(green.call_args.args[0], ref, atol=1e-14)
                np.testing.assert_array_equal(pade.call_args.args[1], 1j*om[:40])
            else:
                assert green.call_args.args[0].shape[2] == len(om)
                np.testing.assert_array_equal(maxent.call_args.args[1], om)


if __name__ == '__main__':
    sys.exit(T.run_standalone(globals()))
