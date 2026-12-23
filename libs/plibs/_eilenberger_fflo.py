#!/usr/bin/env python
# -*- coding:utf-8 -*-
"""
Homogeneous Eilenberger equation with a uniform pair momentum: Fulde-Ferrell (FF) state in a Zeeman field.

For Delta(r,k) = Delta phi(k) exp(i Q.r) the clean equation is solved by w_n -> w_n + i(h + hbar v_F.Q/2),
    f = Delta phi/S,  S = sqrt((w_n + i a)^2 + Delta^2 |phi|^2),  a = h +- hbar v_F.Q/2.
The coupling and the cutoff are eliminated by the zero-field Tc0. With <|phi|^2> = 1 and
L(a,T) = Re psi(1/2 + i a/(2 pi T)) - psi(1/2) the normal state is unstable to the pair momentum Q if
    ln(T/Tc0) + <|phi|^2 L(a,T)> < 0,
and the free energy per normal-state DOS N0 (one spin) relative to the normal state is
    Omega = Delta^2 [ln(T/Tc0) + <|phi|^2 L>] - 2 pi T sum_{n>=0} <2 Re(S - w - i a) - Delta^2 |phi|^2 Re 1/(w + i a)>.
calc_fflo includes only paramagnetic depairing (no vector potential) and only one Q: LO and other modulated
states can lower the energy further, so the FF region found there is a lower bound of the FFLO region.

calc_fflo_orbital adds the orbital effect to the linearized equation, i.e. the second-order B_c2(T). The pair
moves in Landau levels |n> perpendicular to B and as exp(i Q z) along B, and with D(beta) = exp(beta a^+ - beta^* a)
    M_mn = ln(T/Tc0) delta_mn + int_0^inf ds pi T/sinh(pi T s)
           [delta_mn - cos(s h) <|phi|^2 exp(-i s hbar v_par Q/2) <m|D(beta)|n>>],
    beta = s hbar (v1 + i v2)/(2 sqrt(2) l),   l^2 = Phi0/(2 pi B),
B_c2 being the largest field with a zero eigenvalue of M. v1, v2 are the velocities perpendicular to B after the
area-preserving rescaling that makes <|phi|^2 v_i v_j> isotropic (the GL vortex-lattice anisotropy).
"""
import numpy as np
import scipy.interpolate as scinterp
import scipy.optimize as scopt
import scipy.sparse as scsparse
import scipy.special as scsp

__all__ = ['fflo_instability', 'fflo_second_order_field', 'fflo_free_energy', 'calc_fflo', 'OrbitalPairing',
           'calc_fflo_orbital']

MU_B = 5.7883818e-5      # Bohr magneton [eV/T]; h = mu_B B for g = 2
PHI0 = 2.067833848e5     # flux quantum h/2e [T A^2]
_DELTA0 = np.pi*np.exp(-np.euler_gamma)     # isotropic weak-coupling Delta(T=0)/Tc0
_X_TABLE = 12.0
_xs = np.linspace(0.0, _X_TABLE, 2401)
_L_TABLE = scinterp.CubicSpline(_xs, scsp.digamma(0.5+1j*_xs).real-scsp.digamma(0.5))


def _depairing(x: np.ndarray) -> np.ndarray:
    """Re psi(1/2+ix)-psi(1/2) for real x (spline, asymptotic series beyond the table)."""
    x = np.abs(x)
    big = np.maximum(x, _X_TABLE)
    return np.where(x < _X_TABLE, _L_TABLE(np.minimum(x, _X_TABLE)),
                    np.log(big)+1.0/(24.0*big**2)+7.0/(960.0*big**4)-scsp.digamma(0.5))


def _histogram(weight: np.ndarray, coords: list, nbins: list, power: tuple = (1, 1)) -> tuple:
    """Linear (cloud-in-cell) binning: compresses a Fermi surface to the distribution of the given coordinates >= 0.
    The nodes of a coordinate c are uniform in c**(1/power); its mean is conserved for any power."""
    idx, frac, axes = [], [], []
    for c, n, pw in zip(coords, nbins, power):
        lo, hi = c.min(), c.max()
        if hi-lo <= 1.0e-10*max(abs(hi), 1.0e-300):
            axes.append(np.array([c.mean()]))
            idx.append(np.zeros(len(c), dtype=np.int64))
            frac.append(np.zeros(len(c)))
            continue
        ax = np.linspace(lo**(1.0/pw), hi**(1.0/pw), n)**pw
        i = np.clip(np.searchsorted(ax, c, side='right')-1, 0, n-2)
        axes.append(ax)
        idx.append(i)
        frac.append(np.clip((c-ax[i])/(ax[i+1]-ax[i]), 0.0, 1.0))
    shape = tuple(len(a) for a in axes)
    hist = np.zeros(shape)
    for corner in np.ndindex(*(2,)*len(axes)):
        w, pos = weight.copy(), []
        for c, i, f, n in zip(corner, idx, frac, shape):
            w = w*(f if c else 1.0-f)
            pos.append(np.minimum(i+c, n-1))
        np.add.at(hist, tuple(pos), w)
    keep = hist > 0.0
    grids = np.meshgrid(*axes, indexing='ij')
    return hist[keep], [g[keep] for g in grids]


def fflo_instability(temp: float, h: np.ndarray | float, q: np.ndarray | float, wphi: np.ndarray,
                     vq: np.ndarray, tc0: float) -> np.ndarray:
    """
    @brief Linearized gap equation ln(T/Tc0)+<|phi|^2 L>; the normal state is unstable where it is negative.
    @param temp: temperature k_B*T [eV]
    @param    h: Zeeman energy [eV] (broadcast with q)
    @param    q: pair momentum |Q| [1/length unit of vq]
    @param wphi: Fermi-surface weights times |phi|^2, sum 1 [Nfs]
    @param   vq: hbar v_F along Q [Nfs]
    @param  tc0: zero-field transition temperature k_B*Tc0 [eV]
    @return array of the broadcast shape of h and q
    """
    h, q = np.broadcast_arrays(np.asarray(h, dtype=np.float64), np.asarray(q, dtype=np.float64))
    shift = 0.5*q[..., None]*vq
    c = 1.0/(2.0*np.pi*temp)
    pair = 0.5*(_depairing(c*(h[..., None]+shift))+_depairing(c*(h[..., None]-shift)))
    return np.log(temp/tc0)+pair @ wphi


def fflo_second_order_field(temp: float, wphi: np.ndarray, vq: np.ndarray, tc0: float,
                            nq: int = 80, nh: int = 120, hmax: float | None = None) -> tuple[float, float, float]:
    """
    @brief Largest field at which the normal state is unstable, for Q=0 and maximized over |Q|.
    @param temp, wphi, vq, tc0: see fflo_instability
    @param   nq, nh: points of the initial |Q| and h scans (the maximum is then refined)
    @param     hmax: upper end of the field scan (default 4 Delta0)
    @return h_uniform, h_ff, q_ff: fields [eV] and the optimal |Q|; q_ff=0 if a finite Q does not help
    """
    hmax = 4.0*_DELTA0*tc0 if hmax is None else hmax
    hs = np.linspace(0.0, hmax, nh)
    vrms = np.sqrt(np.sum(wphi*vq**2)/np.sum(wphi))

    def field(q: float) -> float:
        val = fflo_instability(temp, hs, q, wphi, vq, tc0)
        neg = np.flatnonzero(val < 0.0)
        if len(neg) == 0:
            return 0.0
        i = neg[-1]
        if i == nh-1:
            return hmax
        return scopt.brentq(lambda x: float(fflo_instability(temp, x, q, wphi, vq, tc0)), hs[i], hs[i+1])

    h0 = field(0.0)
    if vrms <= 0.0:
        return h0, h0, 0.0
    qs = np.linspace(0.0, 4.0*_DELTA0*tc0/vrms, nq+1)
    fields = np.array([h0]+[field(q) for q in qs[1:]])
    i = int(fields.argmax())
    if i == nq:                                      # slow sheets: the optimum may lie further out
        qs = np.linspace(0.0, 8.0*qs[-1], 4*nq+1)
        fields = np.array([h0]+[field(q) for q in qs[1:]])
        i = int(fields.argmax())
    lo, hi = qs[max(i-1, 0)], qs[min(i+1, len(qs)-1)]
    res = scopt.minimize_scalar(lambda q: -field(q), bounds=(lo, hi), method='bounded',
                                options={'xatol': 1.0e-4*(hi-lo)})
    qbest, hbest = (float(res.x), -float(res.fun)) if -res.fun > fields[i] else (float(qs[i]), float(fields[i]))
    if hbest <= h0*(1.0+1.0e-6):
        return h0, h0, 0.0
    return h0, hbest, qbest


def fflo_free_energy(temp: float, damp: np.ndarray, h: float, q: np.ndarray, wf: np.ndarray, phi2: np.ndarray,
                     vq: np.ndarray, tc0: float) -> np.ndarray:
    """
    @brief Free energy (Omega_s-Omega_n)/N0 [eV^2] of the FF state on a grid of amplitudes and momenta.
    @param temp, h, tc0: k_B*T, Zeeman energy and k_B*Tc0 [eV]
    @param     damp: gap amplitudes Delta [Nd] [eV]
    @param        q: pair momenta |Q| [Nq]
    @param wf, phi2: Fermi-surface weights (sum 1) and |phi|^2 with <|phi|^2>=1 [Nfs]
    @param       vq: hbar v_F along Q [Nfs]
    @return Omega [Nd, Nq]
    """
    damp, q = np.atleast_1d(damp).astype(np.float64), np.atleast_1d(q).astype(np.float64)
    a = np.stack([h+0.5*q[:, None]*vq, h-0.5*q[:, None]*vq])                      # [2, Nq, Nfs]
    D = damp[:, None, None, None]**2*phi2                                         # [Nd, 1, 1, Nfs]
    nw = int(np.ceil(max(30.0*tc0, 6.0*damp.max(), 6.0*abs(h))/(2.0*np.pi*temp)))
    acc = np.zeros((len(damp), 2, len(q)))
    for n in range(nw):
        z = np.pi*temp*(2*n+1)+1j*a
        acc += (D*(2.0/(np.sqrt(z*z+D)+z)-1.0/z).real) @ wf
    tail = (D*D*(1.0/(2.0*np.pi*temp*nw+1j*a)**2).real) @ wf/8.0      # sum_{n>=nw} of the leading D^2/(4 z^3)
    lin = fflo_instability(temp, h, q, wf*phi2, vq, tc0)
    return damp[:, None]**2*lin+(tail-2.0*np.pi*temp*acc).mean(axis=1)


def _minimize_free_energy(temp: float, h: float, qs: np.ndarray, fs: tuple, tc0: float) -> tuple[float, float, float]:
    """Global minimum over Delta>0 and q in qs (refined if qs has several points): Omega, Delta, q."""
    top = 1.6*_DELTA0*tc0
    ds = np.linspace(0.03, 1.0, 24)*top
    om = fflo_free_energy(temp, ds, h, qs, *fs, tc0)
    i, j = np.unravel_index(om.argmin(), om.shape)
    if len(qs) == 1:
        res = scopt.minimize_scalar(lambda d: fflo_free_energy(temp, d, h, qs, *fs, tc0)[0, 0],
                                    bounds=(ds[i-1] if i > 0 else 0.0, ds[min(i+1, 23)]), method='bounded',
                                    options={'xatol': 1.0e-5*top})
        return float(res.fun), float(res.x), float(qs[0])
    qtop = qs[-1]
    res = scopt.minimize(lambda x: fflo_free_energy(temp, abs(x[0])*top, h, abs(x[1])*qtop, *fs, tc0)[0, 0]/tc0**2,
                         (ds[i]/top, qs[j]/qtop), method='Nelder-Mead',
                         options={'xatol': 1.0e-4, 'fatol': 1.0e-9, 'maxiter': 80,
                                  'initial_simplex': [(ds[i]/top, qs[j]/qtop), (1.1*ds[i]/top, qs[j]/qtop),
                                                      (ds[i]/top, 0.95*qs[j]/qtop)]})
    return float(res.fun)*tc0**2, abs(float(res.x[0]))*top, abs(float(res.x[1]))*qtop


def _bisect(good: float, bad: float, test, nit: int = 12) -> float:
    """Boundary between a point where test is true (good) and one where it is false (bad)."""
    for _ in range(nit):
        mid = 0.5*(good+bad)
        good, bad = (mid, bad) if test(mid) else (good, mid)
    return 0.5*(good+bad)


def _prepare_fs(fs: dict, directions: list | np.ndarray, vscale: float | list | None) -> tuple:
    """Velocities [Nfs, 3], weights (sum 1), |phi|^2 (mean 1) with the mass renormalization, and unit directions."""
    phi2 = np.abs(np.asarray(fs['phi']))**2
    v = np.stack([fs['vx'], fs['vy'], fs['vz'] if 'vz' in fs else np.zeros(len(phi2))], axis=1)
    wf = np.array(fs['nf'], dtype=np.float64)
    if vscale is not None:
        z = np.asarray(vscale, dtype=np.float64)
        if np.any(z <= 0.0):
            raise ValueError('eil_fflo: vscale must be positive')
        z = np.full(len(wf), float(z)) if z.ndim == 0 else z[np.asarray(fs['band'], dtype=np.int64)]
        v, wf = v*z[:, None], wf/z
    wf = wf/wf.sum()
    if not np.sum(wf*phi2) > 0.0:
        raise ValueError('eil_fflo: the gap vanishes on the Fermi surface')
    phi2 = phi2/np.sum(wf*phi2)
    dirs = np.atleast_2d(np.asarray(directions, dtype=np.float64))
    if dirs.shape[1] != 3 or np.any(np.linalg.norm(dirs, axis=1) == 0.0):
        raise ValueError('eil_fflo: every direction needs three components, not all zero')
    dirs = dirs/np.linalg.norm(dirs, axis=1)[:, None]
    return v, wf, phi2, dirs


def calc_fflo(fs: dict, tc0: float, directions: list | np.ndarray, trange: tuple = (0.1, 0.7), nt: int = 7,
              kb: float = 1.0, avec: np.ndarray | None = None, vscale: float | list | None = None,
              fname: str = 'eil_fflo.dat') -> list:
    """
    @brief Field-temperature phase boundaries of the uniform and FF states for a given gap structure.

    For every T: the upper field of the uniform state (second or first order), the second-order FF field
    for each direction of Q, and for the best direction the FF upper field (also if first order) and the
    field above which FF is lower in energy than the uniform state. FF is realized if its upper field exceeds
    that of the uniform state. The gap structure phi(k_F) is kept fixed for all h and Q.
    @param         fs: Fermi surface with 'nf', 'phi', 'vx', 'vy' (and 'vz', 'band'), e.g. build_wannier_fs
                       with a gap; hbar*v_F in eV*length
    @param        tc0: zero-field k_B*Tc0 [eV]
    @param directions: Cartesian directions of Q [Ndir, 3]
    @param     trange: (T_min, T_max)/Tc0 of the sweep
    @param         nt: number of temperatures
    @param         kb: Boltzmann constant [eV/K]
    @param       avec: lattice vectors as rows: adds Q in fractional coordinates (the fflo_q/N of option 15)
    @param     vscale: mass renormalization m_band/m*: v_F -> vscale*v_F, DOS -> DOS/vscale; a number or a
                       list indexed by the band number
    @param      fname: output file
    @return list of dicts, one per temperature
    """
    v, wf, phi2, dirs = _prepare_fs(fs, directions, vscale)
    lin, full = [], []
    for d in dirs:
        vq = np.abs(v @ d)                           # Q and -Q are equivalent after the spin average
        w1, (v1,) = _histogram(wf*phi2, [vq], [600])
        lin.append((w1/w1.sum(), v1))
        # uniform in |phi|: resolves the nodes, where the low-energy states are
        w2, (v2, p2) = _histogram(wf, [vq, phi2], [40, 32], (1, 2))
        full.append((w2/w2.sum(), p2/np.sum(w2/w2.sum()*p2), v2))
    unit = _DELTA0*tc0
    tiny = -1.0e-6*unit**2
    print(f'FF state: Tc0 = {tc0/kb:.4f} K, h unit Delta0 = {_DELTA0:.4f} Tc0 = {unit:.4e} eV '
          f'({unit/MU_B:.2f} T for g=2); paramagnetic depairing only', flush=True)
    results = []
    for t in np.linspace(trange[0], trange[1], nt):
        temp = t*tc0
        second = [fflo_second_order_field(temp, w, vq, tc0) for w, vq in lin]
        ib = int(np.argmax([s[1] for s in second]))
        h2, hff, qff = second[ib]
        fsb, zero = full[ib], np.zeros(1)

        def uniform(h: float) -> float:
            return _minimize_free_energy(temp, h, zero, fsb, tc0)[0]

        hup = max(h2, 0.05*unit)
        huni = _bisect(h2, 2.0*hup, lambda h: uniform(h) < tiny) if uniform(1.002*hup) < tiny else h2
        r = {'T': temp, 'h_uniform': huni, 'uniform_first_order': huni > h2*1.001, 'h_ff_second': [s[1] for s in second],
             'h_ff': 0.0, 'ff_first_order': False, 'h_lower': 0.0, 'Q': np.zeros(3), 'direction': dirs[ib]}
        if qff > 0.0:
            qs = np.linspace(0.25, 3.0, 20)*qff      # sheets of different v_F can prefer another |Q| below Tc

            def ff(h: float) -> float:
                return _minimize_free_energy(temp, h, qs, fsb, tc0)[0]

            if ff(1.005*hff) < tiny:
                r['ff_first_order'] = True
                hff = _bisect(1.005*hff, 1.5*hff, lambda h: ff(h) < tiny)
                qff = _minimize_free_energy(temp, 0.999*hff, qs, fsb, tc0)[2]
            if hff > huni*1.0005:
                r['h_ff'], r['Q'] = hff, qff*dirs[ib]
                r['h_lower'] = _bisect(huni, 0.5*huni, lambda h: ff(h) < uniform(h)+tiny, nit=9)
        results.append(r)
        msg = (f'T/Tc0 = {t:.3f}: uniform up to h/Delta0 = {huni/unit:.4f} '
               f'({"first" if r["uniform_first_order"] else "second"} order)')
        if r['h_ff'] > 0.0:
            msg += (f'; FF for {r["h_lower"]/unit:.4f} < h/Delta0 < {hff/unit:.4f}'
                    f'{" (first order)" if r["ff_first_order"] else ""}, |Q| = {qff:.4e}, '
                    f'Q || {np.array2string(dirs[ib], precision=3)}')
        else:
            msg += '; no FF state'
        print(msg, flush=True)
    try:
        with open(fname, 'w') as f:
            f.write(f'# Tc0 = {tc0/kb:.6f} K, Delta0 = {unit:.6e} eV; B = h/mu_B (g=2)\n'
                    '# T/Tc0  T[K]  B_uniform[T] first_order  B_FF_lower[T] B_FF_upper[T] first_order (0 0: no FF)  '
                    '|Q|  Qx Qy Qz (Cartesian)  Q1 Q2 Q3 (fractional)  second-order B_FF[T] of directions '
                    + ' '.join(str(np.round(d, 3).tolist()).replace(' ', '') for d in dirs)+'\n')
            for r in results:
                qf = np.zeros(3) if avec is None else np.asarray(avec) @ r['Q']/(2.0*np.pi)
                f.write(f'{r["T"]/tc0:8.4f} {r["T"]/kb:9.4f} {r["h_uniform"]/MU_B:10.4f} {int(r["uniform_first_order"])} '
                        f'{r["h_lower"]/MU_B:10.4f} {r["h_ff"]/MU_B:10.4f} {int(r["ff_first_order"])} '
                        f'{np.linalg.norm(r["Q"]):12.5e} '+' '.join(f'{x:12.5e}' for x in (*r['Q'], *qf))+' '
                        + ' '.join(f'{x/MU_B:10.4f}' for x in r['h_ff_second'])+'\n')
    except OSError as e:
        print(f"Error: Failed to write '{fname}': {e}", flush=True)
    return results


class OrbitalPairing:
    """
    Linearized gap equation in a field along bhat with orbital and Zeeman depairing (see the module docstring).
    The Fermi-surface average <|phi|^2 <m|D|n>> depends on s and B only through x = s sqrt(B), so it is
    tabulated once in x, resolved in v_par; M(T,B,Q) then costs one s integral.
    """

    def __init__(self, wphi: np.ndarray, v: np.ndarray, bhat: np.ndarray, tc0: float, nll: int = 6,
                 gfactor: float = 2.0, npar: int = 48, nx: int = 500):
        """
        @param    wphi: Fermi-surface weights times |phi|^2 [Nfs] (normalized here)
        @param       v: hbar v_F [Nfs, 3] [eV A]
        @param    bhat: field direction [3]
        @param     tc0: zero-field k_B*Tc0 [eV]
        @param     nll: number of Landau levels
        @param gfactor: g of the Zeeman energy h = g mu_B B/2
        @param npar,nx: nodes of the v_par distribution and of the table in s sqrt(B)
        """
        self.tc0, self.nll, self.zeeman = tc0, nll, 0.5*gfactor*MU_B
        w = wphi/wphi.sum()
        bhat = np.asarray(bhat, dtype=np.float64)/np.linalg.norm(bhat)
        e1 = np.cross(bhat, np.eye(3)[np.abs(bhat).argmin()])
        e1 /= np.linalg.norm(e1)
        perp = v @ np.stack([e1, np.cross(bhat, e1)], axis=1)
        val, vec = np.linalg.eigh(perp.T @ (w[:, None]*perp))
        self.v2perp = float(np.sqrt(max(val[0], 0.0)*val[1]))         # <v_perp^2>/2 of the rescaled velocity
        self.has_orbital = bool(val[0] > 1.0e-10*max(val[1], 1.0e-300))
        if not self.has_orbital:
            raise ValueError('no orbital depairing for this field direction: the Fermi velocity has only one '
                             'component perpendicular to B (2D Fermi surface with B in the plane?)')
        perp = (perp @ vec)*(val[0]*val[1])**0.25/np.sqrt(val)
        vpar = v @ bhat
        self.vpar_rms = float(np.sqrt(w @ vpar**2))
        lo, hi = vpar.min(), vpar.max()
        if hi-lo < 1.0e-12*max(np.abs(v).max(), 1.0e-300):
            self.vpar = np.array([0.5*(lo+hi)])
            to_bin = scsparse.csr_matrix(np.ones((1, len(w))))
        else:
            self.vpar = np.linspace(lo, hi, npar)
            pos = (vpar-lo)/(self.vpar[1]-self.vpar[0])
            i = np.minimum(pos.astype(np.int64), npar-2)
            col = np.arange(len(w))
            to_bin = scsparse.csr_matrix((np.concatenate([1.0-pos+i, pos-i]),
                                          (np.concatenate([i, i+1]), np.concatenate([col, col]))),
                                         shape=(npar, len(w)))
        # beta = x*b; sinh grid: fine on the scale of the fastest sheet, reaching the slowest points
        b = np.sqrt(2.0*np.pi/PHI0)/(2.0*np.sqrt(2.0))*(perp[:, 0]+1j*perp[:, 1])
        self.xunit = 1.0/np.abs(b).max()
        self.y = np.linspace(0.0, np.arcsinh(1.0e4), nx)
        table = np.empty((nx, len(self.vpar), nll, nll), dtype=np.complex128)
        logfac = scsp.gammaln(np.arange(nll)+1.0)
        for ix, x in enumerate(self.xunit*np.sinh(self.y)):
            beta = x*b
            b2 = np.abs(beta)**2
            damp = w*np.exp(-0.5*b2)
            for m in range(nll):
                for n in range(m+1):
                    el = (np.exp(0.5*(logfac[n]-logfac[m]))*damp*scsp.eval_genlaguerre(n, m-n, np.minimum(b2, 1.0e4))
                          * np.where(b2 < 1.0e3, beta, 0.0)**(m-n))
                    table[ix, :, m, n] = to_bin @ el
                    if m > n:
                        table[ix, :, n, m] = to_bin @ (el.conj()*(-1.0)**(m-n))
        self.table = scinterp.CubicSpline(self.y, table, axis=0)
        self._kernel, self._phase = (None, None), (None, None)       # last (T,B) kernel and (T,Q grid) phases

    def _quadrature(self, temp: float) -> tuple[np.ndarray, np.ndarray]:
        """Gauss-Legendre panels in s up to 16/(pi T), refined towards s=0; weights include pi T/sinh(pi T s)."""
        top, unit = 16.0/(np.pi*temp), 1.0/self.tc0
        edges = np.concatenate([[0.0], unit*0.8*0.5**np.arange(5, 0, -1), np.arange(0.8*unit, top+0.8*unit, 0.8*unit)])
        x, w = np.polynomial.legendre.leggauss(12)
        half = 0.5*np.diff(edges)[:, None]
        s = (edges[:-1, None]+half*(1.0+x)).ravel()
        return s, (half*w).ravel()*np.pi*temp/np.sinh(np.pi*temp*s)

    def lowest(self, temp: float, field: float, q: np.ndarray | float, zeeman: bool = True) -> tuple:
        """
        @brief Lowest eigenvalue of M for each Q (negative: the normal state is unstable) and its Landau weights.
        @param   temp: k_B*T [eV]
        @param  field: B [T]
        @param      q: momenta along B [Nq] [1/A]
        @param zeeman: False switches the Zeeman energy off (orbital limit)
        @return eigenvalues [Nq], Landau-level weights [Nq, nll]
        """
        q = np.atleast_1d(np.asarray(q, dtype=np.float64))
        s, w = self._quadrature(temp)
        if self._kernel[0] != (temp, field):         # shared by the Q (and Zeeman on/off) at the same T and B
            A = self.table(np.minimum(np.arcsinh(s*np.sqrt(field)/self.xunit), self.y[-1]))     # [Ns, Npar, m, n]
            self._kernel = (temp, field), A.reshape(len(s), len(self.vpar), -1)
        A = self._kernel[1]
        c = w*np.cos(s*self.zeeman*field) if zeeman else w
        key = (temp, q.tobytes())
        if self._phase[0] == key:
            phase = self._phase[1]
        else:
            phase = np.exp(-0.5j*q[:, None, None]*s[:, None]*self.vpar).reshape(len(q), -1)
            if len(q) > 1:                           # the scan grid; single Q come from the refinement
                self._phase = key, phase
        K = phase @ (c[:, None, None]*A).reshape(-1, self.nll**2)
        # the 1/s singularity of the two terms at s=0 cancels node by node
        M = np.sum(w)*np.eye(self.nll)-K.reshape(-1, self.nll, self.nll)
        M = 0.5*(M+M.conj().swapaxes(1, 2))+np.log(temp/self.tc0)*np.eye(self.nll)
        val, vec = np.linalg.eigh(M)
        return val[:, 0], np.abs(vec[:, :, 0])**2

    def orbital_field(self, temp: float) -> float:
        """Orbital limit B_orb(T) [T] without the Zeeman energy (0 above Tc0)."""
        if temp >= self.tc0:
            return 0.0
        test = lambda b: float(self.lowest(temp, b, 0.0, zeeman=False)[0][0])
        hi = PHI0/(2.0*np.pi)*(np.pi*self.tc0)**2/self.v2perp
        while test(hi) < 0.0:
            hi *= 1.6
        lo = hi/1.6
        while test(lo) > 0.0:
            lo /= 1.6
        return float(scopt.brentq(test, lo, lo*1.6 if lo*1.6 < hi else hi, rtol=1.0e-6))

    def critical_field(self, temp: float, nq: int = 40, nb: int = 24) -> dict:
        """
        @brief Second-order B_c2(T) with both depairing effects, for Q=0 and maximized over Q || B.
        @param temp: k_B*T [eV]
        @param nq, nb: points of the initial Q and B scans
        @return dict 'orbital', 'uniform', 'fflo' [T], 'q' [1/A] (0: a finite Q does not help), 'landau' weights
        """
        borb = self.orbital_field(temp)
        out = {'orbital': borb, 'uniform': 0.0, 'fflo': 0.0, 'q': 0.0, 'landau': np.eye(self.nll)[0]}
        if borb == 0.0:
            return out
        qs = np.zeros(1)
        if self.vpar_rms > 0.0:
            qs = np.linspace(0.0, 5.0*_DELTA0*self.tc0/self.vpar_rms, nq)
        # neither effect alone is exceeded: B_orb, and the largest paramagnetic field scanned in calc_fflo
        bs = np.linspace(0.0, min(1.02*borb, 4.0*_DELTA0*self.tc0/self.zeeman if self.zeeman > 0 else np.inf), nb+1)[1:]
        vals = np.array([self.lowest(temp, b, qs)[0] for b in bs])

        def root(f, col: np.ndarray) -> float:
            neg = np.flatnonzero(col < 0.0)
            if len(neg) == 0:
                return float(scopt.brentq(f, 1.0e-6*bs[0], bs[0])) if f(1.0e-6*bs[0]) < 0.0 else 0.0
            i = neg[-1]
            return float(bs[-1]) if i == nb-1 else float(scopt.brentq(f, bs[i], bs[i+1], rtol=1.0e-7))

        def best_q(b: float) -> tuple[float, float]:
            val = self.lowest(temp, b, qs)[0]
            i = int(val.argmin())
            if len(qs) == 1:
                return float(val[0]), 0.0
            res = scopt.minimize_scalar(lambda q: float(self.lowest(temp, b, q)[0][0]), method='bounded',
                                        bounds=(qs[max(i-1, 0)], qs[min(i+1, nq-1)]), options={'xatol': 1.0e-4*qs[1]})
            return (float(res.fun), float(res.x)) if res.fun < val[i] else (float(val[i]), float(qs[i]))

        out['uniform'] = root(lambda b: float(self.lowest(temp, b, 0.0)[0][0]), vals[:, 0])
        out['fflo'] = root(lambda b: best_q(b)[0], vals.min(axis=1))
        q = best_q(out['fflo'])[1] if out['fflo'] > out['uniform']*(1.0+1.0e-4) else 0.0
        if q == 0.0:
            out['fflo'] = out['uniform']
        out['q'] = q
        if out['fflo'] > 0.0:
            out['landau'] = self.lowest(temp, out['fflo'], q)[1][0]
        return out


def calc_fflo_orbital(fs: dict, tc0: float, directions: list | np.ndarray, trange: tuple = (0.1, 0.9), nt: int = 9,
                      kb: float = 1.0, avec: np.ndarray | None = None, vscale: float | list | None = None,
                      maki: float | list | None = None, gfactor: float = 2.0, nll: int = 6,
                      fname: str = 'eil_fflo_orbital.dat') -> list:
    """
    @brief Second-order B_c2(T) with orbital and paramagnetic depairing and a modulation Q || B (FFLO).

    The Maki parameter is alpha = sqrt(2) B_orb(0)/B_P with B_P = Delta0/(sqrt(2) g mu_B/2) and the isotropic
    weak-coupling Delta0. It follows from the Fermi velocities; maki replaces it by given values through a common
    factor on v_F (B_orb ~ 1/v_F^2). +Q and -Q (FF and LO) are degenerate at B_c2. A first-order transition,
    possible at large alpha, is outside the linearized equation: compare with calc_fflo.
    @param         fs, tc0, trange, nt, kb, avec, vscale: see calc_fflo (hbar v_F in eV A)
    @param directions: Cartesian directions of B (and Q) [Ndir, 3]
    @param       maki: Maki parameter(s) to impose (None: that of the Fermi surface)
    @param    gfactor: g of the Zeeman energy g mu_B B/2
    @param        nll: number of Landau levels
    @param      fname: output file
    @return list of dicts: 'direction', 'maki', 'orbital0' [T] and 'curve' (critical_field at every T)
    """
    v, wf, phi2, dirs = _prepare_fs(fs, directions, vscale)
    bpauli = _DELTA0*tc0/(np.sqrt(2.0)*0.5*gfactor*MU_B)
    print(f'B_c2 with orbital and Zeeman depairing: Tc0 = {tc0/kb:.4f} K, B_P = Delta0/(sqrt(2) mu) = {bpauli:.3f} T '
          f'(g = {gfactor}), {nll} Landau levels, Q || B', flush=True)
    results = []
    for d in dirs:
        name = np.array2string(d, precision=3)
        try:
            pair = OrbitalPairing(wf*phi2, v, d, tc0, nll, gfactor)
        except ValueError as e:
            print(f'B || {name}: {e}', flush=True)
            continue
        natural = np.sqrt(2.0)*pair.orbital_field(0.03*tc0)/bpauli
        for alpha in ([natural] if maki is None else np.atleast_1d(maki)):
            scale = np.sqrt(natural/alpha)
            if maki is not None:
                pair = OrbitalPairing(wf*phi2, scale*v, d, tc0, nll, gfactor)
            print(f'B || {name}: Maki parameter {alpha:.3f}, B_orb(0) = {alpha*bpauli/np.sqrt(2.0):.3f} T'
                  + ('' if maki is None else f' (v_F x {scale:.3f}; the Fermi surface gives {natural:.3f})'), flush=True)
            curve = []
            for t in np.linspace(trange[0], trange[1], nt):
                c = pair.critical_field(t*tc0)
                c['T'] = t*tc0
                curve.append(c)
                msg = f'  T/Tc0 = {t:.3f}: B_orb = {c["orbital"]:.3f}, B_c2(Q=0) = {c["uniform"]:.3f}'
                if c['q'] > 0.0:
                    msg += f', B_c2(Q) = {c["fflo"]:.3f} T, |Q| = {c["q"]:.4e}'
                else:
                    msg += ' T, no FFLO'
                if c['landau'].argmax() > 0:
                    msg += f', Landau level {c["landau"].argmax()}'
                if nll > 1 and c['landau'][-2:].sum() > 2.0e-2:      # two: even and odd levels may decouple
                    msg += ' (highest Landau levels occupied: raise nll)'
                print(msg, flush=True)
            results.append({'direction': d, 'maki': float(alpha), 'orbital0': alpha*bpauli/np.sqrt(2.0), 'curve': curve})
    try:
        with open(fname, 'w') as f:
            f.write(f'# Tc0 = {tc0/kb:.6f} K, B_P = {bpauli:.6f} T, g = {gfactor}; one block per direction and Maki parameter\n')
            for r in results:
                f.write(f'# B || Q || {np.round(r["direction"], 4).tolist()}, Maki parameter {r["maki"]:.6f}, '
                        f'B_orb(0) = {r["orbital0"]:.6f} T\n'
                        '# T/Tc0  T[K]  B_orb[T]  B_c2(Q=0)[T]  B_c2[T]  |Q|  Q1 Q2 Q3 (fractional)  Landau weights\n')
                for c in r['curve']:
                    qf = np.zeros(3) if avec is None else np.asarray(avec) @ r['direction']*c['q']/(2.0*np.pi)
                    f.write(f'{c["T"]/tc0:8.4f} {c["T"]/kb:9.4f} {c["orbital"]:12.5f} {c["uniform"]:12.5f} {c["fflo"]:12.5f} '
                            f'{c["q"]:12.5e} '+' '.join(f'{x:12.5e}' for x in qf)+' '
                            + ' '.join(f'{x:7.4f}' for x in c['landau'])+'\n')
                f.write('\n\n')
    except OSError as e:
        print(f"Error: Failed to write '{fname}': {e}", flush=True)
    return results
