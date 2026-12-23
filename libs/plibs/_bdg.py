#!/usr/bin/env python
# -*- coding:utf-8 -*-
"""
Superconducting state of an impurity supercell: real-space Bogoliubov-de Gennes (BCS mean-field) equations

    H_BdG = [[H, D], [D^+, -H*]],     Psi = (c_up, c^+_down),   H = H_supercell - mu
    D_ij  = -V_ij <c_j,down c_i,up> = -V_ij sum_n u_i^n conj(v_j^n) f(E_n)

i, j run over (site, orbital) of the supercell of _impurity.impurity_supercell.  The attraction V_ij > 0 acts on
one site and on chosen bonds; every D_ij is an independent unknown, so the gap may be suppressed at an impurity
and admix other symmetries around it.  The filling is fixed by a Newton step of mu in the same iteration.
Spin-independent H (no SOC, Zeeman or magnetic impurity), S_z = 0 pairs, orthogonal basis.
"""
import numpy as np
import scipy.linalg as sclin
import scipy.special as scsp
import libs.flibs as flibs
import libs.plibs._bands as _bands
import libs.plibs._impurity as _impurity
import libs.plibs._lattice as _lattice
import libs.plibs._nmr as _nmr
import libs.plibs._response as _response

__all__ = ['pairing_supercell', 'gap_supercell', 'solve_bdg', 'bdg_ldos', 'calc_bdg_impurity']


def _orbital_matrix(V: float | list | np.ndarray, Norb: int, name: str) -> np.ndarray:
    """A number (intra-orbital pairs only) or a real [Norb, Norb] matrix."""
    V = np.asarray(V, dtype=np.float64)
    if V.ndim == 0:
        return V*np.eye(Norb)
    if V.shape != (Norb, Norb):
        raise ValueError(f'{name} must be a number or an Norb x Norb matrix (Norb={Norb}), got shape {V.shape}')
    return V


def pairing_supercell(Norb: int, cell: list, V_onsite: float | np.ndarray, V_bond: float | np.ndarray = 0.0,
                      bonds: list = ((1, 0, 0), (0, 1, 0))) -> np.ndarray:
    """
    @brief Pairing interaction V_ij of the supercell (positive: attraction).
    @param     Norb: orbitals per site
    @param     cell: supercell size per axis
    @param V_onsite: V(R=0) [eV]: a number (intra-orbital) or a symmetric [Norb, Norb] matrix V_lm
    @param   V_bond: V(R) [eV] on every bond: a number or [Norb, Norb], entry (l, m) for l at 0 and m at R
    @param    bonds: lattice vectors R; -R is added with the transposed matrix
    @return    Vmat: [Norb*Nsite, Norb*Nsite] (orbital fast, site slow)
    """
    V0, V1 = _orbital_matrix(V_onsite, Norb, 'V_onsite'), _orbital_matrix(V_bond, Norb, 'V_bond')
    if not np.allclose(V0, V0.T):
        raise ValueError('V_onsite must be symmetric')
    rv, blocks = [(0, 0, 0)], [V0]
    if np.any(V1):
        for R in bonds:
            R = tuple(int(x) for x in R)
            if len(R) != 3 or R == (0, 0, 0) or R in rv:
                raise ValueError(f'bonds must be distinct non-zero lattice vectors (give R or -R, not both): {R}')
            rv += [R, tuple(-x for x in R)]
            blocks += [V1, V1.T]
    return _impurity.impurity_supercell(np.array(blocks), np.array(rv, dtype=np.float64), cell, [], 0.0)[0].real


def gap_supercell(klist: np.ndarray, delta_k: np.ndarray, cell: list) -> np.ndarray:
    """
    @brief Real-space gap of the pristine supercell from Delta(k) on the commensurate mesh.
    @param   klist: the cell[0] x cell[1] x cell[2] mesh, in any order [Nk, 3]
    @param delta_k: orbital gap [Nk, Norb, Norb], in the convention of gen_ham
    @param    cell: supercell size per axis
    @return  delta: [Norb*Nsite, Norb*Nsite]
    """
    rlist = np.asarray(_lattice.gen_rlist(*cell), dtype=np.float64)
    delta_r = np.tensordot(np.exp(2j*np.pi*rlist @ klist.T), delta_k, axes=1)/len(klist)
    return _impurity.impurity_supercell(delta_r, rlist, cell, [], 0.0)[0]


def _diagonalize(ham: np.ndarray, delta: np.ndarray, mu: float, Norb: int) -> tuple[np.ndarray, np.ndarray]:
    N = len(ham)
    bdg = flibs.gen_bdg_ham(ham-mu*np.eye(N), delta, Norb)
    if not np.any(bdg.imag):                                          # real symmetric: several times faster
        bdg = np.asfortranarray(bdg.real)
    return sclin.eigh(bdg, overwrite_a=True, check_finite=False, driver='evd')


def _filling(eig: np.ndarray, uni: np.ndarray, temp: float, Nsite: int, slope: bool = True) -> tuple[float, float]:
    """Electrons per site and spin, and its mu derivative at fixed gap (static response of tau_3)."""
    N = len(eig)//2
    f = scsp.expit(-eig/temp)
    tau3 = 2.0*np.sum(np.abs(uni[:N])**2, axis=0)-1.0
    fill = 0.5*(N+tau3 @ f)/Nsite
    if not slope:
        return fill, 0.0
    A2 = np.abs(2.0*(uni[:N].conj().T @ uni[:N])-np.eye(2*N))**2
    de = eig[:, None]-eig[None, :]
    near = np.abs(de) < 1.0e-6*temp
    ratio = -(f[:, None]-f[None, :])/np.where(near, 1.0, de)
    return fill, 0.5*float(np.sum(A2*np.where(near, (f*(1.0-f))[:, None]/temp, ratio)))/Nsite


class _Anderson:
    """Anderson acceleration of a fixed-point iteration x -> g(x); restarts when the residual grows."""

    def __init__(self, depth: int = 6):
        self.depth, self.x, self.r = depth, [], []

    def __call__(self, x: np.ndarray, g: np.ndarray) -> np.ndarray:
        r = g-x
        if self.r and np.linalg.norm(r) > 2.0*np.linalg.norm(self.r[-1]):
            self.x, self.r = [], []
        self.x, self.r = (self.x+[x])[-self.depth:], (self.r+[r])[-self.depth:]
        if len(self.r) == 1:
            return g
        dr = np.array([a-r for a in self.r[:-1]]).T
        dx = np.array([a-x for a in self.x[:-1]]).T
        c = np.linalg.lstsq(dr, -r, rcond=1.0e-8)[0]
        return g+(dx+dr) @ c


def solve_bdg(ham: np.ndarray, delta: np.ndarray, temp: float, fill: float, Norb: int, mu: float,
              Vmat: np.ndarray | None = None, fix_mu: bool = False, eps: float = 1.0e-5, itemax: int = 200,
              gap_scale: float | None = None, verbose: bool = True) -> dict:
    """
    @brief Solve the BdG equations of a supercell for the gap and the chemical potential.
    @param     ham: normal-state supercell Hamiltonian without mu [N, N], N = Norb*Nsite
    @param   delta: initial gap [N, N]; its part on the pairs with V_ij != 0 seeds the iteration
    @param    temp: k_B*T [eV]
    @param    fill: electrons per site and spin
    @param    Norb: orbitals per site
    @param      mu: initial chemical potential [eV]
    @param    Vmat: pairing interaction (pairing_supercell); None keeps delta fixed and solves only for mu
    @param  fix_mu: keep mu instead of the filling
    @param     eps: convergence of the largest gap change relative to the largest gap, and of the filling
    @param  itemax: maximum number of iterations
    @param gap_scale: gap [eV] below 1e-4 of which the state is taken as normal (None: the initial maximum)
    @return dict: eig [2N], uni [2N, 2N] (columns; rows u then v), delta [N, N], mu, fill, converged, iterations
    """
    N = len(ham)
    Nsite = N//Norb
    delta = np.array(delta, dtype=np.complex128)
    pairs = None
    if Vmat is not None:
        pairs = np.nonzero(Vmat)
        delta = np.where(Vmat != 0.0, delta, 0.0)
        gap_scale = np.abs(delta).max() if gap_scale is None else gap_scale
        if len(pairs[0]) == 0 or np.abs(delta).max() < 1.0e-12:
            raise ValueError('the initial gap vanishes on every pair with an attraction: a bond gap (d, p, s+-) '
                             'needs V_bond on the matching bonds, an s-wave gap V_onsite')
    mixer = _Anderson()
    converged = False
    for it in range(1, itemax+1):
        eig, uni = _diagonalize(ham, delta, mu, Norb)
        n, slope = _filling(eig, uni, temp, Nsite, slope=not fix_mu)
        mu_new = mu
        if not fix_mu:
            step = 0.2*max(np.ptp(np.diag(ham).real), 1.0)
            mu_new = mu+float(np.clip((fill-n)/max(slope, 1.0e-8), -step, step))
        err_n = 0.0 if fix_mu else abs(n-fill)
        if pairs is None:
            err_d = 0.0
            new = delta
        else:
            f = scsp.expit(-eig/temp)
            new = np.zeros_like(delta)
            new[pairs] = -Vmat[pairs]*((uni[:N]*f) @ uni[N:].conj().T)[pairs]
            size = np.abs(new).max()
            if size < 1.0e-4*gap_scale:                               # above Tc
                pairs, delta, mu = None, np.zeros_like(delta), mu_new
                continue
            err_d = np.abs(new-delta).max()/size
        if verbose:
            print(f'  {it:4d}  max|Delta| = {np.abs(new).max():.6e} eV  change {err_d:.2e}  mu = {mu:.6f}  '
                  f'fill = {n:.6f}', flush=True)
        if err_d < eps and err_n < eps:
            converged = True
            break
        if pairs is None:
            mu = mu_new
            continue
        pack = lambda d, m: np.concatenate([d[pairs].real, d[pairs].imag, [m]])
        x = mixer(pack(delta, mu), pack(new, mu_new))
        m = len(pairs[0])
        delta = np.zeros_like(delta)
        delta[pairs] = x[:m]+1j*x[m:2*m]
        mu = float(x[-1])
    if not converged:
        print(f'Warning: BdG iteration not converged after {itemax} iterations', flush=True)
    return {'eig': eig, 'uni': uni, 'delta': delta, 'mu': mu, 'fill': n, 'converged': converged, 'iterations': it}


def bdg_ldos(eig: np.ndarray, uni: np.ndarray, Norb: int, wlist: np.ndarray, eta: float) -> np.ndarray:
    """
    @brief Local density of states per spin (average of up and down) with a Lorentzian of half width eta.
    @return ldos [Nsite, Norb, Nw] [1/eV]
    """
    N = len(eig)//2
    lor = lambda e: (eta/np.pi)/((wlist[None, :]-e[:, None])**2+eta**2)
    rho = 0.5*((np.abs(uni[:N])**2) @ lor(eig)+(np.abs(uni[N:])**2) @ lor(-eig))
    return rho.reshape(-1, Norb, len(wlist))


def _site_table(delta: np.ndarray, seed: np.ndarray, sol: dict, temp: float, Norb: int, rlist: np.ndarray,
                bonds: list) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Order parameter of the seeded symmetry, orbital-averaged gap on each bond, and filling, for every site."""
    N = len(delta)
    Nsite = N//Norb
    pattern = seed/np.abs(seed).max()
    order = np.sum((delta*pattern.conj()).reshape(Nsite, -1), axis=1)
    order = order/np.sum(np.abs(pattern.reshape(Nsite, -1))**2, axis=1)
    pos = np.rint(rlist).astype(np.int64)
    cell = pos.max(axis=0)+1
    index = np.empty(cell, dtype=np.int64)
    index[tuple(pos.T)] = np.arange(Nsite)
    blocks = delta.reshape(Nsite, Norb, Nsite, Norb)
    bond_gap = np.stack([np.trace(blocks[np.arange(Nsite), :, index[tuple(((pos+R) % cell).T)], :], axis1=1, axis2=2)/Norb
                         for R in np.asarray(bonds, dtype=np.int64)], axis=1)
    f = scsp.expit(-sol['eig']/temp)
    n = 0.5*((np.abs(sol['uni'][:N])**2) @ f+(np.abs(sol['uni'][N:])**2) @ (1.0-f))
    return order, bond_gap, n.reshape(Nsite, Norb).sum(axis=1)


def calc_bdg_impurity(ham_r: np.ndarray, rvec: np.ndarray, cell: list, imp_sites: np.ndarray, imp_V: float | np.ndarray,
                      fill: float, temps: list, gap_sym: int, delta0: float | list, kb: float = 1.0,
                      V_onsite: float | np.ndarray | None = None, V_bond: float | np.ndarray = 0.0,
                      bonds: list = ((1, 0, 0), (0, 1, 0)), gap_file: str | None = None, gap_max: float | None = None,
                      mu: float | None = None, eps: float = 1.0e-5, itemax: int = 200, ewin: float | None = None,
                      nw: int = 401, eta: float | None = None, kpath: tuple | None = None) -> dict:
    """
    @brief Superconducting state of a supercell with impurities.  At every temperature the BdG equations are solved
           (warm-started from the previous one); local quantities are evaluated at the lowest temperature.
    @param ham_r, rvec: host Wannier Hamiltonian (orthogonal basis) and R-vectors
    @param cell, imp_sites, imp_V: supercell, impurity sites and potential (impurity_supercell)
    @param      fill: electrons per site and spin
    @param     temps: temperatures k_B*T [eV]
    @param gap_sym, delta0: form factor and amplitude of the initial (or fixed) gap (sc_gap_on_mesh)
    @param        kb: Boltzmann constant, for the printed temperatures
    @param  V_onsite, V_bond, bonds: attraction (pairing_supercell); V_onsite None: fixed gap, not self-consistent
    @param  gap_file: Eliashberg gap (gap_from_eliashberg) instead of gap_sym/delta0
    @param   gap_max: amplitude of the gap_file gap on the Fermi surface [eV]
    @param        mu: fixed chemical potential; None: from fill
    @param eps, itemax: convergence (solve_bdg)
    @param ewin, nw, eta: energy window +-ewin, points and broadening of the spectra (None: 6 and 0.1 times the gap)
    @param     kpath: (k_sets, kmesh, bvec) of the unfolded spectral function, or None
    @return dict with the local gap, filling, LDOS, low-energy levels and the temperature sweep;
            also written to bdg_temp.dat, bdg_gap.dat, bdg_dos.dat, bdg_levels.dat and bdg_impurity.npz
    """
    Norb = ham_r.shape[1]
    imp_sites = np.asarray(imp_sites, dtype=np.int64)
    ham, rlist = _impurity.impurity_supercell(ham_r, rvec, cell, imp_sites, imp_V)
    Nsite, N = len(rlist), len(ham)
    print(f'BdG supercell {list(cell)}: {Nsite} sites, {len(imp_sites)} impurities, BdG matrix size {2*N} '
          f'(about {6*16*(2*N)**2/2**30:.1f} GB)', flush=True)
    if gap_file is None:
        klist, delta_k = _response.sc_gap_on_mesh(*cell, ham_r, [], rvec, gap_sym, delta0)
    else:
        klist = rlist/np.asarray(cell, dtype=np.float64)
        eig_k = _bands.get_eigs(klist, ham_r, [], rvec)[0]
        mu_k = mu if mu is not None else _bands.calc_mu_imp(eig_k.ravel(), Nsite, fill, min(temps))
        with np.load(f'{gap_file}.npz') as d:                          # the symmetry-free solver exports one slice
            extrapolate = d['gap'].shape[2] >= 4
        delta_k = _nmr.gap_from_eliashberg(klist, gap_file, extrapolate, eig=eig_k, mu=mu_k, gap_max=gap_max)
        if delta_k.shape[1] != Norb:
            raise ValueError(f"{gap_file}.npz has {delta_k.shape[1]} orbitals, the Hamiltonian {Norb}")
    seed = gap_supercell(klist, delta_k, cell)
    seed[np.abs(seed) < 1.0e-12*np.abs(seed).max()] = 0.0
    if np.abs(seed.imag).max() < 1.0e-10*np.abs(seed).max():
        seed = seed.real+0j
    Vmat = None
    if V_onsite is not None:
        Vmat = pairing_supercell(Norb, cell, V_onsite, V_bond, bonds)
        seed = np.where(Vmat != 0.0, seed, 0.0)
    scale = np.abs(seed).max()
    print('gap: ' + ('fixed' if Vmat is None else 'self-consistent'), flush=True)
    fix_mu = mu is not None
    temps = np.sort(np.atleast_1d(np.asarray(temps, dtype=np.float64)))
    if mu is None:
        mu = _bands.calc_mu_imp(np.linalg.eigvalsh(ham), Nsite, fill, temps[0])

    delta, res, sweep = seed, {}, []
    allbonds = [(0, 0, 0)]+[tuple(int(x) for x in R) for R in bonds]
    for t in temps:
        print(f'T = {t/kb:.4f} K', flush=True)
        sol = solve_bdg(ham, delta, t, fill, Norb, mu, Vmat, fix_mu, eps, itemax, scale)
        mu = sol['mu']
        order, bond_gap, n = (_site_table(sol['delta'], seed, sol, t, Norb, rlist, allbonds) if scale > 0.0
                              else (np.zeros(Nsite, complex), np.zeros((Nsite, len(allbonds)), complex), np.zeros(Nsite)))
        gmax = np.abs(sol['delta']).max()
        sweep.append((t, np.abs(order).mean(), np.abs(order).min(), gmax, mu, sol['fill'], sol['converged']))
        print(f'  mean gap {sweep[-1][1]*1e3:.4f} meV, smallest {sweep[-1][2]*1e3:.4f} meV, mu = {mu:.6f} eV', flush=True)
        if not res:
            res = {'order': order, 'bond_gap': bond_gap, 'filling': n, 'eig': sol['eig'], 'uni': sol['uni'],
                   'delta': sol['delta'], 'mu': mu, 'temp': t}
        if Vmat is not None and gmax == 0.0:
            print('  normal state: higher temperatures skipped' if t < temps[-1] else '  normal state', flush=True)
            break
        if Vmat is not None:
            delta = sol['delta']
    sweep = np.array(sweep, dtype=np.float64)
    normal = sweep[:, 3] == 0.0
    if Vmat is not None and normal[-1] and len(sweep) > 1:
        print(f'Tc between {sweep[-2, 0]/kb:.4f} and {sweep[-1, 0]/kb:.4f} K', flush=True)

    gap = np.abs(res['order']).max() or scale
    ewin = 6.0*gap if ewin is None else ewin
    eta = 0.1*gap if eta is None else eta
    if ewin <= 0.0 or eta <= 0.0:
        raise ValueError('the gap is zero: set the energy window and the broadening explicitly')
    wlist = np.linspace(-ewin, ewin, nw)
    eig, uni = res.pop('eig'), res.pop('uni')
    ldos = bdg_ldos(eig, uni, Norb, wlist, eta)
    # quasiparticle levels E > 0 (E < 0 are their mirror images): impurity states are localized, small |E|
    low = np.argsort(np.where(eig >= 0.0, eig, np.inf))[:20]
    weight = (np.abs(uni[:N, low])**2+np.abs(uni[N:, low])**2).reshape(Nsite, Norb, -1).sum(axis=1)
    levels = np.stack([eig[low], 1.0/np.sum(weight**2, axis=0), weight[imp_sites].sum(axis=0)], axis=1)
    print('lowest quasiparticle levels: E [meV], participation number [sites], weight on the impurity sites', flush=True)
    for e, p, wi in levels[:6]:
        print(f'  {e*1e3:12.5f} {p:9.2f} {wi:8.4f}', flush=True)
    res.update(cell=np.asarray(cell), rlist=rlist, imp_sites=imp_sites, wlist=wlist, ldos=ldos, eta=eta, sweep=sweep,
               levels=levels, bonds=np.array(allbonds), Norb=Norb, Nsite=Nsite, Nimp=len(imp_sites))
    if kpath is not None:
        kpts, res['spa_length'], res['xticks'] = _lattice.mk_klist(*kpath)
        res['Akw'] = _impurity.unfolded_spectrum(eig, uni[:N], rlist, Norb, kpts, wlist, 0.0, eta)
    _write_bdg(res, kb)
    return res


def _write_bdg(res: dict, kb: float) -> None:
    pos = np.rint(res['rlist']).astype(np.int64)
    is_imp = np.isin(np.arange(res['Nsite']), res['imp_sites']).astype(int)
    i0 = int(np.abs(res['wlist']).argmin())
    site_dos = res['ldos'].sum(axis=1)
    try:
        np.savetxt('bdg_temp.dat', np.column_stack([res['sweep'][:, 0]/kb, res['sweep'][:, 1:]]),
                   fmt=['%12.5f']+['%14.6e']*3+['%12.6f']*2+['%3d'],
                   header='T[K]  mean gap[eV]  smallest gap  max|Delta_ij|  mu[eV]  fill  converged')
        bonds = '  '.join(f'Re,Im Delta(R={tuple(int(x) for x in R)})' for R in res['bonds'])
        bg = np.stack([res['bond_gap'].real, res['bond_gap'].imag], axis=2).reshape(res['Nsite'], -1)
        np.savetxt('bdg_gap.dat', np.column_stack([pos, is_imp, res['order'].real, res['order'].imag, res['filling'],
                                                   site_dos[:, i0], bg]),
                   fmt=['%4d']*3+['%2d']+['%14.6e']*2+['%10.6f']+['%14.6e']*(1+bg.shape[1]),
                   header=f'T = {res["temp"]/kb:.5f} K; x y z impurity  Re,Im gap[eV]  filling  LDOS(E=0)[1/eV]  {bonds}')
        np.savetxt('bdg_dos.dat', np.column_stack([res['wlist'], site_dos.mean(axis=0)] +
                                                  ([site_dos[res['imp_sites']].mean(axis=0)] if res['Nimp'] else [])),
                   fmt='%14.6e', header='E[eV]  DOS per site and spin [1/eV]  LDOS averaged over the impurity sites')
        np.savetxt('bdg_levels.dat', res['levels'], fmt='%14.6e',
                   header='E[eV]  participation number[sites]  weight on the impurity sites')
        np.savez('bdg_impurity.npz', **res)
    except OSError as e:
        print(f'Error: Failed to write the BdG output: {e}', flush=True)
