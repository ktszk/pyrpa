#!/usr/bin/env python
# -*- coding:utf-8 -*-
"""
Higher-level calculation routines: FLEX, Eliashberg, susceptibility spectra, carrier analysis.
"""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import scipy.linalg as sclin
import libs.flibs as flibs
import libs.plibs._bands as _bands
import libs.plibs._freq_grid as _freq_grid
import libs.plibs._eilenberger as _eilenberger
import libs.plibs._lattice as _lattice
import libs.plibs._maxent as _maxent
import libs.plibs._response as _response
import libs.plibs._wannier_io as _wannier_io

# Public API of this submodule; keeps `from ._x import *` in __init__.py from
# re-exporting numpy, scipy, ctypes and the sibling packages imported above.
__all__ = [
    'regrid_sigma_bin', 'calc_path_spectrum', 'hall_coefficient', 'hall_carrier_density', 'fs_carrier_density',
    'report_band_filling', 'get_mu', 'gap_extrapolate_w0', 'output_gap_function', 'calc_flex', 'calc_flex_soc',
    'calc_lin_eliashberg_eq', 'calc_lin_eliash_soc', 'calc_eliashberg_eq', 'spectrum_on_path', 'output_Fk',
    'calc_cpa_Akw', 'calc_cpa'
]


def _prepare_kspace_state(Nx: int, Ny: int, Nz: int, ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray,
                          need_ham: bool = False) -> dict:
    klist, kmap, invk = flibs.gen_irr_k_TRS(Nx, Ny, Nz)
    eig, uni = _bands.get_eigs(klist, ham_r, S_r, rvec)
    state = {
        'klist': klist,
        'kmap': kmap,
        'invk': invk,
        'eig': eig,
        'uni': uni,
    }
    state['overlap_k'] = None
    if need_ham or len(S_r):
        ham_k, state['overlap_k'] = flibs.gen_ham_overlap(klist, ham_r, rvec, S_r)
        if need_ham:
            state['ham_k'] = ham_k
    return state


def _prepare_normal_interaction(olist: np.ndarray, site: np.ndarray, orb_dep: bool, U: float, J: float,
                                Umat: np.ndarray | None = None,
                                Jmat: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    if orb_dep:
        return flibs.gen_SCmatrix_orb(olist, site, Umat, Jmat)
    return flibs.gen_SCmatrix(olist, site, U, J)


def _prepare_soc_interaction(olist: np.ndarray, slist: np.ndarray, site: np.ndarray, invs: np.ndarray, orb_dep: bool,
                             U: float, J: float, Umat: np.ndarray | None = None,
                             Jmat: np.ndarray | None = None) -> np.ndarray:
    if orb_dep:
        return flibs.gen_Vmatrix_orb(olist, slist, site, invs, Umat, Jmat)
    return flibs.gen_Vmatrix(olist, slist, site, invs, U, J)


def _load_sigma_from_file(temp: float, Nw: int, mesh: tuple[int, int, int],
                          band_shape: tuple[int, int]) -> tuple | None:
    """Read Sigma for this mesh and band shape (Nk, Norb). Legacy files omit the mesh dimensions."""
    try:
        archive = np.load('self_en.npz')
    except FileNotFoundError:
        print("Error: 'self_en.npz' not found", flush=True)
        return None
    Nk, Norb = band_shape
    with archive as npz:
        if 'mesh' in npz and not np.array_equal(npz['mesh'], mesh):
            raise ValueError(f"self_en.npz has k-mesh {npz['mesh']}, expected {mesh}")
        sigmak = npz['arr_0']
        if sigmak.ndim != 4:
            raise ValueError(f"self_en.npz has invalid Sigma shape {sigmak.shape}, expected (Norb, Norb, Nw, Nk)")
        if 'iw' in npz:
            iw = npz['iw']
        else:
            temp_file = float(npz['temp']) if 'temp' in npz else temp
            iw = _freq_grid.uniform_fermion_frequencies(temp_file, sigmak.shape[2])
        if iw.shape != (Nw,) or not _on_active_grid(iw, temp, Nw):
            print(f"Error: 'self_en.npz' holds Sigma on another frequency grid than this run (Nw = {Nw})",
                  flush=True)
            return None
        expected = (Norb, Norb, Nw, Nk)
        if sigmak.shape != expected:
            raise ValueError(f"self_en.npz has Sigma shape {sigmak.shape}, expected {expected}")
        if 'mesh' not in npz:
            print("Legacy self_en.npz: Sigma shape matches, original k-mesh dimensions are unknown.", flush=True)
        mu_self = npz['arr_1']
    print("Import sigma from self_en.npz", flush=True)
    return sigmak, mu_self


def _on_active_grid(iw: np.ndarray, temp: float, Nw: int) -> bool:
    """True when the stored frequencies iw of a file are those of this run (Nw points of the active grid at temp)."""
    return len(iw) == Nw and np.allclose(iw, _freq_grid.fermion_frequencies(temp, Nw), rtol=1e-10)


def _save_sigma(sigmak: np.ndarray, mu_self: float, temp: float, mesh: tuple[int, int, int],
                fname: str = 'self_en') -> None:
    """Save Sigma with its k-mesh dimensions and frequencies."""
    np.savez(fname, sigmak, mu_self, mesh=mesh, iw=_freq_grid.fermion_frequencies(temp, sigmak.shape[2]), temp=temp)


def _save_gap(gap: np.ndarray, temp: float, mesh: tuple[int, int, int], soc: bool) -> None:
    """Keep the gap as the first .npy record for np.load and mmap readers.
    The second record travels with the gap, even if it is copied without gap_iw.npy.
    """
    iw = _freq_grid.fermion_frequencies(temp, gap.shape[2])
    metadata = np.array((mesh, soc, iw), dtype=[('mesh', 'i8', (3,)), ('soc', '?'), ('iw', 'f8', iw.shape)])
    with TemporaryDirectory(dir='.') as scratch:
        path = Path(scratch) / 'gap.npy'
        with path.open('wb') as f:
            np.save(f, gap)
            np.save(f, metadata)
        path.replace('gap.npy')
    np.save('gap_iw', iw)  # retained for standalone frequency readers


def _load_gap(temp: float, mesh: tuple[int, int, int], soc: bool, expected: tuple[int, ...]) -> np.ndarray | None:
    try:
        f = open('gap.npy', 'rb')
    except FileNotFoundError:
        print("Error: 'gap.npy' not found", flush=True)
        return None
    with f:
        gap = np.load(f)
        if gap.shape != expected:
            raise ValueError(f"gap.npy has gap shape {gap.shape}, expected {expected}")
        if f.peek(1):
            metadata = np.load(f)
            if not np.array_equal(metadata['mesh'], mesh) or bool(metadata['soc']) != soc:
                raise ValueError(f"gap.npy has k-mesh {metadata['mesh']} and SOC={bool(metadata['soc'])}, "
                                 f"expected {mesh} and SOC={soc}")
            iw = metadata['iw']
        else:
            print("Legacy gap.npy: shape matches, original k-mesh dimensions and SOC setting are unknown.", flush=True)
            try:
                iw = np.load('gap_iw.npy')
            except FileNotFoundError:
                iw = _freq_grid.uniform_fermion_frequencies(temp, expected[2])
    if iw.shape != (expected[2],) or not _on_active_grid(iw, temp, expected[2]):
        print("Error: 'gap.npy' was solved on another frequency grid than this run", flush=True)
        return None
    return gap


def _sigma_bin_flags(sw_out_self: bool, sw_in_self: bool, temp: float, Nw: int, Nk: int | None = None,
                     Norb: int | None = None) -> tuple[bool, bool]:
    """sw_out/sw_in of the Fortran FLEX drivers (sigma.bin), with the seed re-gridded and checked first.
    sigma.bin is a uniform-Matsubara file, so on the IR grid neither is used (self_en.npz is still written).
    Nk (irreducible k-points) and Norb, when given, are checked against the size of the stored Sigma."""
    if _freq_grid.active_freq_grid() is not None:
        if sw_in_self:
            print('Note: sw_in_self (sigma.bin seed) is for the uniform Matsubara grid; starting from Sigma = 0',
                  flush=True)
        return False, False
    if sw_in_self:
        _check_sigma_seed(temp, Nw, Nk, Norb)
    return sw_out_self, sw_in_self


def _check_sigma_seed(temp: float, Nw: int, Nk: int | None, Norb: int | None, path: str = 'sigma.bin') -> None:
    """Make the sw_in_self seed safe to hand to the Fortran reader: it must exist, be a sigma.bin
    (records mu, mu_OLD, Sigma[, footer]), and -- after the Nw re-grid -- hold Nk*Nw*Norb^2 values.
    A missing or mismatched seed used to end the process inside io_sigma (a Fortran read error).
    A file whose records cannot be walked (> 2 GiB records) is left to the Fortran-side check."""
    import os
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        raise FileNotFoundError(f"sw_in_self: no self-energy seed '{path}' (write one with a FLEX run "
                                "with sw_out_self=True, or set sw_in_self=False)")
    _auto_regrid_sigma_seed(temp, Nw, path)
    recs = _sigma_bin_records(path)
    if recs is None:
        return
    if len(recs) < 3 or recs[0][1] != 8 or recs[1][1] != 8:
        raise ValueError(f"sw_in_self: '{path}' is not a FLEX self-energy file (records mu, mu_OLD, Sigma)")
    if Nk is not None and Norb is not None and recs[2][1] != 16*Nk*Nw*Norb*Norb:
        raise ValueError(f"sw_in_self: '{path}' holds {recs[2][1]//16} values of Sigma, this run needs "
                         f"Nk*Nw*Norb^2 = {Nk}*{Nw}*{Norb}^2 = {Nk*Nw*Norb*Norb} (another k-mesh or model?)")


def _sigma_bin_records(path: str = 'sigma.bin') -> list | None:
    """(offset, length) of every sequential record of a sigma.bin, or None if the file is missing
    or its 4-byte record markers are inconsistent.  Walks the markers without loading the payload;
    records larger than 2 GiB (compiler subrecords) are not handled and yield None."""
    import os, struct
    recs = []
    try:
        fsize = os.path.getsize(path)
        with open(path, 'rb') as f:
            while f.tell() < fsize:
                head = f.read(4)
                if len(head) < 4:
                    return None
                n, = struct.unpack('=i', head)
                if n < 0 or f.tell() + n + 4 > fsize:
                    return None
                recs.append((f.tell(), n))
                f.seek(n, 1)
                tail = f.read(4)
                if len(tail) < 4 or struct.unpack('=i', tail)[0] != n:
                    return None
    except OSError:
        return None
    return recs


def _read_sigma_bin_meta(path: str = 'sigma.bin') -> tuple | None:
    """Metadata footer (temp, Nw, Norb, Nk) of a sigma.bin as a tuple, or None
    if the file is missing, malformed, or carries no footer (older io_sigma)."""
    import struct
    recs = _sigma_bin_records(path)
    if not recs or recs[-1][1] != 32:
        return None
    with open(path, 'rb') as f:
        f.seek(recs[-1][0])
        return struct.unpack('=4d', f.read(32))


def _auto_regrid_sigma_seed(temp: float, Nw: int, path: str = 'sigma.bin') -> None:
    """Bring the sigma.bin seed loaded via sw_in_self onto the current run's
    Matsubara mesh: if the metadata footer reports a different Nw, the file is
    re-gridded in place with regrid_sigma_bin before the Fortran side reads it.
    w_scale=temp_old/temp reproduces the frequency compression of the raw
    equal-Nw reuse, so T-annealing behaves the same whether or not Nw changed.
    Footer-less files (older io_sigma) are left untouched, and a Norb/Nk
    mismatch is left to the Fortran-side mesh check (such a seed is unusable
    for the run either way)."""
    meta = _read_sigma_bin_meta(path)
    if meta is None:
        return
    temp_old, Nw_old = meta[0], int(round(meta[1]))
    if Nw_old == Nw:
        return
    print(f"sw_in_self: sigma.bin seed has Nw={Nw_old}, run uses Nw={Nw}: "
          f"re-gridding in place", flush=True)
    regrid_sigma_bin(temp_new=temp, Nw_new=Nw, w_scale=temp_old / temp, path=path)


def regrid_sigma_bin(temp_old: float = None, temp_new: float = None, Norb: int = None,
                     Nw_old: int = None, Nw_new: int = None, w_scale: float = None,
                     path: str = 'sigma.bin', out_path: str = None) -> tuple:
    """
    @brief Re-grid the FLEX self-energy seed sigma.bin from the Matsubara mesh at
    temp_old onto the mesh at temp_new (T-annealing helper for sw_in_self).

    Sigma(k, i w_n) is interpolated along the imaginary axis by a cubic spline
    after extending the data to negative frequencies with the conjugate
    symmetry Sigma_lm(-iw) = Sigma_ml(iw)^* (TRS), so the low-frequency end
    needs no extrapolation.  The outermost stored frequency is discarded
    beforehand: it carries the wrap-around artifact of the circular Sigma
    convolution (its Im part can even flip sign) and would poison both the
    spline end and the tail fit.  New points beyond the remaining cutoff are
    filled with the two-parameter tail Sigma ~ c0 + c1/(iw) fitted to the two
    outermost kept points.  Interpolated diagonal elements are clipped to
    Im Sigma_ll <= 0 (causality).

    w_scale: the stored Sigma is evaluated at w_scale * w_n(temp_new) instead
    of w_n(temp_new).  The default 1.0 gives the faithful Sigma(T_old) on the
    new mesh.  w_scale = temp_old/temp_new reproduces the frequency
    compression of the raw index-mapped reuse (same file, no regrid) on an
    ARBITRARY Nw_new: empirically this seeds near-critical cooling runs much
    better, because the compression inflates the low-frequency Sigma by
    T_old/T_new, mimicking the physical growth of Sigma upon cooling.

    mu and mu_OLD stored in the file are passed through unchanged.  The file
    layout matches io_sigma in fself.f90 (sequential unformatted, 4-byte
    record markers; records: mu, mu_OLD, sigmak(Nk,Nw,Norb,Norb) in Fortran
    order, plus a trailing metadata record (temp, Nw, Norb, Nk) written by
    recent io_sigma versions).  When the metadata footer is present temp_old,
    Norb and Nw_old are read from it and may be omitted; values passed
    explicitly are checked against the footer and a mismatch raises
    ValueError.  Files written by older versions (no footer) require all
    three explicitly.  The re-gridded file always carries a footer with the
    NEW mesh, so chained annealing steps need no manual bookkeeping.
    The SOC path (mkself_soc) writes the same layout, so its files work here
    too; only files from the retired element-wise SOC format are unreadable.
    Records larger than 2 GiB (compiler subrecords) are not handled.

    @param temp_old: temperature [eV] the file was written at
                     (default: from the metadata footer)
    @param temp_new: target temperature [eV] (required)
    @param     Norb: number of orbitals (default: from the metadata footer)
    @param   Nw_old: Matsubara count of the stored sigma
                     (default: from the metadata footer)
    @param   Nw_new: Matsubara count of the target mesh (default: Nw_old)
    @param  w_scale: evaluation-frequency factor (default 1.0 = faithful;
                     temp_old/temp_new = index-map-like compression, see above)
    @param     path: input file (default 'sigma.bin')
    @param out_path: output file (default: overwrite path)
    @return (Nk, Nw_new): shape information of the written sigma
    """
    import scipy.io as scio
    import scipy.interpolate as scinterp
    if temp_new is None:
        raise ValueError("temp_new is required")
    if w_scale is None:
        w_scale = 1.0
    with scio.FortranFile(path, 'r') as f:
        mu = f.read_record(np.float64)
        mu_old = f.read_record(np.float64)
        flat = f.read_record(np.complex128)
        try:
            meta = f.read_record(np.float64)
            if meta.size != 4:
                meta = None
        except Exception:
            meta = None
    if meta is not None:
        stored = {'temp_old': meta[0], 'Nw_old': int(round(meta[1])),
                  'Norb': int(round(meta[2]))}
        for name, given in (('temp_old', temp_old), ('Nw_old', Nw_old),
                            ('Norb', Norb)):
            if given is not None and not np.isclose(given, stored[name],
                                                    rtol=1e-8, atol=0.0):
                raise ValueError(f"{name}={given} contradicts the sigma.bin "
                                 f"metadata footer ({stored[name]})")
        temp_old, Nw_old, Norb = stored['temp_old'], stored['Nw_old'], stored['Norb']
    elif temp_old is None or Nw_old is None or Norb is None:
        raise ValueError("sigma.bin carries no metadata footer (written by an "
                         "older io_sigma): temp_old, Norb and Nw_old must be "
                         "given explicitly")
    if Nw_new is None:
        Nw_new = Nw_old
    Nk, rem = divmod(flat.size, Nw_old * Norb * Norb)
    if rem != 0:
        raise ValueError(f"sigma.bin size {flat.size} is not divisible by "
                         f"Nw_old*Norb^2 = {Nw_old * Norb * Norb}: wrong Norb/Nw_old?")
    if meta is not None and Nk != int(round(meta[3])):
        raise ValueError(f"inferred Nk={Nk} contradicts the metadata footer "
                         f"({int(round(meta[3]))})")
    sig = flat.reshape((Nk, Nw_old, Norb, Norb), order='F')
    # drop the outermost frequency (circular-convolution wrap-around artifact)
    sig = sig[:, :Nw_old - 1]
    w_old = (2.0 * np.arange(Nw_old - 1) + 1.0) * np.pi * temp_old
    w_new = w_scale * (2.0 * np.arange(Nw_new) + 1.0) * np.pi * temp_new
    # conjugate-symmetric extension to negative frequencies
    mirror = np.conj(np.swapaxes(sig, 2, 3))[:, ::-1, :, :]
    wext = np.concatenate([-w_old[::-1], w_old])
    ext = np.concatenate([mirror, sig], axis=1)
    out = scinterp.CubicSpline(wext, ext, axis=1, extrapolate=False)(w_new)
    beyond = w_new > w_old[-1]
    if beyond.any():
        # tail Sigma ~ c0 + c1/(iw), least-squares over an interior window:
        # the last ~10-20% of the stored frequencies carry the growing
        # wrap-around contamination of the circular convolution, so fitting
        # at the very edge produces wildly wrong coefficients
        nk = len(w_old)
        i0, i1 = int(0.55 * nk), max(int(0.85 * nk), int(0.55 * nk) + 4)
        basis = np.stack([np.ones(i1 - i0), 1.0 / (1j * w_old[i0:i1])], axis=1)
        rhs = sig[:, i0:i1].reshape(Nk, i1 - i0, Norb * Norb).transpose(1, 0, 2)
        coef, *_ = np.linalg.lstsq(basis, rhs.reshape(i1 - i0, -1), rcond=None)
        c0 = coef[0].reshape(Nk, Norb, Norb)
        c1 = coef[1].reshape(Nk, Norb, Norb)
        out[:, beyond, :, :] = (c0[:, None] +
                                c1[:, None] / (1j * w_new[beyond])[None, :, None, None])
    di = np.arange(Norb)
    imdiag = out[:, :, di, di].imag
    nbad = int((imdiag > 1e-12).sum())
    if nbad:
        print(f"regrid_sigma_bin: clipped {nbad} causality-violating "
              f"diagonal points (Im Sigma_ll > 0)", flush=True)
    out[:, :, di, di] = out[:, :, di, di].real + 1j * np.minimum(imdiag, 0.0)
    with scio.FortranFile(out_path or path, 'w') as f:
        f.write_record(mu)
        f.write_record(mu_old)
        f.write_record(np.ascontiguousarray(out.ravel(order='F')))
        f.write_record(np.array([temp_new, float(Nw_new), float(Norb), float(Nk)]))
    print(f"regrid_sigma_bin: sigma.bin re-gridded T={temp_old:.6f} -> {temp_new:.6f} eV, "
          f"Nw={Nw_old} -> {Nw_new} (Nk={Nk}, Norb={Norb})", flush=True)
    return Nk, Nw_new


def _prepare_green_state_normal(state: dict, olist: np.ndarray, interaction: tuple, mu: float, fill: float, temp: float,
                                Nw: int, Nx: int, Ny: int, Nz: int, sw_self: bool,
                                sw_from_file: bool = False, sw_out_self: bool = False, sw_in_self: bool = False,
                                eps: float = 1.0e-4, pp: float = 0.5, m_diis: int = 5, sw_rescale: bool = True,
                                sw_tail: bool = False, sigma_scale: float = 1.0) -> dict | None:
    Smat, Cmat = interaction
    if sw_self:
        if sw_from_file:
            loaded = _load_sigma_from_file(temp, Nw, (Nx, Ny, Nz), state['eig'].shape)
            if loaded is None:
                return None
            sigmak, mu_self = loaded
        else:
            sw_out, sw_in = _sigma_bin_flags(sw_out_self, sw_in_self, temp, Nw,
                                             len(state['klist']), state['eig'].shape[1])
            sigmak, mu_self = flibs.mkself(Smat, Cmat, state['kmap'], state['invk'], olist,
                                           state['ham_k'], state['eig'], state['uni'],
                                           mu, fill, temp, Nw, Nx, Ny, Nz, sw_out, sw_in,
                                           eps=eps, pp=pp, m_diis=m_diis, sw_rescale=sw_rescale,
                                           sw_tail=sw_tail, sigma_scale=sigma_scale, overlap=state['overlap_k'])
        print(f'chem. pot. with self= {mu_self:.4f} eV', flush=True)
        Gk = flibs.gen_green(sigmak, state['ham_k'], mu_self, temp, overlap=state['overlap_k'])
    else:
        sigmak = None
        mu_self = mu
        Gk = flibs.gen_Green0(state['eig'], state['uni'], mu, temp, Nw)
    return {'Gk': Gk, 'mu_self': mu_self, 'sigmak': sigmak}


def _prepare_green_state_soc(state: dict, olist: np.ndarray, slist: np.ndarray, invs: np.ndarray, interaction: tuple,
                             mu: float, fill: float, temp: float, Nw: int, Nx: int, Ny: int, Nz: int, sw_self: bool,
                             sw_from_file: bool = False, sw_out_self: bool = False, sw_in_self: bool = False,
                             eps: float = 1.0e-4, pp: float = 0.5, m_diis: int = 5, sw_rescale: bool = True,
                             sigma_scale: float = 1.0) -> dict | None:
    Vmat = interaction
    if sw_self:
        if sw_from_file:
            loaded = _load_sigma_from_file(temp, Nw, (Nx, Ny, Nz), state['eig'].shape)
            if loaded is None:
                return None
            sigmak, mu_self = loaded
        else:
            sw_out, sw_in = _sigma_bin_flags(sw_out_self, sw_in_self, temp, Nw,
                                             len(state['klist']), state['eig'].shape[1])
            sigmak, mu_self = flibs.mkself_soc(Vmat, state['kmap'], state['invk'], invs, olist, slist,
                                               state['ham_k'], state['eig'], state['uni'],
                                               mu, fill, temp, Nw, Nx, Ny, Nz, sw_out, sw_in,
                                               eps=eps, pp=pp, m_diis=m_diis, sw_rescale=sw_rescale,
                                               sigma_scale=sigma_scale, overlap=state['overlap_k'])
        print(f'chem. pot. with self= {mu_self:.4f} eV', flush=True)
        Gk = flibs.gen_green(sigmak, state['ham_k'], mu_self, temp, overlap=state['overlap_k'])
    else:
        sigmak = None
        mu_self = mu
        Gk = flibs.gen_Green0(state['eig'], state['uni'], mu, temp, Nw)
    return {'Gk': Gk, 'mu_self': mu_self, 'sigmak': sigmak}


def _get_chi0_normal(state: dict, Gk: np.ndarray, chiolist: np.ndarray, Smat: np.ndarray, Cmat: np.ndarray,
                     mu_self: float, temp: float, Nx: int, Ny: int, Nz: int, sw_tail: bool) -> tuple[np.ndarray, float]:
    """Irreducible chi0 on the irreducible q-grid; sw_tail=True uses the
    tail-corrected convolution (conv[G]-conv[G0]+analytic reference, needs the
    chemical potential mu_self of Gk)."""
    if sw_tail:
        return flibs.get_chi0_tail(Smat, Cmat, Gk, state['eig'], state['uni'], chiolist,
                                   state['kmap'], state['invk'], mu_self, temp, Nx, Ny, Nz)
    return flibs.get_chi0(Smat, Cmat, Gk, chiolist, state['kmap'], state['invk'], temp, Nx, Ny, Nz)


def calc_path_spectrum(kind: str, mu: float, temp: float, klist: np.ndarray, qlist: np.ndarray, chiolist: np.ndarray,
                       eig: np.ndarray, uni: np.ndarray, spa_length: np.ndarray, Nw: int, Emax: float, delta: float,
                       Smat: np.ndarray | None = None) -> tuple:
    """
    @brief Compute a susceptibility spectrum along a symmetry line and write it out.

    Thin driver over _response.chis_spectrum / phi_spectrum: it runs the solver,
    writes the trace to '@<kind@>.dat' as (path length, omega, Im chi) blocks
    separated by a blank line (gnuplot pm3d layout), and for 'chis' additionally
    writes the per-orbital decomposition to 'chis_@<i@>.dat'.  A failed write is
    reported and skipped, not raised, so a long run is never lost to a full disk.

    @param    kind: 'chis' (spin susceptibility) or 'phi' (pairing susceptibility)
    @param      mu: chemical potential [eV]
    @param    temp: temperature k_B*T [eV]
    @param   klist: k-points of the BZ sum in fractional coordinates [Nk, 3]
    @param   qlist: q-points along the symmetry line [Nq, 3]
    @param chiolist: orbital-pair basis of chi [Nchi, 2] int64
    @param     eig: eigenvalues on klist [Nk, Norb]
    @param     uni: eigenvectors on klist [Nk, Norb, Norb]
    @param spa_length: cumulative path length of each q-point [Nq], the x axis of the plot
    @param      Nw: number of real frequencies
    @param    Emax: upper end of the frequency window [eV]
    @param   delta: spectral broadening eta [eV]
    @param    Smat: static spin vertex [Nchi, Nchi]; required for kind='chis', unused for 'phi'
    @return (w, sp, spec): frequency mesh, path-length mesh and the spectrum, all [Nq, Nw]
    """
    if kind == 'chis':
        print("calculate spin susceptibility", flush=True)
        spec, spec_orb, wlist = _response.chis_spectrum(mu, temp, Smat, klist, qlist, chiolist, eig, uni, Nw, Emax,
                                                        delta)
        outname = 'chis.dat'
    elif kind == 'phi':
        print("calculate sc susceptibility", flush=True)
        spec, spec_orb, wlist = _response.phi_spectrum(mu, temp, klist, qlist, chiolist, eig, uni, Nw, Emax, delta)
        outname = 'phi.dat'
    else:
        raise ValueError(f"Unknown spectrum kind: {kind}")

    w, sp = np.meshgrid(wlist, spa_length)
    try:
        with open(outname, 'w') as f:
            for ww, ssp, spec_row in zip(w, sp, spec):
                for www, sssp, spec_val in zip(ww, ssp, spec_row):
                    f.write(f'{sssp:8.4f} {www:8.4f} {spec_val.imag:9.4f}\n')
                f.write('\n')
    except OSError as e:
        print(f"Error: Failed to write '{outname}': {e}", flush=True)

    if kind == 'chis':
        for i, spec_orb_row in enumerate(spec_orb.T):
            try:
                with open(f'chis_{i}.dat', 'w') as f:
                    for ww, ssp, spec_band in zip(w, sp, spec_orb_row.T):
                        for www, sssp, spec_val in zip(ww, ssp, spec_band):
                            f.write(f'{sssp:8.4f} {www:8.4f} {spec_val.imag:9.4f}\n')
                        f.write('\n')
            except OSError as e:
                print(f"Error: Failed to write 'chis_{i}.dat': {e}", flush=True)
                continue

    return w, sp, spec

# --------------------------------------------------------------------------- #
#  Weak-field (B-linear) Hall response
# --------------------------------------------------------------------------- #
#  The k-space kernels themselves live in fortran (fcond.f90):
#    flibs.calc_sigma_hall  -> S[Norb,3,3,3], the B-linear Hall kernel for all
#                              three field directions plus its absolute-value sum
#    flibs.calc_k0_band     -> K0[Norb,3,3], the per-band charge kernel
#  Only the 3x3 algebra that turns them into R_H stays here.


def hall_coefficient(K0: np.ndarray, Shall: np.ndarray, Vuc: float, wsum: float,
                     gsp: float) -> np.ndarray:
    """
    @brief Hall coefficient for the three field directions from the full
    conductivity and Hall-kernel tensors.

        rho^(1) = -sigma^-1 sigma^(1) sigma^-1
        R_H^(g) = rho^(1)_{ba}/B = -(wsum*Vuc/gsp) [K0^-1 S^(g) K0^-1]_{b,a}

    with (a,b,g) cyclic.  All unit prefactors cancel between sigma^(1) and the
    two factors of sigma^-1 except (wsum*Vuc/gsp), so tau (and tau_unit) drop
    out of R_H for a k-independent tau -- which is why this is expressed in the
    bare calc_Kn / calc_sigma_hall sums.

    @param     K0: Boltzmann charge kernel [3,3] from calc_Kn (proportional to sigma)
    @param  Shall: Hall kernel [3,3,3] from flibs.calc_sigma_hall (band summed,
                  or one band's slice for a per-sheet R_H)
    @param    Vuc: Unit cell volume in m^3
    @param   wsum: Sum of the k-point weights (Nk for a uniform mesh)
    @param    gsp: Spin degeneracy factor (2 without SOC, 1 with)
    @return    Rh: Hall coefficient [3] in m^3/C, index = field direction
    """
    pref = -(wsum*Vuc/gsp)
    scale = (max(np.trace(K0), 0.0)/3.)**3
    Rh = np.full(3, np.nan)
    full_ok = abs(sclin.det(K0)) > 1.0e-12*scale
    K0inv = sclin.inv(K0) if full_ok else None
    for g in range(3):
        a, b = (g+1) % 3, (g+2) % 3
        if full_ok:
            Rh[g] = pref*K0inv.dot(Shall[:, :, g]).dot(K0inv)[b, a]
            continue
        # sigma singular: a band with no dispersion along some axis (a strictly 2D
        # model has sigma_zz = 0) makes the full tensor non-invertible while R_H
        # for B along that axis is still perfectly well defined.  Fall back to the
        # 2x2 block in the plane the current actually flows in, which reproduces
        # the diagonal expression exactly when sigma has no coupling to g.
        idx = np.ix_([a, b], [a, b])
        K2 = K0[idx]
        if abs(sclin.det(K2)) > 1.0e-12*(max(np.trace(K2), 0.0)/2.)**2:
            K2inv = sclin.inv(K2)
            Rh[g] = pref*K2inv.dot(Shall[:, :, g][idx]).dot(K2inv)[1, 0]
    return Rh


def hall_carrier_density(Rh: np.ndarray, eC: float) -> tuple[np.ndarray, list]:
    """
    @brief Convert R_H into a POSITIVE carrier density plus the carrier sign.

    n_H = 1/(e|R_H|).  The single-band relations are R_H = -1/(n_e e) for
    electrons and R_H = +1/(n_h e) for holes, so the sign of R_H selects the
    carrier type and only |R_H| sets the magnitude.  (The old
    nh = -1/(R_H e) returned a NEGATIVE number for a hole-like band and
    labelled it a hole density.)

    Valid as a true carrier count only for a single closed sheet; for a
    multi-band / compensated metal n_H is the two-fluid combination
    (p mu_h^2 - n mu_e^2)/... , not n or p.  Compare against the Luttinger
    volume from fs_carrier_density before reading it as a density.

    @param  Rh: Hall coefficient [3] in m^3/C
    @param  eC: Elementary charge in C
    @return (n_H, kind): density [3] in cm^-3 and 'electron'/'hole' per direction
    """
    Rh = np.atleast_1d(np.asarray(Rh, dtype=np.float64))
    with np.errstate(divide='ignore'):
        n_H = 1.0/(np.abs(Rh)*eC)/1.0e6                 # m^-3 -> cm^-3
    kind = ['-' if not np.isfinite(r) else ('electron' if r < 0 else 'hole') for r in Rh]
    return n_H, kind


def _periodic_components(mask: np.ndarray) -> list:
    """
    @brief Connected components of a 3-D boolean k-space mask under PERIODIC
    boundaries, each tagged with its volume fraction and whether it spans the zone.

    Both properties are essential here.  The periodic merge matters because a
    pocket centred on Gamma is split across the array edges of the [0,1) mesh
    get_emesh uses, and would be counted as up to 8 separate pockets.  The span
    flag separates a CLOSED pocket, whose volume is a Luttinger carrier count,
    from the percolating background of a partly filled band (and from a genuinely
    open Fermi sheet, which has no carrier count at all).

    @param mask: occupied (or unoccupied) region on the [Nx,Ny,Nz] mesh
    @return list of (fraction, spans) per component, largest fraction first
    """
    import scipy.ndimage as ndimage
    lab, n = ndimage.label(mask)
    if n == 0:
        return []
    parent = list(range(n+1))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for ax in range(3):                                  # glue the opposite faces
        lo, hi = np.take(lab, 0, axis=ax), np.take(lab, -1, axis=ax)
        sel = (lo > 0) & (hi > 0)
        if not sel.any():
            continue
        # collapse the face to its DISTINCT label pairs first: a face carries N^2
        # cells but only a handful of pairs, and the union loop is python
        pairs = np.unique(np.stack([lo[sel].ravel(), hi[sel].ravel()], axis=1), axis=0)
        for u, v in pairs:
            ru, rv = find(int(u)), find(int(v))
            if ru != rv:
                parent[rv] = ru
    labels = np.array([find(i) for i in range(n+1)])[lab]
    nlab = n+1
    size = np.bincount(labels.ravel(), minlength=nlab)
    # "spans axis ax" <=> the component appears in EVERY layer along ax.  Counting
    # occupied layers with one bincount per layer is O(Nk) for the whole axis;
    # testing each component with its own full-array mask would be O(Ncomp*Nk)
    # and dominates the carrier analysis on a fine mesh.
    spans = np.zeros(nlab, dtype=bool)
    for ax in range(3):
        n_ax = labels.shape[ax]
        cnt = np.zeros(nlab, dtype=np.int64)
        for i in range(n_ax):
            cnt += np.bincount(np.take(labels, i, axis=ax).ravel(), minlength=nlab) > 0
        spans |= (cnt == n_ax)
    total = labels.size
    out = [(size[u]/total, bool(spans[u])) for u in range(1, nlab) if size[u] > 0]
    return sorted(out, key=lambda p: -p[0])


def fs_carrier_density(eig: np.ndarray, mu: float, Vuc: float, gsp: float = 2.0,
                       mesh: tuple | None = None) -> dict:
    """
    @brief Carrier density from the LUTTINGER VOLUME of every closed Fermi-surface
    pocket -- the quantity an experimental carrier density is actually compared to.

    Each band's occupied region (e@<mu) and unoccupied region (e@>=mu) are split
    into connected components under periodic boundary conditions.  A CLOSED
    occupied component is an electron pocket holding gsp*frac/Vuc carriers; a
    CLOSED unoccupied component is a hole pocket holding the same of the opposite
    sign.  The component that percolates through the zone is the filled/empty
    background of that band and carries nothing.

    Working per pocket rather than per band matters: bands are sorted by energy at
    each k, so one band index routinely carries an electron pocket in one part of
    the zone and a hole pocket in another (wherever two bands cross).  A single
    occupied fraction per band would assign that band one type and silently drop
    the other pocket.

    An OPEN sheet (both regions percolate) has no Luttinger volume and is reported
    as such rather than as a number.

    This is NOT what the Hall coefficient returns.  n_H = 1/(e|R_H|) coincides
    with it only for a single closed sheet; comparing the two is how a
    discrepancy with experiment gets attributed to compensation rather than to a
    misplaced mu.

    @param   eig: Eigenvalues [Nk,Norb] float64 (eV), on the uniform [0,1) mesh
    @param    mu: Chemical potential in eV
    @param   Vuc: Unit cell volume in m^3
    @param   gsp: Spin degeneracy factor (2 without SOC, 1 with)
    @param  mesh: (Nx,Ny,Nz).  Required for the pocket decomposition; if None the
                  routine falls back to one occupied-fraction per band and sets
                  'approx' True.
    @return dict with per-band arrays 'ne_band','nh_band' [cm^-3], 'npocket_e',
            'npocket_h', 'open_sheet', 'focc', 'kind', and totals 'n_e','n_h'
    """
    Norb = eig.shape[1]
    scale = gsp/(Vuc*1.0e6)                              # BZ fraction -> cm^-3
    focc = np.array([(eig[:, n] < mu).mean() for n in range(Norb)])
    ne_band = np.zeros(Norb)
    nh_band = np.zeros(Norb)
    npocket_e = np.zeros(Norb, dtype=int)
    npocket_h = np.zeros(Norb, dtype=int)
    open_sheet = np.zeros(Norb, dtype=bool)
    kind = []
    for n in range(Norb):
        if not eig[:, n].min() < mu < eig[:, n].max():
            kind.append('full' if focc[n] > 0.5 else 'empty')
            continue
        if mesh is None:                                 # crude single-pocket fallback
            if focc[n] <= 0.5:
                ne_band[n], npocket_e[n] = scale*focc[n], 1
            else:
                nh_band[n], npocket_h[n] = scale*(1.-focc[n]), 1
        else:
            band = eig[:, n].reshape(mesh)
            for frac, spans in _periodic_components(band < mu):
                if not spans:
                    ne_band[n] += scale*frac
                    npocket_e[n] += 1
            for frac, spans in _periodic_components(band >= mu):
                if not spans:
                    nh_band[n] += scale*frac
                    npocket_h[n] += 1
            open_sheet[n] = (npocket_e[n] == 0 and npocket_h[n] == 0)
        if open_sheet[n]:
            kind.append('open')
        elif npocket_e[n] and npocket_h[n]:
            kind.append('both')
        elif npocket_h[n]:
            kind.append('hole')
        else:
            kind.append('electron')
    return {'ne_band': ne_band, 'nh_band': nh_band, 'npocket_e': npocket_e,
            'npocket_h': npocket_h, 'open_sheet': open_sheet, 'focc': focc,
            'kind': np.array(kind), 'approx': mesh is None,
            'n_e': ne_band.sum(), 'n_h': nh_band.sum()}


def report_band_filling(kmesh: int, rvec: np.ndarray, ham_r: np.ndarray, S_r: np.ndarray, mu: float,
                        Arot: np.ndarray) -> None:
    """
    @brief Print, for each band, the fraction of the mesh lying above and below mu.

    The unoccupied fraction is the hole-like side of that band and the occupied
    fraction the electron-like side, so the pair says at a glance whether a sheet
    sits near the bottom or the top of its band.  The occupied fractions sum to
    the electron count per unit cell, which is the consistency check against `fill`.

    Both fractions ARE Luttinger volumes, normalized per unit cell per spin
    rather than per cm^3: a band with no Fermi surface reads 1 (one electron per
    cell) or 0, and a band with a pocket reads that pocket's V_occ/V_BZ on the
    corresponding side.  fs_carrier_density reports the same volumes multiplied
    by gsp/V_uc, so n*V_uc/gsp returns the fraction printed here exactly.  This
    normalization is the one that pairs with `fill`; the cm^-3 one is what an
    experimental carrier concentration is compared against.
    @param  kmesh: k-mesh (used for all three axes)
    @param   rvec: Real-space lattice vectors (Wannier R-vectors)
    @param  ham_r: Hamiltonian in real space
    @param    S_r: Real-space overlap blocks ([] for an orthogonal basis)
    @param     mu: Chemical potential in eV
    @param   Arot: Rotation matrix passed through to get_emesh
    """
    Nk, eig, kweight = _bands.get_emesh(kmesh, kmesh, kmesh, ham_r, S_r, rvec, Arot)
    if Nk <= 0:
        print("Error: Number of k-points (Nk) is non-positive", flush=True)
        return
    fill = 0.0
    for i, en in enumerate(eig.T - mu):
        num_hole = float(np.where(en > 0)[0].size) / Nk
        num_particle = float(np.where(en <= 0)[0].size) / Nk
        print(i+1, round(num_hole, 4), round(num_particle, 4), flush=True)
        fill += num_particle
    print(f'sum of electrons is {fill:.4f}', flush=True)


def get_mu(ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray, Arot: np.ndarray, temp: float, fill: float,
           kmesh: int = 40) -> float:
    """
    @brief Chemical potential of the normal state on a cubic kmesh^3 mesh.

    An axis along which the model has no hopping at all (every H(R), and S(R), with a
    non-zero component of R along it is exactly zero) is sampled with a single point: H(k)
    does not depend on that k component, so the result is identical and the cost drops by
    kmesh for a strictly 2D model.  The decision is taken from the hoppings, NOT from the
    calculation mesh: a 3D model studied on a kz=0 cut (Nz=1) still needs the kz sum for mu.

    Convenience wrapper around get_emesh + calc_mu for the callers that only need
    mu and have no use for the eigenvalues.  Returns None (after printing) rather
    than raising when temp or kmesh is non-positive, matching the other drivers
    in this module.

    @param   ham_r: hopping matrix H(R) [Nr, Norb, Norb] complex128
    @param     S_r: overlap matrix S(R) for a non-orthogonal (MLO) basis; [] if orthogonal
    @param    rvec: R-vectors [Nr, 3]
    @param    Arot: rotation matrix passed through to get_emesh (None = no rotation)
    @param    temp: temperature k_B*T [eV]
    @param    fill: band filling; mu solves sum f(eps-mu) = Nk*fill
    @param   kmesh: linear mesh size; the sum runs over kmesh^3 points
    @return mu: chemical potential [eV], or None when temp <= 0 or kmesh <= 0
    """
    if temp <= 0:
        print("Error: Temperature (temp) is non-positive", flush=True)
        return None
    if kmesh <= 0:
        print("Error: k-mesh size (kmesh) is non-positive", flush=True)
        return None
    print("calc chem. pot.", flush=True)
    print(f"band filling = {fill:.4f}", flush=True)
    mesh = [kmesh if _disperses(ham_r, S_r, rvec, ax) else 1 for ax in range(3)]
    Nk, eig, kweight = _bands.get_emesh(*mesh, ham_r, S_r, rvec, Arot)
    mu = _bands.calc_mu(eig, Nk, fill, temp)
    return mu


def _disperses(ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray, ax: int) -> bool:
    """True if any hopping (or overlap) connects cells displaced along axis ax, i.e. H(k)
    depends on k_ax; an exactly vanishing set means the model is strictly flat along ax."""
    sel = np.abs(np.asarray(rvec)[:, ax]) > 0
    if np.any(np.abs(np.asarray(ham_r)[sel]) > 0):
        return True
    return len(S_r) > 0 and bool(np.any(np.abs(np.asarray(S_r)[sel]) > 0))


def gap_extrapolate_w0(gap: np.ndarray, temp: float, n_points: int = 4,
                       order: int = 1, wn: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """
    @brief Extrapolate the gap function Delta(k,iw_n) to the w_n->0 limit along the
    imaginary axis, by a low-order polynomial fit in w_n^2 using the n_points lowest
    fermionic Matsubara points. w_n=(2n+1)*pi*temp is never exactly zero, so this
    limit is reached only by extrapolation, never by reading off a stored data point
    (in particular Delta(iw_0), the lowest point, differs from it by O((pi*temp)^2)).
    Delta(-iw_n)=Delta(iw_n)^* makes Delta(iw_n) even in w_n, so fitting in w_n^2
    (not w_n) removes the leading-order bias rather than just averaging noise.
    If Delta(z) is analytic in a neighborhood of z=0 (the generic case for a fully
    gapped or smoothly-nodal SC state), this imaginary-axis limit coincides with the
    real-axis retarded Delta(w=0).
    @param    gap: gap function [Norb, Norb, Nw, Nk] complex128 (Matsubara axis 3rd,
                  as produced by linearized_eliashberg/nonlinear_eliashberg)
    @param   temp: temperature in eV; sets w_n = (2n+1)*pi*temp
    @param n_points: number of lowest Matsubara points used in the fit (>= order+1)
    @param  order: polynomial order in w_n^2 (1: Delta0 + c*w_n^2, the leading-order
                  correction implied by the even-in-w_n symmetry above)
    @param     wn: the stored frequencies w_n [eV] of gap's 3rd axis (at least n_points); None =
                  the uniform (2n+1)*pi*temp.  On the IR grid: plibs.fermion_frequencies
    @return  gap0: extrapolated Delta(k,w_n->0) [Norb, Norb, Nk] complex128
    @return  bias: |gap0 - Delta(iw_0)| / max|gap0|, the O((pi*temp)^2) correction
                  that reading Delta(iw_0) directly misses, per component but
                  normalized by the PEAK gap [Norb, Norb, Nk] float64. Normalizing
                  by the global peak (not the per-point value) keeps near-nodal /
                  off-diagonal components where gap0~0 from blowing up the reported
                  maximum; bias.max() is then "largest correction as a fraction of
                  the peak gap". It still grows near Tc, where the whole gap shrinks
                  toward the scale of pi*temp, flagging where iw_0 is unreliable.
    """
    if n_points < order + 1:
        raise ValueError(f"n_points ({n_points}) must be >= order+1 ({order+1})")
    Norb1, Norb2, Nw, Nk = gap.shape
    if Nw < n_points:
        raise ValueError(f"gap has only {Nw} Matsubara points, need >= {n_points}")
    wn = _freq_grid.uniform_fermion_frequencies(temp, n_points) if wn is None else np.asarray(wn, dtype=np.float64)
    wn2 = wn[:n_points]**2                                                # [n_points]
    data = np.transpose(gap[:, :, :n_points, :], (2, 0, 1, 3)).reshape(n_points, -1)  # [n_points, Norb^2*Nk]
    A = np.vander(wn2, order+1, increasing=True)                       # [n_points, order+1]
    coeffs, *_ = np.linalg.lstsq(A, data, rcond=None)                  # [order+1, Norb^2*Nk]
    gap0 = coeffs[0].reshape(Norb1, Norb2, Nk)
    iw0 = gap[:, :, 0, :]
    gap_scale = max(np.abs(gap0).max(), np.abs(iw0).max())
    if gap_scale == 0.0:
        bias = np.zeros((Norb1, Norb2, Nk), dtype=np.float64)
    else:
        bias = np.abs(gap0 - iw0) / gap_scale
    return gap0, bias


def output_gap_function(invk: np.ndarray, kmap: np.ndarray, gap: np.ndarray, uni: np.ndarray, plist: np.ndarray,
                        gap_sym: int, Nx: int, soc: bool = False, invs: np.ndarray | None = None,
                        slist: np.ndarray | None = None, sw_orb: bool = False, sw_extrapolate: bool = False,
                        temp: float | None = None, n_points: int = 4, order: int = 1,
                        iperm: np.ndarray | None = None) -> int:
    """
    @brief Convert the converged gap to the requested basis and write the kz=0 plane.

    Writes one file per orbital pair, 'gap_@<i@>@<j@>.dat', holding
    (kx index, ky index, Re Delta, Im Delta) for the kz = 0 slice, with a blank
    line after each kx row so gnuplot's pm3d reads it as a grid.  A failed write
    is reported and skipped rather than raised.

    Two conversions may happen first.  With sw_extrapolate the Matsubara axis is
    extrapolated to omega_n -> 0 (gap_extrapolate_w0), which removes the
    O((pi T)^2) bias of using the lowest slice alone; the maximum relative
    correction is printed.  With sw_orb=False the orbital-basis gap is rotated
    into the band basis, which needs the inversion operator (plist / iperm) to
    rebuild Delta(-k).

    @param    invk: index map k -> -k [Nkall, 3] int64
    @param    kmap: fractional index of every k-point [Nkall, 3] int64
    @param     gap: gap function [Norb, Norb, Nw, Nkall] complex128
    @param     uni: eigenvectors used for the band rotation [Nk, Norb, Norb]
    @param   plist: parity sign (+1/-1) per orbital [Norb] float64
    @param gap_sym: pairing symmetry index; its sign selects singlet/triplet
    @param      Nx: k-mesh size along x, used to break the output into rows
    @param     soc: True when the model carries spin-orbit coupling
    @param    invs: spin-flip index map [Norb] int64 (SOC only)
    @param   slist: spin label of each orbital [Norb] int64 (SOC only)
    @param  sw_orb: True keeps the orbital basis, False rotates to the band basis
    @param sw_extrapolate: extrapolate Delta(iw_n) -> Delta(0) before writing
    @param    temp: temperature k_B*T [eV], required when sw_extrapolate is True
    @param n_points: number of Matsubara slices used by the extrapolation fit
    @param   order: polynomial order of that fit
    @param   iperm: orbital permutation of the inversion operator (None = identity)
    @return 0
    """
    if sw_extrapolate:
        gap0, bias = gap_extrapolate_w0(gap, temp, n_points, order,
                                        wn=_freq_grid.fermion_frequencies(temp, gap.shape[2]))
        print(f'gap w_n->0 extrapolation: max relative correction over iw_0 = {bias.max():.4e}', flush=True)
        gap = gap0[:, :, None, :]  # restore a length-1 Matsubara axis; downstream code reads index 0
    if sw_orb:
        if soc:
            gapb = gap[:, :, 0, :]
        else:
            gapb = flibs.remap_gap(gap[:, :, :1, :], plist, invk, gap_sym, iperm=iperm)[:, :, 0, :]
    else:
        if soc:
            gapb = flibs.conv_delta_orb_to_band_soc(gap, uni, invk, invs, slist, gap_sym)
        else:
            gapb = flibs.conv_delta_orb_to_band(gap, uni, invk, plist, gap_sym, iperm=iperm)
    print('output gap function', flush=True)
    for iorb in range(len(gapb)):
        for jorb in range(len(gapb)):
            try:
                with open(f'gap_{iorb+1}{jorb+1}.dat', 'w') as f:
                    for i, km in enumerate(kmap):
                        if km[2] == 0:
                            f.write(f'{km[0]:3} {km[1]:3} '
                                    f'{gapb[iorb, jorb, i].real:15.8e} '
                                    f'{gapb[iorb, jorb, i].imag:15.8e}\n')
                            if km[0] == Nx - 1:
                                f.write('\n')
            except OSError as e:
                print(f"Error: Failed to write 'gap_{iorb+1}{jorb+1}.dat': {e}", flush=True)
                continue
    return 0


def calc_flex(Nx: int, Ny: int, Nz: int, Nw: int, ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray, mu: float,
              temp: float, olist: np.ndarray, site: np.ndarray, orb_dep: bool, U: float, J: float, fill: float,
              sw_out_self: bool, sw_in_self: bool, Umat: np.ndarray | None = None, Jmat: np.ndarray | None = None,
              eps: float = 1.0e-4, pp: float = 0.5, m_diis: int = 5, sw_rescale: bool = True, sw_tail: bool = False,
              sigma_scale: float = 1.0) -> None:
    """
    @brief Solve the FLEX self-energy loop (no SOC) and optionally export it.

    Builds the irreducible-mesh Green's function and the static Coulomb vertex
    (S/C matrices) from the same orbital-pair basis the response routines use,
    then hands both to the Fortran FLEX driver, which iterates Sigma and mu to
    self-consistency.  With sw_out_self the converged self-energy is written
    twice: 'self_en.npz' (mesh bound, for a restart on the same grid) and the
    mesh-independent Wannier form via output_self_wannier.

    @param Nx, Ny, Nz: k-mesh size
    @param      Nw: number of positive Matsubara frequencies
    @param   ham_r: hopping matrix H(R) [Nr, Norb, Norb] complex128
    @param     S_r: overlap matrix S(R); [] for an orthogonal basis
    @param    rvec: R-vectors [Nr, 3]
    @param      mu: starting chemical potential [eV]
    @param    temp: temperature k_B*T [eV]
    @param   olist: orbital-pair basis of chi [Nchi, 2] int64
    @param    site: site index of each orbital [Norb] int64
    @param orb_dep: True uses the orbital-dependent Umat/Jmat, False the scalar U/J
    @param    U, J: on-site Hubbard U and Hund J [eV] (U' = U - 2J is used internally)
    @param    fill: band filling that fixes mu each iteration
    @param sw_out_self: write the converged self-energy to disk
    @param sw_in_self: start from the stored self-energy instead of Sigma = 0
    @param Umat, Jmat: orbital-resolved U and J [Norb, Norb] (orb_dep only)
    @param     eps: convergence tolerance of the self-consistency loop
    @param      pp: linear mixing weight of the new self-energy
    @param  m_diis: DIIS subspace size (0 disables DIIS)
    @param sw_rescale: rescale the interaction to keep the Stoner factor below 1
    @param sw_tail: add the high-frequency tail correction to chi0
    @param sigma_scale: scale factor applied to a self-energy read from file
    @return None
    """
    state = _prepare_kspace_state(Nx, Ny, Nz, ham_r, S_r, rvec, need_ham=True)
    # FLEX uses the irreducible k-mesh Green's function together with the same orbital-pair
    # interaction basis used in the response routines above.
    Smat, Cmat = _prepare_normal_interaction(olist, site, orb_dep, U, J, Umat, Jmat)
    sw_out, sw_in = _sigma_bin_flags(sw_out_self, sw_in_self, temp, Nw,
                                     len(state['klist']), state['eig'].shape[1])
    sigmak, mu_self = flibs.mkself(Smat, Cmat, state['kmap'], state['invk'], olist, state['ham_k'], state['eig'],
                                   state['uni'], mu, fill, temp, Nw, Nx, Ny, Nz, sw_out, sw_in, eps=eps,
                                   pp=pp, m_diis=m_diis, sw_rescale=sw_rescale, sw_tail=sw_tail,
                                   sigma_scale=sigma_scale, overlap=state['overlap_k'])
    if sw_out_self:
        _save_sigma(sigmak, mu_self, temp, (Nx, Ny, Nz))
        _wannier_io.output_self_wannier(sigmak, mu_self, state['kmap'], state['invk'], Nx, Ny, Nz, Nw, temp)


def calc_flex_soc(Nx: int, Ny: int, Nz: int, Nw: int, ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray, mu: float,
                  temp: float, olist: np.ndarray, slist: np.ndarray, invs: np.ndarray, site: np.ndarray, orb_dep: bool,
                  U: float, J: float, fill: float, sw_out_self: bool, sw_in_self: bool, Umat: np.ndarray | None = None,
                  Jmat: np.ndarray | None = None, eps: float = 1.0e-4, pp: float = 0.5, m_diis: int = 5,
                  sw_rescale: bool = True, sigma_scale: float = 1.0) -> None:
    """
    @brief Solve the FLEX self-energy loop WITH spin-orbit coupling.

    Same loop as calc_flex, but the spin-resolved basis makes the spin and charge
    channels mix, so the separate S/C matrices are replaced by the single SOC
    vertex Vmat and the Fortran entry point is mkself_soc.  Output handling is
    identical to calc_flex.

    @param Nx, Ny, Nz: k-mesh size
    @param      Nw: number of positive Matsubara frequencies
    @param   ham_r: hopping matrix H(R) [Nr, Norb, Norb] complex128 (spin-resolved basis)
    @param     S_r: overlap matrix S(R); [] for an orthogonal basis
    @param    rvec: R-vectors [Nr, 3]
    @param      mu: starting chemical potential [eV]
    @param    temp: temperature k_B*T [eV]
    @param   olist: orbital-pair basis of chi [Nchi, 2] int64
    @param   slist: spin label of each orbital [Norb] int64
    @param    invs: spin-flip index map [Norb] int64
    @param    site: site index of each orbital [Norb] int64
    @param orb_dep: True uses the orbital-dependent Umat/Jmat, False the scalar U/J
    @param    U, J: on-site Hubbard U and Hund J [eV]
    @param    fill: band filling that fixes mu each iteration (total, not per spin)
    @param sw_out_self: write the converged self-energy to disk
    @param sw_in_self: start from the stored self-energy instead of Sigma = 0
    @param Umat, Jmat: orbital-resolved U and J [Norb, Norb] (orb_dep only)
    @param     eps: convergence tolerance of the self-consistency loop
    @param      pp: linear mixing weight of the new self-energy
    @param  m_diis: DIIS subspace size (0 disables DIIS)
    @param sw_rescale: rescale the interaction to keep the Stoner factor below 1
    @param sigma_scale: scale factor applied to a self-energy read from file
    @return None
    """
    state = _prepare_kspace_state(Nx, Ny, Nz, ham_r, S_r, rvec, need_ham=True)
    Vmat = _prepare_soc_interaction(olist, slist, site, invs, orb_dep, U, J, Umat, Jmat)
    sw_out, sw_in = _sigma_bin_flags(sw_out_self, sw_in_self, temp, Nw,
                                     len(state['klist']), state['eig'].shape[1])
    sigmak, mu_self = flibs.mkself_soc(Vmat, state['kmap'], state['invk'], invs, olist, slist, state['ham_k'],
                                       state['eig'], state['uni'], mu, fill, temp, Nw, Nx, Ny, Nz, sw_out,
                                       sw_in, eps=eps, pp=pp, m_diis=m_diis, sw_rescale=sw_rescale,
                                       sigma_scale=sigma_scale, overlap=state['overlap_k'])
    if sw_out_self:
        _save_sigma(sigmak, mu_self, temp, (Nx, Ny, Nz))
        _wannier_io.output_self_wannier(sigmak, mu_self, state['kmap'], state['invk'], Nx, Ny, Nz, Nw, temp,
                                        invs=invs, slist=slist)


def calc_lin_eliashberg_eq(Nx: int, Ny: int, Nz: int, Nw: int, ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray,
                           chiolist: np.ndarray, site: np.ndarray, plist: np.ndarray, mu: float, temp: float,
                           gap_sym: int, sw_self: bool, orb_dep: bool, U: float, J: float, fill: float,
                           sw_from_file: bool, sw_out_self: bool, sw_in_self: bool, Umat: np.ndarray | None = None,
                           Jmat: np.ndarray | None = None, eps: float = 1.0e-4, pp: float = 0.5, m_diis: int = 5,
                           sw_rescale: bool = True, sw_tail: bool = False, sigma_scale: float = 1.0,
                           sw_gap_extrapolate: bool = False, iperm: np.ndarray | None = None,
                           gap_extrap_points: int = 4, gap_extrap_order: int = 1,
                           epa_pair_file: str | None = None, epa_pair_scale: float = 1.0,
                           c4_parity: int = 0, avec: np.ndarray | None = None,
                           branch_op: str = 'c4') -> None:
    """
    @brief Solve the linearized Eliashberg equation (no SOC) and report lambda.

    Runs the whole chain: k-space state -> Coulomb vertex -> Green's function
    (optionally through the FLEX self-energy when sw_self) -> chi0 -> chi_s/chi_c
    -> pairing kernel -> leading eigenvalue.  lambda_eliash = 1 marks Tc, so the
    printed value at a given temperature says how far the model is from ordering;
    the Stoner factor printed alongside it warns how close chi_s is to diverging.

    Side effects: 'chis.dat' and 'chic.dat' receive the kz=0 plane of the leading
    eigenvalue of chi_s and chi_c; the gap is written by output_gap_function, and
    with sw_out_self also as 'gap.npy' plus the mesh-independent Wannier form.
    Returns early (without writing) when the self-energy could not be prepared.

    @param Nx, Ny, Nz: k-mesh size
    @param      Nw: number of positive Matsubara frequencies
    @param   ham_r: hopping matrix H(R) [Nr, Norb, Norb] complex128
    @param     S_r: overlap matrix S(R); [] for an orthogonal basis
    @param    rvec: R-vectors [Nr, 3]
    @param chiolist: orbital-pair basis of chi [Nchi, 2] int64
    @param    site: site index of each orbital [Norb] int64
    @param   plist: parity sign (+1/-1) per orbital [Norb] float64
    @param      mu: chemical potential [eV]
    @param    temp: temperature k_B*T [eV]
    @param gap_sym: symmetry index of the initial gap; its sign selects singlet/triplet
    @param sw_self: True solves FLEX first, False uses the bare Green's function
    @param orb_dep: True uses the orbital-dependent Umat/Jmat, False the scalar U/J
    @param    U, J: on-site Hubbard U and Hund J [eV]
    @param    fill: band filling
    @param sw_from_file: read the self-energy from disk instead of solving FLEX
    @param sw_out_self: write the self-energy and the gap to disk
    @param sw_in_self: seed the FLEX loop from the stored self-energy
    @param Umat, Jmat: orbital-resolved U and J [Norb, Norb] (orb_dep only)
    @param eps, pp, m_diis, sw_rescale, sw_tail, sigma_scale: FLEX loop controls, see calc_flex
    @param sw_gap_extrapolate: extrapolate Delta(iw_n) -> Delta(0) before output
    @param   iperm: orbital permutation of the inversion operator (None = identity)
    @param gap_extrap_points: number of Matsubara slices used by that extrapolation
    @param gap_extrap_order: polynomial order of that fit
    @param epa_pair_file: epa.x (job='egrid') output; adds the phonon-mediated attraction built from it
                          (plibs.epa_pairing_vertex) to the spin/charge-fluctuation pairing.  None: off
    @param epa_pair_scale: factor on that phonon coupling
    @param c4_parity: 0 = largest eigenvalue (default); +1 / -1 = largest eigenvalue whose Tr Delta(k,iw_0)
                     is even / odd under C4 about z (flibs.linearized_eliashberg).  Needs avec and a
                     C4-invariant k-mesh (Nx = Ny = Nz in a body-centred cell)
    @param      avec: primitive translation vectors as rows (only with c4_parity)
    @param branch_op: symmetry operation of that branch test: 'c4' (default) or 'mx' (mirror k_x -> -k_x;
                     odd = B2g/A2g, even = A1g/B1g, see plibs.c4_kmap).  The Fortran log still says
                     "C4"; with 'mx' the C4 character of the result is printed afterwards
    @return None
    """
    state = _prepare_kspace_state(Nx, Ny, Nz, ham_r, S_r, rvec, need_ham=sw_self)
    Smat, Cmat = _prepare_normal_interaction(chiolist, site, orb_dep, U, J, Umat, Jmat)
    green_state = _prepare_green_state_normal(state, chiolist, (Smat, Cmat), mu, fill, temp, Nw,
                                              Nx, Ny, Nz, sw_self, sw_from_file, sw_out_self,
                                              sw_in_self, eps, pp, m_diis, sw_rescale, sw_tail,
                                              sigma_scale)
    if green_state is None:
        return
    Gk = green_state['Gk']
    init_delta = _response.get_initial_gap(state['klist'], len(state['eig'].T), gap_sym)
    sw_eig = True  # True: leading eigenvalue (most-unstable mode); False: trace
    chi, stoner = _get_chi0_normal(state, Gk, chiolist, Smat, Cmat, green_state['mu_self'],
                                   temp, Nx, Ny, Nz, sw_tail)
    chis, chic = flibs.get_chis_chic(chi, Smat, Cmat)
    chisq = flibs.get_eig_or_tr_chi(chis, state['invk'], sw_eig)
    chicq = flibs.get_eig_or_tr_chi(chic, state['invk'], sw_eig)
    try:
        with open('chis.dat', 'w') as f, open('chic.dat', 'w') as f2:
            for i, k in enumerate(state['kmap']):
                if k[2] == 0.0:
                    f.write(f'{k[0]:6.4f} {k[1]:6.4f} {chisq[i].real:11.4e}\n')
                    f2.write(f'{k[0]:6.4f} {k[1]:6.4f} {chicq[i].real:11.4e}\n')
    except OSError as e:
        print(f"Error: Failed to write 'chis.dat' or 'chic.dat': {e}", flush=True)
    vph = None
    if epa_pair_file:
        import libs.plibs._phonon_pairing as _phonon_pairing   # deferred: _phonon_pairing imports _bands
        vph, _ = _phonon_pairing.epa_pairing_vertex(epa_pair_file, ham_r, S_r, rvec, Nx, Ny, Nz, chiolist, site,
                                                    green_state['mu_self'], temp, Nw, gap_sym, epa_pair_scale)
    c4_map = None
    if c4_parity:   # pick the C4-even (A1g) / odd (B1g,B2g) branch, see flibs.linearized_eliashberg
        if avec is None:
            raise ValueError('c4_parity needs avec (the lattice vectors) to rotate the k-mesh')
        c4_map = _lattice.c4_kmap(state['kmap'], Nx, Ny, Nz, avec, op=branch_op)
        if branch_op != 'c4':
            print(f'  branch test uses the {branch_op} map: "C4" in the solver log below means {branch_op}',
                  flush=True)
    gap, lambda_eliash = flibs.linearized_eliashberg(chi, Gk, state['uni'], init_delta, Smat, Cmat, chiolist, plist,
                                                     state['kmap'], state['invk'], Nx, Ny, Nz, temp, gap_sym,
                                                     iperm=iperm, vph=vph, overlap=state['overlap_k'],
                                                     c4_map=c4_map, c4_parity=c4_parity)
    if c4_parity and branch_op != 'c4':   # C4 character too: tells B2g (C4 odd) from A2g (C4 even)
        t = np.einsum('aak->k', gap[:, :, 0, :])[state['invk'][:, 0] - 1]   # Tr Delta(k, iw_0), full mesh
        if gap_sym < 0:
            t[state['invk'][:, 1] == 1] *= -1  # triplet trace at the inverted representative
        for o in ('c4', branch_op):
            m = _lattice.c4_kmap(state['kmap'], Nx, Ny, Nz, avec, op=o)
            ev, od = np.sum(np.abs(t + t[m])**2), np.sum(np.abs(t - t[m])**2)
            print(f'  {o} even/odd weight of Tr Delta(k,iw_0): {ev/max(ev+od, 1e-300):.6f} '
                  f'{od/max(ev+od, 1e-300):.6f}', flush=True)
    print(f'Stoner factor = {stoner:.6f}, lambda_eliash = {lambda_eliash:.6f}', flush=True)
    if sw_out_self:
        if sw_self and not sw_from_file:
            _save_sigma(green_state['sigmak'], green_state['mu_self'], temp, (Nx, Ny, Nz))
        _save_gap(gap, temp, (Nx, Ny, Nz), soc=False)
        _wannier_io.output_gap_wannier(gap, state['kmap'], state['invk'], Nx, Ny, Nz, Nw, temp,
                                       plist=plist, gap_sym=gap_sym, iperm=iperm)
    output_gap_function(state['invk'], state['kmap'], gap, state['uni'], plist, gap_sym, Nx, iperm=iperm,
                        sw_extrapolate=sw_gap_extrapolate, temp=temp,
                        n_points=gap_extrap_points, order=gap_extrap_order)


def calc_lin_eliash_soc(Nx: int, Ny: int, Nz: int, Nw: int, ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray,
                        mu: float, temp: float, chiolist: np.ndarray, slist: np.ndarray, plist: np.ndarray,
                        invs: np.ndarray, site: np.ndarray, orb_dep: bool, U: float, J: float, fill: float,
                        gap_sym: int, sw_self: bool, sw_from_file: bool, sw_out_self: bool, sw_in_self: bool,
                        Umat: np.ndarray | None = None, Jmat: np.ndarray | None = None, eps: float = 1.0e-4,
                        pp: float = 0.5, m_diis: int = 5, sw_rescale: bool = True, sigma_scale: float = 1.0,
                        sw_gap_extrapolate: bool = False, gap_extrap_points: int = 4,
                        gap_extrap_order: int = 1) -> None:
    """
    @brief Solve the linearized Eliashberg equation WITH spin-orbit coupling.

    Same chain as calc_lin_eliashberg_eq, but in the spin-resolved basis: one SOC
    vertex Vmat replaces the S/C pair, and chi0 comes back with the sign tables
    (sgnsig, sgnsig2) and the inverse orbital map invschi that the SOC pairing
    kernel needs.  Because spin is no longer a good quantum number, chi_s splits
    into a longitudinal (chi_szz) and transverse (chi_spm = <S^-S^+>, chi_sxx, chi_syy)
    channels, written to 'chis.dat' as columns  kx ky chi_szz chi_spm chi_sxx chi_syy
    (chi_szz/xx/yy with S = sigma/2: all equal without SOC); 'chic.dat' holds the charge channel.  Returns early
    when the self-energy could not be prepared.

    lambda_eliash is reported exactly as in the non-SOC path: the Fortran driver
    prints 'lambda_elsh=' every iteration and 'eliash=' on convergence, and hands
    the converged value back through lambda_out, which is printed here.  The only
    remaining difference is that no Stoner factor accompanies it: the SOC chi0
    entry point does not return one, and the quantity is defined differently in
    the spin-resolved basis, so it is deliberately not reported here.

    @param Nx, Ny, Nz: k-mesh size
    @param      Nw: number of positive Matsubara frequencies
    @param   ham_r: hopping matrix H(R) [Nr, Norb, Norb] complex128 (spin-resolved basis)
    @param     S_r: overlap matrix S(R); [] for an orthogonal basis
    @param    rvec: R-vectors [Nr, 3]
    @param      mu: chemical potential [eV]
    @param    temp: temperature k_B*T [eV]
    @param chiolist: orbital-pair basis of chi [Nchi, 2] int64
    @param   slist: spin label of each orbital [Norb] int64
    @param   plist: parity sign (+1/-1) per orbital [Norb] float64
    @param    invs: spin-flip index map [Norb] int64
    @param    site: site index of each orbital [Norb] int64
    @param orb_dep: True uses the orbital-dependent Umat/Jmat, False the scalar U/J
    @param    U, J: on-site Hubbard U and Hund J [eV]
    @param    fill: band filling (total, not per spin)
    @param gap_sym: symmetry index of the initial gap
    @param sw_self: True solves FLEX first, False uses the bare Green's function
    @param sw_from_file: read the self-energy from disk instead of solving FLEX
    @param sw_out_self: write the self-energy and the gap to disk
    @param sw_in_self: seed the FLEX loop from the stored self-energy
    @param Umat, Jmat: orbital-resolved U and J [Norb, Norb] (orb_dep only)
    @param eps, pp, m_diis, sw_rescale, sigma_scale: FLEX loop controls, see calc_flex_soc
    @param sw_gap_extrapolate: extrapolate Delta(iw_n) -> Delta(0) before output
    @param gap_extrap_points: number of Matsubara slices used by that extrapolation
    @param gap_extrap_order: polynomial order of that fit
    @return None
    """
    state = _prepare_kspace_state(Nx, Ny, Nz, ham_r, S_r, rvec, need_ham=sw_self)
    Vmat = _prepare_soc_interaction(chiolist, slist, site, invs, orb_dep, U, J, Umat, Jmat)
    green_state = _prepare_green_state_soc(state, chiolist, slist, invs, Vmat, mu, fill, temp, Nw,
                                           Nx, Ny, Nz, sw_self, sw_from_file, sw_out_self,
                                           sw_in_self, eps, pp, m_diis, sw_rescale,
                                           sigma_scale)
    if green_state is None:
        return
    Gk = green_state['Gk']
    sw_eig = True  # True: leading eigenvalue (most-unstable mode); False: trace
    chi, sgnsig, sgnsig2, invschi = flibs.get_chi0_soc(Vmat, Gk, chiolist, slist, state['kmap'], state['invk'], invs,
                                                       temp, Nx, Ny, Nz)
    chic, chiszz, chispm, chisxx, chisyy = flibs.get_chis_chic_soc(chi, Vmat, chiolist, slist, invs)
    chiszzq = flibs.get_eig_or_tr_chi(chiszz, state['invk'], sw_eig)
    chispmq = flibs.get_eig_or_tr_chi(chispm, state['invk'], sw_eig)
    chisxxq = flibs.get_eig_or_tr_chi(chisxx, state['invk'], sw_eig)
    chisyyq = flibs.get_eig_or_tr_chi(chisyy, state['invk'], sw_eig)
    chicq = flibs.get_eig_or_tr_chi(chic, state['invk'], sw_eig)
    try:
        with open('chis.dat', 'w') as f, open('chic.dat', 'w') as f2:
            for i, k in enumerate(state['kmap']):
                if k[2] == 0.0:
                    f.write(f'{k[0]:6.4f} {k[1]:6.4f} {chiszzq[i].real:11.4e} {chispmq[i].real:11.4e} '
                            f'{chisxxq[i].real:11.4e} {chisyyq[i].real:11.4e}\n')
                    f2.write(f'{k[0]:6.4f} {k[1]:6.4f} {chicq[i].real:11.4e}\n')
    except OSError as e:
        print(f"Error: Failed to write 'chis.dat' or 'chic.dat': {e}", flush=True)
    init_delta = _response.get_initial_gap(state['klist'], len(slist), gap_sym)
    gap, lambda_eliash = flibs.linearized_eliashberg_soc(chi, Gk, state['uni'], init_delta, Vmat, sgnsig, sgnsig2,
                                                         plist, slist, chiolist, state['kmap'], state['invk'],
                                                         invs, invschi, Nx, Ny, Nz, temp, gap_sym,
                                                         overlap=state['overlap_k'])
    print(f'lambda_eliash = {lambda_eliash:.6f}', flush=True)
    if sw_out_self:
        if sw_self and not sw_from_file:
            _save_sigma(green_state['sigmak'], green_state['mu_self'], temp, (Nx, Ny, Nz))
        _save_gap(gap, temp, (Nx, Ny, Nz), soc=True)
        _wannier_io.output_gap_wannier(gap, state['kmap'], state['invk'], Nx, Ny, Nz, Nw, temp)
    output_gap_function(state['invk'], state['kmap'], gap, state['uni'], plist, gap_sym, Nx, True, invs, slist,
                        sw_extrapolate=sw_gap_extrapolate, temp=temp,
                        n_points=gap_extrap_points, order=gap_extrap_order)


def calc_eliashberg_eq(Nx: int, Ny: int, Nz: int, Nw: int, ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray,
                       chiolist: np.ndarray, site: np.ndarray, plist: np.ndarray, mu: float, temp: float, gap_sym: int,
                       sw_self: bool, orb_dep: bool, U: float, J: float, fill: float, sw_from_file: bool,
                       sw_out_self: bool, sw_in_self: bool, Umat: np.ndarray | None = None,
                       Jmat: np.ndarray | None = None, eps: float = 1.0e-4, pp: float = 0.5, m_diis: int = 5,
                       sw_rescale: bool = True, sw_check_only: bool = False, sw_tail: bool = False,
                       sigma_scale: float = 1.0, sw_gap_extrapolate: bool = False, gap_extrap_points: int = 4,
                       gap_extrap_order: int = 1, iperm: np.ndarray | None = None) -> None:
    """
    @brief Solve the nonlinear Eliashberg equation (no SOC), seeded by the linearized solution.

    The linearized problem is solved first, both as a cheap physical gate and as the
    source of a symmetry-correct initial gap.  The run stops before the expensive
    nonlinear loop when the Stoner factor >= 1 (SDW/CDW instability), when
    lambda_eliash < 1 (T >= Tc: no superconducting instability at this temperature),
    or when sw_check_only is set.  Otherwise only the SHAPE of the linearized
    eigenvector is kept: it is rescaled to the weak-coupling amplitude BCS_RATIO*temp
    and handed to flibs.nonlinear_eliashberg, which iterates the gap (and, with
    sw_self, the self-energy) to self-consistency.

    Side effects: the gap is written by output_gap_function, and with sw_out_self also
    as 'gap.npy' plus the mesh-independent Wannier form.  With sw_out_self and sw_self the
    self-energy of the converged SUPERCONDUCTING state (the normal part, updated together with
    the gap) is saved too, as 'self_en_sc.npz' (same layout as self_en.npz) and its Wannier
    form 'self_en_sc_wannier'.  The separate names keep the normal-state FLEX files
    (sigma.bin, self_en.npz), which seed restarts, untouched.  Returns early (without
    writing) when the self-energy could not be prepared.

    @param Nx, Ny, Nz: k-mesh size
    @param      Nw: number of positive Matsubara frequencies
    @param   ham_r: hopping matrix H(R) [Nr, Norb, Norb] complex128
    @param     S_r: overlap matrix S(R); [] for an orthogonal basis
    @param    rvec: R-vectors [Nr, 3]
    @param chiolist: orbital-pair basis of chi [Nchi, 2] int64
    @param    site: site index of each orbital [Norb] int64
    @param   plist: parity sign (+1/-1) per orbital [Norb] float64
    @param      mu: chemical potential [eV]
    @param    temp: temperature k_B*T [eV]
    @param gap_sym: symmetry index of the initial gap; its sign selects singlet/triplet
    @param sw_self: True includes the FLEX self-energy (also inside the nonlinear loop),
                    False uses the bare Green's function
    @param orb_dep: True uses the orbital-dependent Umat/Jmat, False the scalar U/J
    @param    U, J: on-site Hubbard U and Hund J [eV]
    @param    fill: band filling
    @param sw_from_file: read the self-energy from disk instead of solving FLEX
    @param sw_out_self: write the self-energy and the gap to disk
    @param sw_in_self: seed the FLEX loop from the stored self-energy
    @param Umat, Jmat: orbital-resolved U and J [Norb, Norb] (orb_dep only)
    @param eps, pp, m_diis, sw_rescale, sw_tail, sigma_scale: FLEX loop controls, see
                    calc_flex; eps and m_diis also control the nonlinear loop
    @param sw_check_only: If True, stop after the linearized Eliashberg solve (before the
                          nonlinear loop) and report the Stoner factor and lambda_eliash.
                          The calculation also stops early (regardless of this flag) when
                          the Stoner factor >= 1 (SDW/CDW instability) or lambda_eliash < 1
                          (T >= Tc; no superconducting instability at this temperature).
    @param sw_gap_extrapolate: extrapolate Delta(iw_n) -> Delta(0) before output
    @param gap_extrap_points: number of Matsubara slices used by that extrapolation
    @param gap_extrap_order: polynomial order of that fit
    @param   iperm: orbital permutation of the inversion operator (None = identity)
    """
    state = _prepare_kspace_state(Nx, Ny, Nz, ham_r, S_r, rvec, need_ham=True)
    Smat, Cmat = _prepare_normal_interaction(chiolist, site, orb_dep, U, J, Umat, Jmat)
    green_state = _prepare_green_state_normal(state, chiolist, (Smat, Cmat), mu, fill, temp, Nw,
                                              Nx, Ny, Nz, sw_self, sw_from_file, sw_out_self,
                                              sw_in_self, eps, pp, m_diis, sw_rescale, sw_tail,
                                              sigma_scale)
    if green_state is None:
        return
    Gk = green_state['Gk']
    mu_self = green_state['mu_self']
    delta_init_band = _response.get_initial_gap(state['klist'], len(state['eig'].T), gap_sym)
    # Use the linearized Eliashberg solution as a symmetry-correct initial gap (a plain orbital
    # projection, flibs.get_initial_delta, would also work as a seed).  Solving the linearized
    # problem first doubles as a cheap physical gate before the much more expensive nonlinear
    # loop: it filters out SDW/CDW instabilities and T >= Tc cases.
    chi, stoner = _get_chi0_normal(state, Gk, chiolist, Smat, Cmat, mu_self,
                                   temp, Nx, Ny, Nz, sw_tail)
    if stoner >= 1.0:
        print(f"Stoner factor = {stoner:.6f} >= 1: SDW/CDW instability, stopping before "
              f"nonlinear Eliashberg.", flush=True)
        return
    delta_init, lambda_eliash = flibs.linearized_eliashberg(chi, Gk, state['uni'], delta_init_band, Smat, Cmat,
                                                            chiolist, plist, state['kmap'], state['invk'], Nx, Ny,
                                                            Nz, temp, gap_sym, iperm=iperm, overlap=state['overlap_k'])
    print(f'Stoner factor = {stoner:.6f}, lambda_eliash = {lambda_eliash:.6f}', flush=True)
    if lambda_eliash < 1.0:
        print(f"lambda_eliash = {lambda_eliash:.6f} < 1: no superconducting instability "
              f"at this temperature (T >= Tc), stopping before nonlinear Eliashberg.", flush=True)
        return
    if sw_check_only:
        print("sw_check_only=True: stopping after linearized Eliashberg.", flush=True)
        return
    # BCS weak-coupling ratio: Δ₀ = 1.764 kB Tc; scale initial gap to this amplitude.
    target_gap = _eilenberger.BCS_RATIO * temp
    delta_max = np.abs(delta_init).max()
    if delta_max > 0.0:
        # Only the shape from the linearized eigenvector matters here; the nonlinear solver
        # converges more reliably if the starting amplitude is normalized to the target scale.
        delta_init *= target_gap / delta_max
    else:
        print("Warning: initial gap is zero; skip Tc-based scaling", flush=True)
    try:
        delta, sigmak = flibs.nonlinear_eliashberg(delta_init, Gk, state['ham_k'], Smat, Cmat, chiolist, plist,
                                                   state['kmap'], state['invk'], mu_self, temp, gap_sym, Nx, Ny, Nz,
                                                   sw_sigma=sw_self, sw_Vconst=True, eps=eps, m_diis=m_diis,
                                                   iperm=iperm, overlap=state['overlap_k'])
    except RuntimeError as e:   # diverged: no gap / Sigma to write
        print(f'Error: {e}', flush=True)
        return
    if sw_out_self:
        _save_gap(delta, temp, (Nx, Ny, Nz), soc=False)
        _wannier_io.output_gap_wannier(delta, state['kmap'], state['invk'], Nx, Ny, Nz, Nw, temp,
                                       plist=plist, gap_sym=gap_sym, iperm=iperm)
        if sw_self:   # without sw_self the loop keeps Sigma = 0 and there is nothing to save
            _save_sigma(sigmak, mu_self, temp, (Nx, Ny, Nz), fname='self_en_sc')
            _wannier_io.output_self_wannier(sigmak, mu_self, state['kmap'], state['invk'], Nx, Ny, Nz, Nw, temp,
                                            fname='self_en_sc_wannier')
    output_gap_function(state['invk'], state['kmap'], delta, state['uni'], plist, gap_sym, Nx, iperm=iperm,
                        sw_extrapolate=sw_gap_extrapolate, temp=temp,
                        n_points=gap_extrap_points, order=gap_extrap_order)


def _green_at(selfen: np.ndarray, hamk: np.ndarray, mu: float, wn: np.ndarray,
              overlap: np.ndarray | None = None) -> np.ndarray:
    """G(k, i w) = [(i w + mu) S(k) - H(k) - Sigma(k, i w)]^-1 at frequencies wn [Niw] (e.g. IR
    sampling points), in the layout of flibs.gen_green: selfen [Norb, Norb, Niw, Nk], hamk [Nk, Norb, Norb]."""
    Norb = hamk.shape[1]
    metric = np.eye(Norb)[None, :, :] if overlap is None else overlap
    z = (1j*np.asarray(wn)+mu)[:, None, None, None]*metric[None]                       # [Niw, Nk, Norb, Norb]
    G = np.linalg.inv(z-hamk[None]-np.transpose(selfen, (2, 3, 0, 1)))                  # [Niw, Nk, Norb, Norb]
    return np.ascontiguousarray(np.transpose(G, (2, 3, 0, 1)))


def _metric_green(Gk: np.ndarray, overlap: np.ndarray | None) -> np.ndarray:
    if overlap is None:
        return Gk
    return np.ascontiguousarray(np.einsum('kab,bcwk->acwk', overlap, Gk, optimize=True))


def spectrum_on_path(k_sets: list, kmesh: int, bvec: np.ndarray, mu: float, ham_r: np.ndarray,
                     S_r: np.ndarray, rvec: np.ndarray, Emin: float, Emax: float, delta: float, Nw: int,
                     temp: float, sw_self: bool = True, sw_maxent: bool = False,
                     maxent_noise: float = 1.0e-4) -> tuple | None:
    """
    @brief Spectral function A(k,w) = -Im Tr[S(k) G(k,w+i delta)] along a symmetry line.
           Bare bands by default; with sw_self the FLEX self-energy of self_en_wannier.npz is
           Fourier-interpolated onto the path and continued to the real axis (Pade, or MaxEnt
           with sw_maxent).
    @param  k_sets: symmetry points
    @param   kmesh: points per path segment
    @param    bvec: reciprocal lattice vectors as rows
    @param      mu: chemical potential [eV] (bare-band case)
    @param ham_r, S_r, rvec: Wannier Hamiltonian, overlap ([] if orthogonal) and R-vectors
    @param Emin, Emax, Nw: real-frequency window and number of points [eV]
    @param   delta: broadening [eV]
    @param    temp: current temperature [eV] (only compared with the FLEX one in the file)
    @return (spa_length, xticks, wlist, Akw): path coordinate [Nk], symmetry-point positions,
            energies [Nw] and A(k,w) [Nk, Nw]; None if the self-energy file is missing
    """
    klist, spa_length, xticks = _lattice.mk_klist(k_sets, kmesh, bvec)
    eig, uni = _bands.get_eigs(klist, ham_r, S_r, rvec)
    wlist = np.linspace(Emin, Emax, Nw)
    if sw_self:
        # Sigma is defined on the FLEX k-mesh, so evaluate it on the k-path by Fourier
        # interpolation of the Wannier-R self-energy written by output_self_wannier.
        try:
            npz = np.load('self_en_wannier.npz')
        except FileNotFoundError:
            print("Error: 'self_en_wannier.npz' not found (run FLEX with sw_out_self=True)", flush=True)
            return None
        sig_r, rvec_s, iw_grid = npz['sigma'], npz['rvec'], npz['iw']
        mu_self = float(npz['mu'])
        # Sigma is stored on the Matsubara mesh of the FLEX run, so G must be built at THAT
        # temperature (gen_green regenerates iw_n from it), not at the current temp
        temp_self = float(npz['temp'])
        print(f'chem. pot. with self = {mu_self:.4f} eV', flush=True)
        if not np.isclose(temp_self, temp):
            print(f'Note: self_en_wannier.npz was written at T={temp_self:.4e} eV; '
                  f'G(k,iw_n) is built at that T, not at the current {temp:.4e} eV', flush=True)
        # Sigma(k) = sum_R Sigma(R) e^{-2pi i k.R}; Sigma is not Hermitian, so gen_ham cannot be reused
        phase = np.exp(-2j*np.pi*klist.dot(rvec_s.T))                          # [Nks,Nr]
        selfen = np.ascontiguousarray(np.einsum('mnwr,kr->mnwk', sig_r, phase))  # [Norb,Norb,Niw,Nks]
        ham_k, overlap = flibs.gen_ham_overlap(klist, ham_r, rvec, S_r)
        Gk_mats = _metric_green(flibs.gen_green(selfen, ham_k, mu_self, temp_self, overlap=overlap), overlap)
        if sw_maxent:
            # MaxEnt (ana_cont): regularized fit rather than exact interpolation, so it
            # does not chase Matsubara noise into spurious real-axis poles over wide
            # Emin..Emax / k windows the way the Pade continued fraction below does.
            # Slower (~0.1-0.5s per k-point) but every point uses all available iw_grid.
            Gk = _maxent.maxent_trace_spectrum(Gk_mats, iw_grid, wlist, temp_self, noise_level=maxent_noise)
        elif 'sigma_ir' in npz.files:
            # IR run: Pade on the sampled Sigma itself, not on its uniform-grid evaluation (see
            # output_self_wannier); all sampling points (typically 15-30)
            iw_ir = npz['iw_ir']
            sel_ir = np.einsum('mnwr,kr->mnwk', npz['sigma_ir'], phase)
            G_ir = _metric_green(_green_at(sel_ir, ham_k, mu_self, iw_ir, overlap), overlap)
            Gk = -flibs.pade_with_trace(G_ir, 1j*iw_ir, wlist+1j*delta).imag
        else:
            Niw = min(40, len(iw_grid))  # Pade becomes unstable with too many Matsubara points
            # A(k,w) = -Im Tr G(k,w+i*delta)
            Gk = -flibs.pade_with_trace(Gk_mats[:, :, :Niw, :], 1j*iw_grid[:Niw], wlist+1j*delta).imag
    else:
        Gk = flibs.gen_tr_Greenw_0(eig, mu, wlist, delta)
    return spa_length, xticks, wlist, Gk


def output_Fk(Nx: int, Ny: int, Nz: int, Nw: int, ham_r: np.ndarray, S_r: np.ndarray, rvec: np.ndarray,
              plist: np.ndarray, mu: float, temp: float, sw_self: bool, sw_soc: bool = False,
              invs: np.ndarray | None = None, slist: np.ndarray | None = None, gap_sym: int = 0,
              sw_maxent: bool = False, maxent_noise: float = 1.0e-4,
              iperm: np.ndarray | None = None) -> tuple | None:
    """
    @brief Post-process a converged gap (gap.npy): the trace of the anomalous Green's function
           F(k, iw_0) on the kz=0 plane (Fk_tr.dat), the real-axis spectrum along kx (Gpade.dat,
           Pade or MaxEnt), and the gap function itself (output_gap_function).
    @param Nx, Ny, Nz, Nw: k-mesh and number of Matsubara frequencies of the gap
    @param ham_r, S_r, rvec: Wannier Hamiltonian, overlap ([] if orthogonal) and R-vectors
    @param   plist: inversion parity (signs) per orbital
    @param mu, temp: chemical potential and temperature [eV]
    @param sw_self: use the FLEX self-energy of self_en.npz in G
    @param sw_soc, invs, slist: spin-orbital basis (SOC only)
    @param gap_sym: gap symmetry index (sign: singlet/triplet)
    @param   iperm: orbital permutation of the inversion operator (None = identity)
    @return (iwlist, Sigma_11(Gamma, iw_n)) for a quick look at the self-energy when sw_self, else None
    """
    klist, kmap, invk = flibs.gen_irr_k_TRS(Nx, Ny, Nz)
    eig, uni = _bands.get_eigs(klist, ham_r, S_r, rvec)
    ham_k, overlap = flibs.gen_ham_overlap(klist, ham_r, rvec, S_r)
    if sw_self:
        loaded = _load_sigma_from_file(temp, Nw, (Nx, Ny, Nz), eig.shape)
        if loaded is None:
            return None
        sigmak, mu_self = loaded
        print(f'chem. pot. with self= {mu_self:.4f} eV', flush=True)
        Gk = flibs.gen_green(sigmak, ham_k, mu_self, temp, overlap=overlap)
    else:
        Gk = flibs.gen_Green0(eig, uni, mu, temp, Nw)
    norb = eig.shape[1]
    nk_gap = len(kmap) if sw_soc else len(klist)
    gap = _load_gap(temp, (Nx, Ny, Nz), sw_soc, (norb, norb, Nw, nk_gap))
    if gap is None:
        return None
    iwlist = _freq_grid.fermion_frequencies(temp, Nw)
    if sw_soc:
        slist, invs = _response.spin_lists(norb, slist, invs)
        Fk = flibs.gen_Fk_soc(Gk, gap, invk, invs, slist, gap_sym)
        up = np.flatnonzero(slist == 1)
        down = invs[up] - 1
        sign = -1 if gap_sym >= 0 else 1
        Fktr = (Fk[up, down, 0, :] + sign * Fk[down, up, 0, :]).sum(axis=0)
    else:
        Fk0 = flibs.gen_Fk(Gk, gap, invk)
        # remap_gap takes [Norb,Norb,Nw,Nk]: keep a length-1 Matsubara axis for the lowest w_n
        Fk = flibs.remap_gap(Fk0[:, :, :1, :], plist, invk, gap_sym, iperm=iperm)[:, :, 0, :]
        Fktr = np.array([f.diagonal().sum() for f in Fk.T])
    print('output anomalous green function')
    try:
        with open('Fk_tr.dat', 'w') as f:
            for i, km in enumerate(kmap):
                if km[2] == 0:
                    f.write(f'{km[0]:3} {km[1]:3} {Fktr[i].real:12.8f} {Fktr[i].imag:12.8f}\n')
                    if km[0] == Nx-1:
                        f.write('\n')
    except IOError as e:
        print(f"Error: Failed to write 'Fk_tr.dat': {e}", flush=True)
    emax = (eig.max()-(mu_self if sw_self else mu))*1.2
    emin = (eig.min()-(mu_self if sw_self else mu))*1.2
    wlist = np.linspace(emin, emax, 500)
    # only the kx-axis line (ky=kz=0) is written, so continue just those k-points:
    # MaxEnt costs ~0.1-0.5 s/k-point and would otherwise be wasted on the rest.
    sel = [i for i, km in enumerate(klist) if km[1] == 0.0 and km[2] == 0.0]
    if _freq_grid.active_freq_grid() is None:
        Gc, iwc, Npade = Gk, iwlist, 40
    elif sw_maxent:
        # IR, MaxEnt: G on the lowest uniform w_n, evaluated through the basis
        Nu = 64
        Gc, iwc = _freq_grid.to_uniform_fermion(Gk, temp, Nu), _freq_grid.uniform_fermion_frequencies(temp, Nu)
        Npade = Nu
    else:
        # IR, Pade: the sampled G itself (all Nw points); the basis truncation in a uniform-grid
        # evaluation is smooth, and Pade continues it into spurious real-axis structure
        Gc, iwc, Npade = Gk, iwlist, Nw
    Gc = _metric_green(Gc, overlap)
    try:
        with open('Gpade.dat', 'w') as fp:
            if sw_maxent:
                # MaxEnt (ana_cont): regularized fit, so it does not chase Matsubara
                # noise into spurious real-axis structure over this wide 500-point
                # window the way the 40-point Pade continued fraction below does;
                # uses the full stored Matsubara mesh instead of truncating to 40.
                Akw = _maxent.maxent_trace_spectrum(Gc[:, :, :, sel], iwc, wlist, temp,
                                                    noise_level=maxent_noise)
            else:
                idelta = 1e-2
                Gkw = flibs.pade_with_trace(Gc[:, :, :Npade, :], iwc[:Npade]*1j, wlist+idelta*1j)
                Akw = -Gkw[sel].imag
            for row, i in enumerate(sel):
                km = klist[i]
                for j, w in enumerate(wlist):
                    fp.write(f'{km[0]:3} {w.real:12.8f} {Akw[row, j]:12.8f}\n')
                fp.write('\n')
    except IOError as e:
        print(f"Error: Failed to write 'Gpade.dat': {e}", flush=True)
    output_gap_function(invk, kmap, gap, uni, plist, gap_sym, Nx, sw_soc, invs, slist, iperm=iperm)
    return (iwlist, sigmak[0, 0, :, 0]) if sw_self else None


def calc_cpa_Akw(k_sets: list, kmesh: int, bvec: np.ndarray,
                 ham_r: np.ndarray, rvec: np.ndarray, mu: float,
                 sigma_cpa: np.ndarray, wlist: np.ndarray,
                 zlist_real: np.ndarray, S_r: np.ndarray | list | None = None) -> tuple:
    """
    Compute the CPA spectral function A(k,w) along a symmetry-line k-path.
    Returns (Akw [Nks, Nw], spa_length [Nks], xticks).
    """
    Norb = ham_r.shape[1]
    Nw = len(wlist)
    klist_s, spa_length, xticks = _lattice.mk_klist(k_sets, kmesh, bvec)
    hamk_s, overlap = flibs.gen_ham_overlap(klist_s, ham_r, rvec, S_r)
    if overlap is not None:
        Gk = np.linalg.inv((zlist_real[:, None, None, None]+mu)*overlap[None]
                           - hamk_s[None] - sigma_cpa[:, None])
        Akw = (-np.trace(overlap[None] @ Gk, axis1=2, axis2=3).imag/np.pi).T
        return Akw, spa_length, xticks
    hamk_s[:, range(Norb), range(Norb)] -= mu
    Nks = len(klist_s)
    Akw = np.zeros((Nks, Nw))
    A_batch = (np.eye(Norb)[None, None, :, :] * zlist_real[:, None, None, None]
               - hamk_s[None, :, :, :]
               - sigma_cpa[:, None, :, :])  # (Nw, Nks, Norb, Norb)
    try:
        Gk_all = np.linalg.inv(A_batch)
        Akw = (-np.trace(Gk_all, axis1=2, axis2=3).imag / np.pi).T
    except np.linalg.LinAlgError:
        print("Warning: Batch matrix inversion failed, falling back to element-wise.", flush=True)
        for iw in range(Nw):
            zI = np.eye(Norb) * zlist_real[iw]
            sig = sigma_cpa[iw]
            for ik in range(Nks):
                try:
                    Gk = np.linalg.inv(zI - hamk_s[ik] - sig)
                    Akw[ik, iw] = -np.trace(Gk).imag / np.pi
                except np.linalg.LinAlgError:
                    print(f"Warning: Matrix inversion failed at k-point {ik}, frequency index {iw}. "
                          "Setting to zero.", flush=True)
                    Akw[ik, iw] = 0.0
    return Akw, spa_length, xticks


def calc_cpa(ham_r: np.ndarray, rvec: np.ndarray, mu: float, temp: float, Nx: int, Ny: int, Nz: int, Nw: int,
             Emin: float, Emax: float, delta: float, k_sets: list, kmesh: int, bvec: np.ndarray,
             x_cpa: float = 0.5, VB_shift: float = 1.0, S_r: np.ndarray | list | None = None,
             sw_out_self: bool = False) -> tuple:
    """
    @brief Binary-alloy CPA: species A is the host (no perturbation), species B shifts every
           on-site level by VB_shift.  Solves the CPA self-energy on the real axis for the
           spectral function along the symmetry line (returned).  With sw_out_self it is also
           solved on the Matsubara axis and written as a k-independent seed in the FLEX layout
           (sigma.bin with its metadata footer, self_en.npz with iw/temp) -- which replaces the
           FLEX files of the working directory, hence only on request.
    @param ham_r, rvec: Wannier Hamiltonian and R-vectors
    @param mu, temp: chemical potential and temperature [eV]
    @param Nx, Ny, Nz: k-mesh of the CPA k-sum (and of the irreducible mesh of sigma.bin)
    @param      Nw: number of real frequencies / Matsubara frequencies
    @param Emin, Emax, delta: real-frequency window and broadening [eV]
    @param k_sets, kmesh, bvec: symmetry line of the spectrum
    @param   x_cpa: concentration of species B
    @param VB_shift: on-site shift of species B [eV]
    @param      S_r: host overlap S(R), or None for an orthogonal basis
    @param sw_out_self: also write the Matsubara CPA self-energy as a FLEX seed (sigma.bin, self_en.npz)
    @return (spa_length, xticks, wlist, Akw): the real-axis CPA spectrum along the path
    """
    import scipy.io as scio
    Norb = ham_r.shape[1]
    # VA, VB are the onsite perturbation RELATIVE to the reference onsite in hamk
    # Species A (host): no perturbation -> VA = 0
    # Species B (impurity): diagonal shift
    VA = np.zeros((Norb, Norb), dtype=np.complex128)
    VB = VB_shift * np.eye(Norb, dtype=np.complex128)
    # sw_pp=False: periodic [0,1) mesh avoids double-counting the BZ boundary in the k-sum
    Nk, klist = _lattice.gen_klist(Nx, Ny, Nz, sw_pp=False)
    # shift by -mu so that w=0 is the Fermi level
    hamk, overlap = flibs.gen_ham_overlap(klist, ham_r, rvec, S_r)
    if overlap is None:
        hamk[:, range(Norb), range(Norb)] -= mu
    else:
        hamk = hamk-mu*overlap
    # CPA on real axis for spectrum
    wlist = np.linspace(Emin, Emax, Nw)
    zlist_real = wlist + 1j*delta
    print(f"CPA: Norb={Norb}, Nk={Nk}, Nw={Nw}, x={x_cpa}", flush=True)
    sigma_cpa = flibs.solve_cpa(hamk, VA, VB, 1.0-x_cpa, zlist_real, pp=0.5, Ovlk=overlap)
    print("CPA converged", flush=True)
    # --- spectrum along symmetry line ---
    Akw, spa_length, xticks = calc_cpa_Akw(k_sets, kmesh, bvec, ham_r, rvec, mu, sigma_cpa, wlist, zlist_real, S_r)
    if not sw_out_self:
        return spa_length, xticks, wlist, Akw
    # --- CPA on Matsubara frequencies -> sigma.bin ---
    iwlist_mats = 1j*np.pi*temp*(2*np.arange(Nw, dtype=np.float64)+1)
    print(f"CPA Matsubara: Norb={Norb}, Nk={Nk}, Nw={Nw}, x={x_cpa}", flush=True)
    # reuse hamk (already shifted by -mu) computed above
    sigma_cpa_mats = flibs.solve_cpa(hamk, VA, VB, 1.0-x_cpa, iwlist_mats, pp=0.5, Ovlk=overlap)
    print("CPA Matsubara converged", flush=True)
    # build (Norb, Norb, Nw, Nk_irr) array for sigma.bin
    # sigma_cpa_mats: (Nw, Norb, Norb) -> (Norb, Norb, Nw) -> broadcast over Nk_irr
    klist_irr, kmap, invk = flibs.gen_irr_k_TRS(Nx, Ny, Nz)
    Nk_irr = len(klist_irr)
    sigma_out = np.broadcast_to(
        sigma_cpa_mats.transpose(1, 2, 0)[:, :, :, np.newaxis],
        (Norb, Norb, Nw, Nk_irr)
    ).copy()
    # write sigma.bin in Fortran unformatted format, as io_sigma (fself.f90) does
    # records: mu (float64), mu_OLD (float64), sigmak (Nk_irr,Nw,Norb,Norb) = (Norb,Norb,Nw,Nk_irr) C-order,
    # and the metadata footer (temp, Nw, Norb, Nk) that the seed checks read
    with scio.FortranFile('sigma.bin', 'w') as f:
        f.write_record(np.float64(mu))
        f.write_record(np.float64(mu))   # mu_OLD = mu (no iteration history for CPA)
        f.write_record(sigma_out.flatten().astype(np.complex128))
        f.write_record(np.array([temp, float(Nw), float(Norb), float(Nk_irr)]))
    # the frequencies are the uniform Matsubara ones whatever grid is installed (as _save_sigma records them)
    np.savez('self_en', sigma_out, np.float64(mu), mesh=(Nx, Ny, Nz),
             iw=_freq_grid.uniform_fermion_frequencies(temp, Nw), temp=temp)
    print(f"CPA Matsubara self-energy written to sigma.bin and self_en.npz"
          f" (Nk_irr={Nk_irr}, Nw={Nw})", flush=True)
    return spa_length, xticks, wlist, Akw
