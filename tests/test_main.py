#!/usr/bin/env python
import contextlib
import os
import sys
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import main as app


def _setup():
    return app.Setup(rvec=np.zeros((1, 3)), ham_r=np.zeros((1, 1, 1), complex), S_r=[],
                     Norb=1, plist=np.ones(1), avec=np.eye(3), Arot=np.eye(3))


def test_eilenberger_chemical_potential():
    """Eilenberger modes of main.py: which chemical potential the Wannier and model Fermi surfaces use."""
    # eilenberger wannier fs uses selected chemical potential
    flags = dict(eil_fs_kind='wannier', eil_fs_traj=None, eil_surf_dvector=False,
                 eil_vort_maxwell=False, eil_vort_current=False, eil_vort_chiral=False,
                 eil_vort_lattice_sc=False, eil_field_list=None)
    for mode in ('surface', 'vortex', 'vortex_dvector'):
        for fixed in (0.0, -0.8, None):
            s = _setup()
            wanted = 0.37 if fixed is None else fixed
            with contextlib.ExitStack() as stack:
                stack.enter_context(mock.patch.multiple(app, **flags, mu0=fixed,
                                                        sw_calc_mu=fixed is None,
                                                        eil_vort_dvector=mode == 'vortex_dvector'))
                solve_mu = stack.enter_context(mock.patch.object(app.plibs, 'get_mu', return_value=0.37))
                build = stack.enter_context(mock.patch.object(app.plibs, 'build_wannier_fs', return_value={}))
                surface = stack.enter_context(mock.patch.object(app.plibs, 'calc_surface'))
                vortex = stack.enter_context(mock.patch.object(app.plibs, 'calc_vortex'))
                dvector = stack.enter_context(mock.patch.object(app.plibs, 'calc_vortex_dvector'))
                if mode == 'surface':
                    app.run_eilenberger_surface(s)
                    assert surface.call_count == 1
                else:
                    app.run_eilenberger_vortex(s)
                    assert (dvector if mode == 'vortex_dvector' else vortex).call_count == 1
                assert s.mu == wanted
                assert solve_mu.call_count == (1 if fixed is None else 0)
                assert build.call_count == 1
                assert build.call_args.kwargs['nkz'] == app.eil_fs_nkz
                assert all(call.args[4] == wanted for call in build.call_args_list)

    # eilenberger model fs does not solve chemical potential
    s = _setup()
    with mock.patch.object(app, 'eil_fs_kind', 'ellipse'), \
         mock.patch.object(app.plibs, 'get_mu') as get_mu:
        fs, kind = app.get_eil_gap_fs(s)
        assert kind == 'ellipse' and len(fs['nf']) == 240
        assert s.mu is None
        get_mu.assert_not_called()

    # eilenberger wannier fs lies on fixed mu
    rvec, ham_r, norb, _ = app.plibs.import_hoppings(
        os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'inputs', 'square.hop'), 1)
    s = app.Setup(rvec=rvec, ham_r=ham_r, S_r=[], Norb=norb, plist=np.ones(norb),
                  avec=np.eye(3), Arot=np.eye(3))
    build = app.plibs.build_wannier_fs

    def small_mesh(*args, **kwargs):
        return build(*args, mesh=64, **kwargs)

    with mock.patch.multiple(app, eil_fs_kind='wannier', mu0=-0.4, sw_calc_mu=False,
                             gap_sym=0, delta0=None), \
         mock.patch.object(app.plibs, 'get_mu', side_effect=AssertionError('fixed mu was ignored')), \
         mock.patch.object(app.plibs, 'build_wannier_fs', side_effect=small_mesh):
        fs, _ = app.get_eil_gap_fs(s)
    eig, _ = app.plibs.get_eigs(fs['kf'], ham_r, [], rvec)
    assert np.max(np.abs(eig[:, 0]-(-0.4))) < 0.006


def test_gap_function_passes_the_gap_symmetry():
    """option 16 without SOC rebuilds Delta(-k) and F(-k) with the parity of gap_sym, so the
    triplet sign has to reach output_Fk (it used to fall back to the default gap_sym=0)."""
    s = _setup()
    with mock.patch.multiple(app, sw_soc=False, gap_sym=-1, sw_self=False), \
         mock.patch.object(app.plibs, 'output_Fk', return_value=None) as out:
        app.run_gap_function(s)
    assert out.call_args.kwargs['gap_sym'] == -1


def test_fermi_2d_colours_the_contour_at_its_physical_k():
    """The 2D cut is taken with the hoppings rotated by RotMat, so a contour point k sits at
    the physical k RotMat; the velocity colour must be evaluated there with the unrotated
    model, not at k itself."""
    rvec = np.array([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)], dtype=float)
    ham_r = -np.array([1.0] * 4 + [0.3] * 2, dtype=complex).reshape(-1, 1, 1)
    avec = np.diag([3.0, 3.0, 5.0])
    s = app.Setup(rvec=rvec, ham_r=ham_r, S_r=[], Norb=1, plist=np.ones(1), avec=avec,
                  Arot=np.eye(3), mu=-2.0)
    rot = np.array([[0., 0., 1.], [0., 1., 0.], [1., 0., 0.]])     # cut normal to a1
    with mock.patch.multiple(app, Nx=48, kz=0.0, color_option=app.ColorMode.VELOCITY), \
         mock.patch.object(app, 'RotMat', rot, create=True), \
         mock.patch.object(app.plots, 'plot_FS') as plot:
        app.run_fermi_2d(s)
    colors, klist = plot.call_args.args[:2]
    got = np.concatenate([c for cc in colors for c in cc])
    kphys = np.concatenate([k for kk in klist for k in kk]).dot(rot)
    eig, uni = app.plibs.get_eigs(kphys, ham_r, [], rvec)
    v = app.flibs.get_veloc(kphys, ham_r, rvec, app.ihbar*avec.T, uni, [], eig)[:, 0, :]
    want = np.sqrt((v ** 2).sum(axis=1))
    assert np.abs(got - want).max() < 1.0e-6 * want.max()


_SQUARE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'inputs', 'square.hop')


def _input_error(fn, *args) -> str:
    try:
        fn(*args)
    except app.InputError as err:
        return str(err)
    raise AssertionError(f'{fn.__name__} accepted the input')


def test_custom_chi_basis():
    s = _setup()
    with mock.patch.multiple(app, option=app.CalcMode.CHIS_QPOINT, orb_dep=False), \
         mock.patch.object(app.flibs, 'gen_SCmatrix', return_value=(None, None)) as vertex:
        for pairs, labels in [([[0, 0]], [1]), ([[2, 1]], [1]), ([[1.5, 1]], [1]),
                              ([[1]], [1]), ([], []), ([[1, 1]], []), ([[1, 1]], [[1]])]:
            with mock.patch.multiple(app, create=True, chiolist=pairs, site=labels):
                _input_error(app.set_chi_basis, s)
        vertex.assert_not_called()
        with mock.patch.multiple(app, create=True, chiolist=[[1, 1]], site=[1]):
            app.set_chi_basis(s)
        vertex.assert_called_once()
        assert s.chiolist.flags.f_contiguous and s.site.dtype == np.int64


def test_model_fs_kz_sampling():
    with mock.patch.multiple(app, eil_fs_kind='cyl', eil_fs_params=(1., 0.2), eil_fs_nkz=4,
                             eil_fs_traj=None, eil_surf_dvector=False, eil_vort_dvector=False,
                             eil_vort_chiral=False, eil_vort_current=False, eil_vort_maxwell=False,
                             eil_field_list=None), \
         mock.patch.object(app.plibs, 'calc_surface') as surface, \
         mock.patch.object(app.plibs, 'calc_vortex') as vortex:
        app.run_eilenberger_surface(_setup())
        app.run_eilenberger_vortex(_setup())
        for solver in (surface, vortex):
            fs = solver.call_args.kwargs['fs']
            assert fs['nkz'] == 4 and np.max(np.abs(fs['vz'])) > 0


def test_wannier_penetration_and_dvector_reduction():
    s = _setup()
    s.mu = -0.4
    fs = app.plibs.build_model_fs('ellipse', 80, params=(1., 0.4), nkz=2)
    with mock.patch.multiple(app, eil_fs_kind='wannier', eil_fs=True, eil_fs_nkz=2,
                             eil_fs_traj=(16, 2, 4), eil_vort_dvector=True, eil_field_dir=None,
                             eil_vort_chiral=False, eil_vort_current=False, eil_vort_maxwell=False,
                             eil_vort_lattice_sc=False), \
         mock.patch.object(app.plibs, 'build_wannier_fs', return_value=fs) as build, \
         mock.patch.object(app.plibs, 'calc_fs_penetration') as penetration, \
         mock.patch.object(app.plibs, 'calc_vortex_dvector') as vortex:
        app.run_eilenberger(s)
        assert penetration.call_args.kwargs['fs'] is fs
        build.reset_mock()
        app.run_eilenberger_vortex(s)
        build.assert_called_once()
        assert build.call_args.kwargs['nkz'] == 2 and 'gap_sym' not in build.call_args.kwargs
        reduced = vortex.call_args.kwargs['fs']
        assert reduced['nkz'] == 2 and reduced['ntraj'] < len(fs['nf'])
        assert not np.allclose(reduced['kx'], reduced['vhx'])


def test_input_validation():
    """Header and mode settings are checked, and an input error gives a non-zero exit status."""
    # temp alone sets the temperature; a missing or non-positive one, and option /
    # color_option outside their enums, are InputErrors; plain integers become the enums
    # (the manual writes option = 0, which used to crash on option.description).
    hdr = dict(fname=_SQUARE, ftype=1, option=0, color_option=2, temp=0.01)
    with mock.patch.multiple(app, **hdr):
        app.check_header()
        assert app.option is app.CalcMode.BAND and app.color_option is app.ColorMode.VELOCITY
    for bad, msg in ((dict(temp=None), 'No temperature'), (dict(temp=-1.0), 'non-positive'),
                     (dict(option=99), 'CalcMode'), (dict(color_option=7), 'ColorMode')):
        with mock.patch.multiple(app, **{**hdr, **bad}):
            assert msg in _input_error(app.check_header)

    # A colour mode the plot cannot draw (GAP outside option 3; VELOCITY or GAP on the
    # DOS, which drew an empty figure) and tau_mode='epa' without its file stop with an
    # InputError instead of a traceback.
    C, M = app.ColorMode, app.CalcMode
    for opt, col in ((M.FERMI_2D, C.GAP), (M.BAND, C.GAP), (M.DOS, C.VELOCITY), (M.DOS, C.GAP)):
        with mock.patch.multiple(app, option=opt, color_option=col):
            assert 'color_option' in _input_error(app.check_mode_settings, 1)
    for opt, col in ((M.BAND, C.VELOCITY), (M.DOS, C.MONO), (M.FERMI_2D, C.VELOCITY), (M.FERMI_3D, C.GAP)):
        with mock.patch.multiple(app, option=opt, color_option=col):
            app.check_mode_settings(1)
    with mock.patch.multiple(app, option=M.CONDUCTIVITY_BT, tau_mode='epa', epa_file=None):
        assert 'epa_file' in _input_error(app.check_mode_settings, 1)
    with mock.patch.multiple(app, option=M.CONDUCTIVITY_BT, tau_mode='const2'):
        assert 'tau_mode' in _input_error(app.check_mode_settings, 1)

    # A job script has to see the failure in the exit status.
    with mock.patch.object(app, 'setup', side_effect=app.InputError('bad header')):
        try:
            app.main()
        except SystemExit as err:
            assert err.code == 1
        else:
            raise AssertionError('main() returned normally')


def test_band_plot_colours_by_velocity():
    """color_option=VELOCITY colours the bands by the same |v(k)| as the Fermi-surface
    plots (the band plot used to fall back to the orbital weights)."""
    rvec, ham_r, norb, _ = app.plibs.import_hoppings(_SQUARE, 1)
    avec = np.diag([3.0, 3.0, 5.0])
    s = app.Setup(rvec=rvec, ham_r=ham_r, S_r=[], Norb=norb, plist=np.ones(norb), avec=avec,
                  Arot=np.eye(3), bvec=2*np.pi*np.linalg.inv(avec).T, mu=0.0)
    path = [[0., 0., 0.], [0.5, 0., 0.], [0.5, 0.5, 0.], [0., 0., 0.]]
    with mock.patch.multiple(app, k_sets=path, kmesh=30, xlabel=['G', 'X', 'M', 'G'],
                             color_option=app.ColorMode.VELOCITY, create=True), \
         mock.patch.object(app.plots, 'plot_band') as plot:
        app.run_band(s)
    args, vel = plot.call_args.args, plot.call_args.kwargs['vel']
    assert args[6] is False                       # no orbital colouring on top
    klist, _, _ = app.plibs.mk_klist(path, 30, s.bvec)
    want = app.plibs.get_colors([klist], [0], app.ihbar*avec.T, rvec, ham_r, [], app.olist, 2)[0]
    assert vel.shape == (norb, len(klist))
    assert np.abs(vel[0] - want).max() < 1.0e-8 * want.max()
    with mock.patch.object(app.plots.plt, 'show'):
        app.plots.plot_band(*args, vel=vel)
        drawn = app.plots.plt.gca().collections[0].get_array()
        app.plots.plt.close('all')
    assert np.allclose(drawn, vel[:, :-1].ravel())


def test_chis_qmap_plots_the_same_part_of_chi0_and_chis():
    """chi0map and chismap show the same part (|Re| on the default sw_omega=False), so
    their ratio is the RPA enhancement; chi0map used to be |Im| whatever sw_omega was."""
    chi = np.array([[1.0+2.0j]])
    for sw, part in ((False, np.real), (True, np.imag)):
        with mock.patch.multiple(app, sw_omega=sw), \
             mock.patch.object(app, 'normal_state_bands', return_value=(None, None, None)), \
             mock.patch.object(app.plibs, 'chis_qmap', return_value=(3*chi, chi, None, None)), \
             mock.patch.object(app.plots, 'plot_qmap') as plot:
            app.run_chis_qmap(_setup())
        (c0, f0), (cs, fs) = [(c.args[2], c.args[3]) for c in plot.call_args_list]
        assert (f0, fs) == ('chi0map.png', 'chismap.png')
        assert c0 == abs(part(chi)) and cs == abs(part(3*chi))


if __name__ == '__main__':
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import _tools
    sys.exit(_tools.run_standalone(globals()))
