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


def test_eilenberger_wannier_fs_uses_selected_chemical_potential():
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
                assert len(build.call_args_list) == (2 if mode == 'vortex_dvector' else 1)
                assert all(call.args[4] == wanted for call in build.call_args_list)


def test_eilenberger_model_fs_does_not_solve_chemical_potential():
    s = _setup()
    with mock.patch.object(app, 'eil_fs_kind', 'ellipse'), \
         mock.patch.object(app.plibs, 'get_mu') as get_mu:
        assert app.get_eil_gap_fs(s) == (None, 'ellipse')
        assert s.mu is None
        get_mu.assert_not_called()


def test_eilenberger_wannier_fs_lies_on_fixed_mu():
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


if __name__ == '__main__':
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import _tools
    sys.exit(_tools.run_standalone(globals()))
