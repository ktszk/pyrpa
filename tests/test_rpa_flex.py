#!/usr/bin/env python
"""
RPA / FLEX / Eliashberg building blocks outside the quasiclassical Eilenberger suite:
interaction vertices, chi0, FLEX, linearized and nonlinear Eliashberg, the non-orthogonal
(MLO) basis and the phonon-mediated pairing from EPA.

Runs standalone (no pytest needed):  python tests/test_rpa_flex.py
Also works under pytest if installed:  pytest tests/test_rpa_flex.py
Requires the Fortran library libfmod.so (cd libs && make).
"""
import importlib.util
import json
import os
import re
import sys
import contextlib
import io
import pathlib
import tempfile
import tomllib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import libs.flibs as F
import libs.plibs as P
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _tools as T


# --------------------------------------------------------------------------- #
#  RPA, FLEX and Eliashberg
# --------------------------------------------------------------------------- #
# Regression tests for the RPA / FLEX / Eliashberg building blocks outside the
# quasiclassical Eilenberger suite.


# --------------------------------------------------------------------------- #
#  helpers
# --------------------------------------------------------------------------- #
@contextlib.contextmanager
def _capture_fortran_stdout(sink):
    """Capture stdout at the FILE-DESCRIPTOR level into sink['text'].

    contextlib.redirect_stdout only swaps Python's sys.stdout, so it never sees
    what the Fortran library writes straight to fd 1.  Same dup2 trick as
    _tools.silence(), but pointed at a temp file instead of devnull so the
    output can be read back.
    """
    sys.stdout.flush()
    saved = os.dup(1)
    tmp = tempfile.TemporaryFile(mode='w+b')
    try:
        os.dup2(tmp.fileno(), 1)
        with contextlib.redirect_stdout(io.StringIO()):
            yield sink
    finally:
        sys.stdout.flush()
        os.dup2(saved, 1)
        os.close(saved)
        tmp.seek(0)
        sink['text'] = tmp.read().decode(errors='replace')
        tmp.close()


def _tiny_one_orbital_model(Nx=2, Ny=2, Nz=1, Nw=4, temp=0.1):
    """Small one-orbital tight-binding model for RPA/FLEX smoke tests."""
    rvec = np.array(
        [[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]],
        dtype=np.float64,
    )
    ham_r = np.array(
        [[[0.0]], [[-1.0]], [[-1.0]], [[-0.5]], [[-0.5]]],
        dtype=np.complex128,
    )
    klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, Nz)
    hamk = F.gen_ham(klist, ham_r, rvec)
    eig, uni = F.get_eig(hamk)
    Gk = F.gen_Green0(eig, uni, mu=0.0, temp=temp, Nw=Nw)
    olist, site = P.get_chi_orb_list(1, [1])
    Smat, Cmat = F.gen_SCmatrix(olist, site, U=0.0, J=0.0)
    plist = np.array([1.0], dtype=np.float64)
    return dict(
        Nx=Nx, Ny=Ny, Nz=Nz, Nw=Nw, temp=temp, rvec=rvec, ham_r=ham_r,
        klist=klist, kmap=kmap, invk=invk, hamk=hamk, eig=eig, uni=uni,
        Gk=Gk, olist=olist, site=site, Smat=Smat, Cmat=Cmat, plist=plist,
    )


def _silence_stdout():
    return contextlib.redirect_stdout(io.StringIO())


# --------------------------------------------------------------------------- #
#  interaction vertex / orbital-pair basis
# --------------------------------------------------------------------------- #
def test_chi_orb_list_multisite_site_length():
    """Multi-site chi orbital-pair lists must have one site label per pair."""
    chiolist, site = P.get_chi_orb_list(4, [2, 2])
    assert chiolist.shape == (8, 2)
    assert site.shape == (8,)
    assert np.array_equal(site[:4], np.ones(4, dtype=np.int64))
    assert np.array_equal(site[4:], np.full(4, 3, dtype=np.int64))
    assert chiolist.min() == 1 and chiolist.max() == 4


def test_chi_orb_list_is_fortran_contiguous_for_the_vertex_routines():
    """ol is declared ol(Nchi,2) in Fortran: a C-contiguous pair list would be read transposed."""
    def ref_scmat(ol, site, U, J):  # get_scmat in python, indexing ol the way we read it here
        Nchi, Up = len(ol), U - 2 * J
        Smat, Cmat = np.zeros((Nchi, Nchi)), np.zeros((Nchi, Nchi))
        for i in range(Nchi):
            for j in range(Nchi):
                if site[i] != site[j]:
                    continue
                (a, b), (c, d) = ol[i], ol[j]
                if a == b and c == d:
                    Smat[j, i], Cmat[j, i] = (U, U) if a == c else (J, 2 * Up - J)
                elif a == c and b == d:
                    Smat[j, i], Cmat[j, i] = Up, -Up + 2 * J
                elif a == d and b == c:
                    Smat[j, i], Cmat[j, i] = J, J
        return Smat, Cmat

    for Norb, site_prof in ((4, [4]), (4, [2, 2]), (6, [3, 3]), (5, [3, 2])):
        olist, site = P.get_chi_orb_list(Norb, site_prof)
        assert olist.flags['F_CONTIGUOUS'] and olist.dtype == np.int64
        Sref, Cref = ref_scmat(olist, site, 1.0, 0.2)
        Smat, Cmat = F.gen_SCmatrix(olist, site, 1.0, 0.2)
        assert np.allclose(Smat, Sref) and np.allclose(Cmat, Cref), f'site_prof={site_prof}'
        # same vertex through the orbital-resolved route (off-diagonal U entries are U'=U-2J)
        Umat = np.full((Norb, Norb), 0.6) + 0.4 * np.eye(Norb)
        Jmat = np.full((Norb, Norb), 0.2)
        So, Co = F.gen_SCmatrix_orb(olist, site, Umat, Jmat)
        assert np.allclose(So, Sref) and np.allclose(Co, Cref), f'site_prof={site_prof}'


def test_uniform_sc_matrix_two_orbital_reference_values():
    """For a two-orbital single-site model, lock the U/J spin/charge vertices."""
    olist, site = P.get_chi_orb_list(2, [2])
    Smat, Cmat = F.gen_SCmatrix(olist, site, U=1.0, J=0.2)
    expected_s = np.array(
        [[1.0, 0.0, 0.0, 0.2],
         [0.0, 0.6, 0.2, 0.0],
         [0.0, 0.2, 0.6, 0.0],
         [0.2, 0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    expected_c = np.array(
        [[1.0, 0.0, 0.0, 1.0],
         [0.0, -0.2, 0.2, 0.0],
         [0.0, 0.2, -0.2, 0.0],
         [1.0, 0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    assert np.allclose(Smat, expected_s)
    assert np.allclose(Cmat, expected_c)


def test_orbital_dependent_vertices_reference_values():
    """Lock the orbital-dependent U/J vertex convention used by the Fortran wrapper."""
    olist, site = P.get_chi_orb_list(2, [2])
    Umat = np.full((2, 2), 1.0, dtype=np.float64)
    Jmat = np.full((2, 2), 0.2, dtype=np.float64)
    Smat_orb, Cmat_orb = F.gen_SCmatrix_orb(olist, site, Umat, Jmat)
    expected_s = np.array(
        [[1.0, 0.0, 0.0, 0.2],
         [0.0, 1.0, 0.2, 0.0],
         [0.0, 0.2, 1.0, 0.0],
         [0.2, 0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    expected_c = np.array(
        [[1.0, 0.0, 0.0, 1.8],
         [0.0, -0.6, 0.2, 0.0],
         [0.0, 0.2, -0.6, 0.0],
         [1.8, 0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    assert np.allclose(Smat_orb, expected_s)
    assert np.allclose(Cmat_orb, expected_c)


def test_read_UJ_stored_sets_feed_the_orbital_dependent_vertex(tmp_path):
    """read_UJ returns Norb x Norb matrices in the get_scmat_orb convention (diag U, off-diag U')."""
    root = pathlib.Path(__file__).resolve().parents[1]
    Umat, Jmat = P.read_UJ('FeSe', str(root / 'UJ'))
    assert Umat.shape == Jmat.shape == (5, 5)
    assert Umat.dtype == np.float64 and Umat.flags['F_CONTIGUOUS']
    # xz/yz (orbitals 1,2 in the Wannier90 d order) are degenerate, and both matrices are symmetric
    assert np.allclose(Umat, Umat.T) and np.allclose(Jmat, Jmat.T)
    assert Umat[1, 1] == Umat[2, 2]
    # the same set is reachable through a combined multi-material file
    combined_all = tmp_path / 'sets.json'
    combined_all.write_text(json.dumps({'FeSe': {'U': Umat.tolist(), 'J': Jmat.tolist()},
                                        'FeTe': {'U': [[0.0]], 'J': [[0.0]]}}))
    assert np.array_equal(Umat, P.read_UJ('FeSe', str(combined_all))[0])
    # a flat Norb^2 list and nested rows describe the same matrix
    flat = tmp_path / 'Flat.json'
    flat.write_text('{"U": [1.0, 0.6, 0.6, 1.0], "J": [0.0, 0.2, 0.2, 0.0]}')
    nest = tmp_path / 'Nest.json'
    nest.write_text('{"U": [[1.0, 0.6], [0.6, 1.0]], "J": [[0.0, 0.2], [0.2, 0.0]]}')
    Uf, Jf = P.read_UJ('Flat', str(tmp_path))
    assert np.array_equal(Uf, P.read_UJ('Nest', str(tmp_path))[0])
    # with U'=U-2J the orbital-resolved vertex must reproduce the scalar Kanamori one
    olist, site = P.get_chi_orb_list(2, [2])
    assert all(np.allclose(a, b) for a, b in
               zip(F.gen_SCmatrix_orb(olist, site, Uf, Jf), F.gen_SCmatrix(olist, site, 1.0, 0.2)))
    # an unknown name is an error, not a silent fallback to some other material
    combined = tmp_path / 'all.json'
    combined.write_text('{"A": {"U": [1.0], "J": [0.0]}}')
    for where, err in ((str(combined), KeyError), (str(tmp_path / 'missing'), FileNotFoundError)):
        try:
            P.read_UJ('Nonexistent', where)
        except err:
            continue
        raise AssertionError(f'read_UJ("Nonexistent", {where!r}) should raise {err.__name__}')


def test_read_UJ_toml_bundled_sets_and_formats(tmp_path):
    """The bundled sets are TOML with a source; TOML wins over JSON; TOML tables hold several materials."""
    root = pathlib.Path(__file__).resolve().parents[1]
    for f in sorted((root / 'UJ').glob('*.toml')):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            Umat, Jmat = P.read_UJ(f.stem, str(root / 'UJ'))
        assert Umat.shape == Jmat.shape == (5, 5) and np.allclose(Umat, Umat.T) and np.allclose(Jmat, Jmat.T)
        assert 'J. Phys. Soc. Jpn.' in out.getvalue()        # the reference is logged
        meta = tomllib.loads(f.read_text())
        assert meta['orbitals'] == ['dz2', 'dxz', 'dyz', 'dx2-y2', 'dxy']   # Wannier90 d order
        assert Umat[1, 1] == Umat[2, 2]                       # xz/yz degenerate
    assert len(list((root / 'UJ').glob('*.toml'))) == 6
    # a .toml next to a .json of the same name is the one read
    (tmp_path / 'X.json').write_text('{"U": [9.0], "J": [0.0]}')
    (tmp_path / 'X.toml').write_text('U = [[1.0]]\nJ = [[0.0]]  # comment\n')
    assert P.read_UJ('X', str(tmp_path))[0][0, 0] == 1.0
    # multi-material TOML file (tables), also given by its own path as dirname
    multi = tmp_path / 'sets.toml'
    multi.write_text('# two sets\n[A]\nU = [1.0, 0.6, 0.6, 1.0]\nJ = [[0.0, 0.2], [0.2, 0.0]]\n'
                     '[B]\nsource = "test"\nU = [[2.0]]\nJ = [[0.0]]\n')
    UA, JA = P.read_UJ('A', str(multi))
    assert np.array_equal(UA, [[1.0, 0.6], [0.6, 1.0]]) and np.array_equal(JA, [[0.0, 0.2], [0.2, 0.0]])
    assert P.read_UJ('B', str(tmp_path / 'sets'))[0][0, 0] == 2.0
    # an 'orbitals' list that does not match Norb is an error
    (tmp_path / 'Bad.toml').write_text('orbitals = ["a", "b", "c"]\nU = [[1.0, 0.0], [0.0, 1.0]]\nJ = [[0.0, 0.0], [0.0, 0.0]]\n')
    try:
        P.read_UJ('Bad', str(tmp_path))
    except ValueError:
        pass
    else:
        raise AssertionError('orbitals of the wrong length were accepted')


def test_expand_UJ_sites_replicates_one_site_on_every_site():
    """A stored one-site U/J set fills the on-site blocks of a multi-site hamiltonian."""
    root = pathlib.Path(__file__).resolve().parents[1]
    Umat, Jmat = P.read_UJ('FeSe', str(root / 'UJ'))
    # 2-Fe (10-orbital) model: the 5-orbital set goes on both sites, inter-site blocks stay 0
    Uex, Jex = P.expand_UJ_sites(Umat, Jmat, 10, [5, 5])
    assert Uex.shape == Jex.shape == (10, 10)
    assert Uex.dtype == np.float64 and Uex.flags['F_CONTIGUOUS']
    for n0 in (0, 5):
        assert np.array_equal(Uex[n0:n0 + 5, n0:n0 + 5], Umat)
        assert np.array_equal(Jex[n0:n0 + 5, n0:n0 + 5], Jmat)
    mask = P.site_block_mask(10, [5, 5])
    assert not Uex[~mask].any() and not Jex[~mask].any()
    assert np.array_equal(mask, np.array([[i // 5 == j // 5 for j in range(10)] for i in range(10)]))
    # the vertex only reads the on-site pairs, so it is the 5-orbital one repeated per site
    olist, site = P.get_chi_orb_list(10, [5, 5])
    Smat, Cmat = F.gen_SCmatrix_orb(olist, site, Uex, Jex)
    olist1, site1 = P.get_chi_orb_list(5, [5])
    Smat1, Cmat1 = F.gen_SCmatrix_orb(olist1, site1, Umat, Jmat)
    assert np.allclose(Smat[:25, :25], Smat1) and np.allclose(Smat[25:, 25:], Smat1)
    assert np.allclose(Cmat[:25, :25], Cmat1) and np.allclose(Cmat[25:, 25:], Cmat1)
    # an already global-sized matrix is passed through, a mismatching one is an error
    assert np.array_equal(P.expand_UJ_sites(Uex, Jex, 10, [5, 5])[0], Uex)
    for args in (((Umat, Jmat, 10, [1]), ), ((Umat, Jmat, 11, [6, 5]), ), ((Umat[:, :4], Jmat[:, :4], 10, [5, 5]), )):
        try:
            P.expand_UJ_sites(*args[0])
        except ValueError:
            continue
        raise AssertionError(f'expand_UJ_sites{args[0][2:]} should raise ValueError')


# --------------------------------------------------------------------------- #
#  RPA susceptibility algebra
# --------------------------------------------------------------------------- #
def test_scalar_rpa_chis_matches_closed_form():
    """For one orbital, chi_s = chi0 / (1 - U chi0)."""
    chi0 = np.array([[[0.20 + 0.10j]], [[0.05 + 0.02j]]], dtype=np.complex128)
    U = 1.2
    Smat = np.array([[U]], dtype=np.float64)
    chis = F.get_chis(chi0, Smat)
    expected = chi0[:, 0, 0] / (1.0 - U * chi0[:, 0, 0])
    assert chis.shape == chi0.shape
    assert np.allclose(chis[:, 0, 0], expected)


def test_chis_chic_reduce_to_bare_chi_when_vertices_are_zero():
    """With S=C=0, RPA spin/charge susceptibilities equal the bare chi0."""
    chi = np.zeros((2, 2, 1, 3), dtype=np.complex128)
    chi[:, :, 0, 0] = np.array([[0.10, 0.02j], [-0.02j, 0.20]])
    chi[:, :, 0, 1] = np.array([[0.05, 0.01], [0.03, 0.04]])
    Smat = np.zeros((2, 2), dtype=np.float64)
    Cmat = np.zeros((2, 2), dtype=np.float64)
    chis, chic = F.get_chis_chic(chi, Smat, Cmat)
    assert chis.shape == (2, 2, 3)
    assert chic.shape == (2, 2, 3)
    assert np.allclose(chis, chi[:, :, 0, :])
    assert np.allclose(chic, chi[:, :, 0, :])


# --------------------------------------------------------------------------- #
#  Green function / chi0 / FLEX vertex kernels
# --------------------------------------------------------------------------- #
def test_green0_noninteracting_inverse_for_one_orbital():
    """G0(k,iw) should be 1 / (iw_n + mu - eps_k) for a one-orbital model."""
    st = _tiny_one_orbital_model(Nw=5, temp=0.07)
    eig = st['eig'][:, 0]
    G = st['Gk'][0, 0]
    wn = (2 * np.arange(st['Nw']) + 1) * np.pi * st['temp']
    expected = 1.0 / (1j * wn[:, None] - eig[None, :])
    assert np.allclose(G, expected)


def test_chi0_convolution_matches_get_chi0_without_interaction():
    """The FLEX chi0 path and the standalone convolution helper should agree at U=J=0."""
    st = _tiny_one_orbital_model()
    with _silence_stdout():
        chi, stoner = F.get_chi0(
            st['Smat'], st['Cmat'], st['Gk'], st['olist'], st['kmap'], st['invk'],
            st['temp'], st['Nx'], st['Ny'], st['Nz'],
        )
    chi_conv = F.get_chi0_conv(
        st['Gk'], st['kmap'], st['invk'], st['olist'], st['temp'], st['Nx'], st['Ny'], st['Nz']
    )
    assert chi.shape == (1, 1, st['Nw'], len(st['klist']))
    assert np.isfinite(stoner)
    assert abs(stoner) < 1e-12
    assert np.allclose(chi, chi_conv)


def test_flex_vertex_zero_interaction_returns_zero():
    """FLEX self-energy vertex V_sigma must vanish when S=C=0."""
    chi = np.ones((3, 2, 1, 1), dtype=np.complex128) * (0.2 + 0.1j)
    Smat = np.zeros((1, 1), dtype=np.float64)
    Cmat = np.zeros((1, 1), dtype=np.float64)
    vsigma = F.get_Vsigma_nosoc_flex(chi.copy(), Smat, Cmat)
    assert vsigma.shape == chi.shape
    assert np.allclose(vsigma, 0.0)


def _soc_model(Nx=8, Ny=8, Nz=1, Nw=8, temp=0.05, U=0.8, J=0.1):
    """Spin-resolved model for the SOC RPA/FLEX/Eliashberg smoke tests.

    Built from inputs/square_2orb_soc.hop rather than a hand-written Hamiltonian: the
    SOC entry points index slist/invs on the FORTRAN side (1-based, spin labelled
    +1/-1) and take the parity list from get_plist, so a hand-rolled model that
    gets any of those conventions wrong segfaults or silently returns NaN instead
    of exercising the code.  The conventions below mirror main.py exactly.
    """
    root = pathlib.Path(__file__).resolve().parent.parent
    rvec, ham_r, Norb, _ = P.import_hoppings(str(root / 'inputs' / 'square_2orb_soc.hop'), 1)
    klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, Nz)
    eig, uni = F.get_eig(F.gen_ham(klist, ham_r, rvec))
    mu = P.calc_mu(eig, len(klist), fill=Norb/2.0, temp=temp)
    Gk = F.gen_Green0(eig, uni, mu=mu, temp=temp, Nw=Nw)
    slist = np.ones(Norb, dtype=np.int64)
    slist[(Norb + 1)//2:] = -1                                    # up-spin majority, as in main.py
    invs = np.concatenate([np.arange((Norb + 1)//2, Norb), np.arange((Norb + 1)//2)]) + 1
    olist, site = P.get_chi_orb_list(Norb, [Norb])
    Vmat = F.gen_Vmatrix(olist, slist, site, invs, U=U, J=J)
    return dict(rvec=rvec, ham_r=ham_r, Norb=Norb, klist=klist, kmap=kmap, invk=invk,
                eig=eig, uni=uni, Gk=Gk, slist=slist, invs=invs, olist=olist, site=site,
                Vmat=Vmat, plist=F.get_plist(rvec, ham_r),
                Nx=Nx, Ny=Ny, Nz=Nz, Nw=Nw, temp=temp)


# --------------------------------------------------------------------------- #
#  linearized / nonlinear Eliashberg smoke tests
# --------------------------------------------------------------------------- #
def test_linearized_eliashberg_zero_interaction_has_zero_lambda_and_finite_gap():
    """At S=C=0, the linearized Eliashberg eigenvalue should be zero and finite arrays returned."""
    st = _tiny_one_orbital_model()
    with _silence_stdout():
        chi, _ = F.get_chi0(
            st['Smat'], st['Cmat'], st['Gk'], st['olist'], st['kmap'], st['invk'],
            st['temp'], st['Nx'], st['Ny'], st['Nz'],
        )
        init_delta = P.get_initial_gap(st['klist'], 1, 0)
        gap, lam = F.linearized_eliashberg(
            chi, st['Gk'], st['uni'], init_delta, st['Smat'], st['Cmat'],
            st['olist'], st['plist'], st['kmap'], st['invk'],
            st['Nx'], st['Ny'], st['Nz'], st['temp'], gap_sym=0,
            itemax=3, arnoldi_m=2,
        )
    assert gap.shape == (1, 1, st['Nw'], len(st['klist']))
    assert np.isfinite(lam)
    assert abs(lam) < 1e-12
    assert np.isfinite(gap).all()


def test_linearized_eliashberg_arnoldi_converges_independently_of_krylov_size():
    """The shared Arnoldi (eliash_krylov) must return the CONVERGED leading eigenvalue of the
    seeded symmetry for any Krylov dimension: it restarts (Krylov-Schur) until the Ritz
    residual is below eps.  A single fixed m=10 space used to leave lambda off by ~1% here,
    and the unconverged value even changed with the OpenMP thread count."""
    import _tools as T
    st = T.two_orbital_square(Nx=12, Ny=12, Nw=64, temp=0.05, mu=-0.5, U=1.2, J=0.15)
    with _silence_stdout():
        chi0, _ = F.get_chi0(st['Smat'], st['Cmat'], st['Gk'], st['olist'], st['kmap'], st['invk'],
                             st['temp'], st['Nx'], st['Ny'], st['Nz'])
        init = P.get_initial_gap(st['klist'], 2, 1)
        lams = []
        for m in (6, 10, 30):
            _, lam = F.linearized_eliashberg(
                chi0.copy(), st['Gk'], st['uni'], init, st['Smat'], st['Cmat'], st['olist'], st['plist'],
                st['kmap'], st['invk'], st['Nx'], st['Ny'], st['Nz'], st['temp'], gap_sym=1,
                eps=1.0e-8, arnoldi_m=m)
            lams.append(lam)
    assert np.isfinite(lams).all() and lams[0] > 0
    assert np.allclose(lams, lams[-1], rtol=1e-6), lams


def _c4_square(ty, N=16, temp=0.05, mu=-0.4, U=1.6, g2=0.1, w0=0.1, Nw=64, op='c4'):
    """One-band square lattice (t_x = 1, t_y = ty) with Hubbard U (spin fluctuations: d-wave)
    plus a k-independent phonon-like attraction (s-wave), tuned so that both channels are
    positive and close; ty != 1 breaks C4 and mixes them."""
    rvec = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]], dtype=np.float64)
    ham_r = np.zeros((5, 1, 1), dtype=np.complex128)
    ham_r[1:3, 0, 0], ham_r[3:5, 0, 0] = -1.0, -ty
    klist, kmap, invk = F.gen_irr_k_TRS(N, N, 1)
    eig, uni = F.get_eig(F.gen_ham(klist, ham_r, rvec))
    Gk = F.gen_Green0(eig, uni, mu=mu, temp=temp, Nw=Nw)
    olist, site = P.get_chi_orb_list(1, [1])
    Smat, Cmat = F.gen_SCmatrix(olist, site, U=U, J=0.0)
    vj = P.boson_frequencies(temp, Nw)
    vph = (-g2*2*w0/(vj**2+w0**2))[None, None, :]
    c4 = P.c4_kmap(kmap, N, N, 1, np.eye(3), op=op)

    def solve(seed, parity):
        with _silence_stdout():
            chi, _ = F.get_chi0(Smat, Cmat, Gk, olist, kmap, invk, temp, N, N, 1)
            d, lam = F.linearized_eliashberg(chi, Gk, uni, P.get_initial_gap(klist, 1, seed), Smat, Cmat, olist,
                                             np.ones(1), kmap, invk, N, N, 1, temp, seed, eps=1e-10, vph=vph,
                                             c4_map=(c4 if parity else None), c4_parity=parity)
        t = d[0, 0, 0, :][invk[:, 0]-1]                # Tr Delta(k, iw_0) on the full mesh
        even, odd = np.sum(np.abs(t+t[c4])**2), np.sum(np.abs(t-t[c4])**2)
        return lam, even/(even+odd)
    return solve


def test_linearized_eliashberg_c4_branch_test_picks_the_requested_channel():
    """c4_parity selects the largest eigenvalue of the C4-even (A1g) or -odd (B1g) branch.  With
    C4 broken (t_y = 1.03) the two channels are one representation, so the plain solver returns
    whichever is larger, from any seed; the branch test returns the other one on request.  In the
    exactly symmetric model (t_y = 1) it reproduces the channel the seed already lives in."""
    solve = _c4_square(1.03)
    l0, e0 = solve(0, 0)                              # leading: the s-like (C4-even) solution
    lp, ep = solve(0, +1)
    lm, em = solve(0, -1)
    assert e0 > 0.8 and abs(lp-l0) < 1e-8*l0 and ep > 0.8
    assert 0 < lm < l0 - 1e-3 and em < 0.5            # the d-like branch, below the leading one
    solve = _c4_square(1.0)
    ls, es = solve(0, 0)                              # exact C4: s seed stays A1g, d seed B1g
    ld, ed = solve(1, 0)
    assert es > 1-1e-12 and ed < 1e-12 and ld > ls > 0
    assert abs(solve(0, +1)[0]-ls) < 1e-8*ls and abs(solve(1, -1)[0]-ld) < 1e-8*ld


def test_mirror_branch_test_picks_the_dxy_like_channel():
    """op='mx' (k_x -> -k_x) instead of C4: B2g/A2g are odd, A1g/B1g even.  The rectangular model
    (t_y = 1.03) keeps that mirror exactly, so a dxy seed with parity -1 returns a pure mirror-odd
    solution below the leading (mirror-even) one, which the plain solver returns from that seed."""
    solve = _c4_square(1.03, op='mx')
    l0, e0 = solve(3, 0)
    lm, em = solve(3, -1)
    assert e0 > 1-1e-8 and 0 < lm < l0 - 1e-3 and em < 1e-8


def test_triplet_mirror_branches_and_reported_weights(tmp_path):
    """A mixed px + py seed reaches both mirror branches of the rectangular model."""
    from unittest.mock import patch
    from libs.plibs import _response

    n, nw, temp = 16, 32, 0.05
    st = _tiny_one_orbital_model(Nx=n, Ny=n, Nw=nw, temp=temp)
    st['ham_r'][3:, 0, 0] = -1.03
    k = st['klist']
    seed = (np.sin(2*np.pi*k[:, 0]) + np.sin(2*np.pi*k[:, 1]))[None, :]
    mirror = P.c4_kmap(st['kmap'], n, n, 1, np.eye(3), op='mx')
    with contextlib.chdir(tmp_path), patch.object(_response, 'get_initial_gap', return_value=seed):
        for parity in (-1, 1):
            report = io.StringIO()
            with contextlib.redirect_stdout(report):
                P.calc_lin_eliashberg_eq(
                    n, n, 1, nw, st['ham_r'], [], st['rvec'], st['olist'], st['site'], st['plist'],
                    mu=-0.4, temp=temp, gap_sym=-1, sw_self=False, orb_dep=False, U=1.6, J=0.0, fill=0.4,
                    sw_from_file=False, sw_out_self=True, sw_in_self=False, c4_parity=parity,
                    avec=np.eye(3), branch_op='mx')
            gap = np.load('gap.npy')[:, :, :1, :]
            t = F.remap_gap(gap, st['plist'], st['invk'], -1)[0, 0, 0]
            even = np.linalg.norm(t + t[mirror])**2
            odd = np.linalg.norm(t - t[mirror])**2
            expected = np.array([even, odd]) / (even + odd)
            assert expected[0 if parity == 1 else 1] > 1 - 1e-8
            line = next(s for s in report.getvalue().splitlines() if 'mx even/odd weight' in s)
            weights = [float(value) for value in line.split()[-2:]]
            assert np.allclose(weights, expected, rtol=0, atol=1e-6)


def test_c4_kmap_needs_a_c4_invariant_mesh():
    """In a body-centred cell only Nx = Ny = Nz maps the mesh onto itself under C4 (32x32x16 does
    not); c4_kmap must refuse such a mesh rather than return a wrong map."""
    avec, _ = P.get_ptv(np.array([3.825, 3.825, 13.78]), np.array([90., 90., 90.]), 2)
    _, kmap, _ = F.gen_irr_k_TRS(6, 6, 6)
    c4 = P.c4_kmap(kmap, 6, 6, 6, avec)
    assert np.array_equal(c4[c4[c4[c4]]], np.arange(len(c4))) and np.any(c4[c4] != np.arange(len(c4)))
    mx = P.c4_kmap(kmap, 6, 6, 6, avec, op='mx')                  # mirror: an involution, and C4 mx C4 = mx
    assert np.array_equal(mx[mx], np.arange(len(mx))) and np.any(mx != np.arange(len(mx)))
    assert np.array_equal(c4[mx[c4]], mx)
    _, kmap, _ = F.gen_irr_k_TRS(8, 8, 4)
    try:
        P.c4_kmap(kmap, 8, 8, 4, avec)
    except ValueError:
        pass
    else:
        raise AssertionError('c4_kmap accepted a mesh that is not C4 invariant')


def test_nonlinear_eliashberg_zero_seed_and_zero_interaction_stays_zero():
    """The nonlinear FLEX-Eliashberg kernel should preserve the trivial zero-gap solution at S=C=0."""
    st = _tiny_one_orbital_model(Nw=3)
    delta0 = np.zeros((1, 1, st['Nw'], len(st['klist'])), dtype=np.complex128)
    with _silence_stdout():
        delta, sigmak = F.nonlinear_eliashberg(
            delta0, st['Gk'], st['hamk'], st['Smat'], st['Cmat'], st['olist'], st['plist'],
            st['kmap'], st['invk'], mu=0.0, temp=st['temp'], gap_sym=0,
            Nx=st['Nx'], Ny=st['Ny'], Nz=st['Nz'],
            sw_sigma=False, sw_Vconst=True, eps=1e-6, itemax=2, m_diis=1,
            gap_min=0.0, sw_amp_newton=False,
        )
    assert delta.shape == delta0.shape
    assert sigmak.shape == delta0.shape
    assert np.allclose(delta, 0.0)
    assert np.allclose(sigmak, 0.0)


def test_nonlinear_eliashberg_sc_green_function_is_the_nambu_solution():
    """At U = 0 one iteration leaves Delta = 0.7 Delta_seed (linear mixing pp=0.3 of Delta_new = 0) and rebuilds G from
    it: the SC normal Green's function must be the Nambu one, G = -(iw + xi)/(w^2 + xi^2 + |Delta|^2), also for
    |Delta| >> pi T (where the former G = G0(1 + Delta F^+) sub-iteration with the previous F was off)."""
    import _tools as T
    st = T.one_orbital_square(Nx=8, Ny=8, Nw=16, temp=0.01, mu=-0.3)
    d0 = 0.2
    Gk = np.ascontiguousarray(st['Gk'].copy())
    delta0 = np.full((1, 1, st['Nw'], len(st['klist'])), d0, dtype=np.complex128)
    with _silence_stdout():
        F.nonlinear_eliashberg(delta0, Gk, st['hamk'], st['Smat'], st['Cmat'], st['olist'], st['plist'],
                               st['kmap'], st['invk'], mu=st['mu'], temp=st['temp'], gap_sym=0,
                               Nx=8, Ny=8, Nz=1, sw_sigma=False, sw_Vconst=True, eps=1e-14, itemax=1,
                               m_diis=1, gap_min=0.0, sw_amp_newton=False)
    w = (2*np.arange(st['Nw'])+1)*np.pi*st['temp']
    xi = st['eig'][:, 0]-st['mu']
    d = 0.7*d0
    ref = -(1j*w[:, None]+xi[None, :])/(w[:, None]**2+xi[None, :]**2+d**2)
    assert np.abs(Gk[0, 0]-ref).max() < 1e-12*np.abs(ref).max()


def test_nonlinear_eliashberg_raises_on_a_non_finite_gap():
    """A NaN entering the loop (here one element of G) must stop it as diverged and raise, not run to itemax or pass
    as converged: maxval skips NaN elements, so the residual alone does not see it."""
    import _tools as T
    st = T.one_orbital_square(Nx=8, Ny=8, Nw=16, temp=0.05, mu=-0.3, U=1.0)
    Gk = np.ascontiguousarray(st['Gk'].copy())
    Gk[0, 0, 0, 3] = np.nan
    delta0 = np.full((1, 1, st['Nw'], len(st['klist'])), 0.05, dtype=np.complex128)
    with _silence_stdout():
        T.assert_raises(RuntimeError, F.nonlinear_eliashberg, delta0, Gk, st['hamk'], st['Smat'], st['Cmat'],
                        st['olist'], st['plist'], st['kmap'], st['invk'], mu=st['mu'], temp=st['temp'], gap_sym=0,
                        Nx=8, Ny=8, Nz=1, sw_sigma=False, sw_Vconst=True, eps=1e-14, itemax=5, m_diis=1,
                        gap_min=0.0, sw_amp_newton=False)


# --------------------------------------------------------------------------- #
#  high-level calc helpers
# --------------------------------------------------------------------------- #
def test_output_gap_function_writes_expected_one_orbital_file(tmp_path):
    """The gap-output helper should write the one-orbital gap in kmap order."""
    st = _tiny_one_orbital_model(Nw=2)
    gap = np.ones((1, 1, st['Nw'], len(st['klist'])), dtype=np.complex128) * (0.3 + 0.1j)
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        with _silence_stdout():
            ret = P.output_gap_function(
                st['invk'], st['kmap'], gap, st['uni'], st['plist'], gap_sym=0, Nx=st['Nx'], sw_orb=False
            )
        out = pathlib.Path('gap_11.dat')
        assert ret == 0
        assert out.exists()
        text = out.read_text()
    finally:
        os.chdir(old)
    assert '3.00000000e-01' in text
    assert '1.00000000e-01' in text


# --------------------------------------------------------------------------- #
#  tail-corrected chi0 (get_chi0_tail / chi0_tail_impl)
# --------------------------------------------------------------------------- #
def _lindhard_setup(Nx=8, Ny=8, temp=0.04, mu=0.3):
    """One-orbital model + exact Matsubara Lindhard chi0 on all irreducible q."""
    rvec = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]], dtype=np.float64)
    ham_r = np.array([[[0.0]], [[-1.0]], [[-1.0]], [[-0.5]], [[-0.5]]], dtype=np.complex128)
    klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, 1)
    hamk = F.gen_ham(klist, ham_r, rvec)
    eig, uni = F.get_eig(hamk)
    olist, site = P.get_chi_orb_list(1, [1])
    Smat, Cmat = F.gen_SCmatrix(olist, site, U=1.0, J=0.0)
    ix, iy = np.meshgrid(np.arange(Nx), np.arange(Ny), indexing='ij')
    kf = np.stack([ix.ravel()/Nx, iy.ravel()/Ny, np.zeros(Nx*Ny)], axis=1)
    epsg = F.gen_ham(kf, ham_r, rvec)[:, 0, 0].real.reshape(Nx, Ny)
    beta = 1.0/temp
    x = beta*(epsg-mu)
    fg = np.where(x > 0, np.exp(-x)/(1+np.exp(-x)), 1/(1+np.exp(x)))

    def chi_exact(mlist):
        out = np.zeros((len(klist), len(mlist)), dtype=complex)
        for iq, q in enumerate(klist):
            iqx = int(round(q[0]*Nx)) % Nx
            iqy = int(round(q[1]*Ny)) % Ny
            eq = np.roll(np.roll(epsg, -iqx, axis=0), -iqy, axis=1)
            fq = np.roll(np.roll(fg, -iqx, axis=0), -iqy, axis=1)
            for jm, m in enumerate(mlist):
                de = 2j*np.pi*m*temp + epsg - eq
                deg = (m == 0) & (np.abs(epsg-eq) < 1e-9)
                safe = np.where(np.abs(de) < 1e-30, 1.0, de)
                out[iq, jm] = np.where(deg, fg*(1-fg)/temp, (fq-fg)/safe).mean()
        return out

    def G0(Nw):
        wl = (2*np.arange(Nw)+1)*np.pi*temp
        G = 1.0/((mu+1j*wl)[None, :] - eig[:, 0][:, None])
        return np.ascontiguousarray(G.T[None, None, :, :])

    return dict(Nx=Nx, Ny=Ny, temp=temp, mu=mu, klist=klist, kmap=kmap, invk=invk,
                hamk=hamk, eig=eig, uni=uni, olist=olist, Smat=Smat, Cmat=Cmat,
                chi_exact=chi_exact, G0=G0)


def test_chi0_tail_matches_lindhard_and_converges_second_order():
    """chi0_tail = conv[G]-conv[G0]+analytic tau reference: against the exact
    Matsubara Lindhard function the sharp-cutoff conv error falls ~1/Nw while the
    tail-corrected error falls ~1/Nw^2 (and is much smaller at fixed Nw)."""
    st = _lindhard_setup()
    mlist = [0, 1, 2, 3]
    ex = st['chi_exact'](mlist)
    errs = {}
    for Nw in (32, 128):
        G = st['G0'](Nw)
        with _silence_stdout():
            co, _ = F.get_chi0(st['Smat'], st['Cmat'], G, st['olist'], st['kmap'],
                               st['invk'], st['temp'], st['Nx'], st['Ny'], 1)
            cn, _ = F.get_chi0_tail(st['Smat'], st['Cmat'], G, st['eig'], st['uni'],
                                    st['olist'], st['kmap'], st['invk'], st['mu'],
                                    st['temp'], st['Nx'], st['Ny'], 1)
        eo = max(np.abs(co[0, 0, m, :]-ex[:, jm]).max() for jm, m in enumerate(mlist))
        en = max(np.abs(cn[0, 0, m, :]-ex[:, jm]).max() for jm, m in enumerate(mlist))
        errs[Nw] = (eo, en)
    # first vs second order: quadrupling Nw gains ~4x (old) vs ~16x (new)
    gain_old = errs[32][0]/errs[128][0]
    gain_new = errs[32][1]/errs[128][1]
    assert 2.5 < gain_old < 7.0
    assert gain_new > 9.0
    # at Nw=128 the corrected chi0 is clearly more accurate
    assert errs[128][1] < 0.35*errs[128][0]


def test_chi0_tail_exact_at_q0_and_reduces_to_conv_api():
    """At q=0, nu=0 the reference bubble tau product is constant in tau, so the
    tail-corrected chi0(0,0) equals sum f(1-f)/T to machine precision; the plain
    get_chi0_conv wrapper (refactored over chi0_conv_acc) stays consistent with
    get_chi0."""
    st = _lindhard_setup()
    Nw = 32
    G = st['G0'](Nw)
    with _silence_stdout():
        cn, _ = F.get_chi0_tail(st['Smat'], st['Cmat'], G, st['eig'], st['uni'],
                                st['olist'], st['kmap'], st['invk'], st['mu'],
                                st['temp'], st['Nx'], st['Ny'], 1)
        co, _ = F.get_chi0(st['Smat'], st['Cmat'], G, st['olist'], st['kmap'],
                           st['invk'], st['temp'], st['Nx'], st['Ny'], 1)
        chi_conv = F.get_chi0_conv(G, st['kmap'], st['invk'], st['olist'],
                                   st['temp'], st['Nx'], st['Ny'], 1)
    ex0 = st['chi_exact']([0])[0, 0]              # q index 0 = Gamma
    assert abs(cn[0, 0, 0, 0] - ex0) < 1e-10
    assert np.allclose(co, chi_conv, atol=1e-12)


def test_mkself_sw_tail_smoke():
    """FLEX loop with the tail-corrected chi0 branch converges and returns a
    finite self-energy close to (but corrected from) the sharp-cutoff one."""
    m = _tiny_one_orbital_model(Nx=4, Ny=4, Nw=16, temp=0.1)
    Smat, Cmat = F.gen_SCmatrix(m['olist'], m['site'], U=1.0, J=0.0)
    with _silence_stdout():
        sg1, mu1 = F.mkself(Smat, Cmat, m['kmap'], m['invk'], m['olist'], m['hamk'],
                            m['eig'], m['uni'], 0.0, 0.8, m['temp'], m['Nw'],
                            m['Nx'], m['Ny'], m['Nz'], False, False, sw_tail=False)
        sg2, mu2 = F.mkself(Smat, Cmat, m['kmap'], m['invk'], m['olist'], m['hamk'],
                            m['eig'], m['uni'], 0.0, 0.8, m['temp'], m['Nw'],
                            m['Nx'], m['Ny'], m['Nz'], False, False, sw_tail=True)
    assert np.isfinite(sg2).all()
    smax = np.abs(sg1).max()
    assert smax > 0
    assert np.abs(sg1-sg2).max() < 0.6*smax    # a correction, not a different answer


def test_mkself_soc_reproduces_the_nosoc_selfenergy():
    """The SOC FLEX self-energy vertex needs the second-order double-counting subtraction that the
    no-SOC vertex has always had: the RPA matrix series reaches that diagram through two spin
    channels, and get_V_soc_flex keeps both unless told otherwise (its sw_dcsub argument is what
    selects the self-energy channel over the pairing one, where there is no double counting).
    Without the subtraction Sigma came out too large by a factor set by the interaction structure
    (2x for one orbital, 1.5x for two orbitals at J=0).  A spinful model with no SOC must therefore
    reproduce mkself exactly, here also at U=0.5 so the agreement is not just second order."""
    import _tools as T
    N, Nw, temp, fill = 4, 8, 0.1, 0.8
    m = T.one_orbital_square(Nx=N, Ny=N, Nw=Nw, temp=temp, mu=0.0, tx=1.0, ty=1.0)
    ham2, _, slist, invs = P.spin_double_model(m['ham_r'], [])
    ol2, site2 = P.spin_double_chiolist(m['olist'], m['site'], 1)
    e2, u2 = P.get_eigs(m['klist'], ham2, [], m['rvec'])
    h2 = np.ascontiguousarray(np.array([u.conj().T @ np.diag(e) @ u for e, u in zip(e2, u2)]))
    for U in (0.05, 0.5):
        Smat, Cmat = F.gen_SCmatrix(m['olist'], m['site'], U=U, J=0.0)
        Vmat = F.gen_Vmatrix(ol2, slist, site2, invs, U, 0.0)
        with _silence_stdout():
            a, mua = F.mkself(Smat, Cmat, m['kmap'], m['invk'], m['olist'], m['hamk'], m['eig'],
                              m['uni'], 0.0, fill, temp, Nw, N, N, 1, False, False,
                              eps=1e-10, scf_loop=400)
            b, mub = F.mkself_soc(Vmat, m['kmap'], m['invk'], invs, ol2, slist, h2, e2, u2, 0.0,
                                  2*fill, temp, Nw, N, N, 1, False, False, eps=1e-10, scf_loop=400)
        assert np.abs(b[:1, :1] - a).max() < 1e-9*np.abs(a).max(), U
        assert abs(mub - mua) < 1e-9, U
        assert np.abs(b[0, 1]).max() == 0.0 and np.abs(b[1, 0]).max() == 0.0   # no spin flip
        assert np.abs(b[0, 0] - b[1, 1]).max() < 1e-12*np.abs(b).max()         # up-up = down-down


def test_regrid_sigma_bin_roundtrip_and_reseed(tmp_path):
    """plibs.regrid_sigma_bin (T-annealing helper): the scipy reader/writer is
    binary-compatible with io_sigma, an identity re-grid reproduces the stored
    sigma exactly at every kept frequency (the dropped last point carries the
    wrap-around artifact), the result is causal, and a re-gridded seed with
    changed (T, Nw) is accepted by mkself via sw_in."""
    import scipy.io as scio
    m = _tiny_one_orbital_model(Nx=4, Ny=4, Nw=32, temp=0.1)
    Smat, Cmat = F.gen_SCmatrix(m['olist'], m['site'], U=1.0, J=0.0)

    def run_mkself(temp, Nw, sw_out, sw_in):
        return F.mkself(Smat, Cmat, m['kmap'], m['invk'], m['olist'], m['hamk'],
                        m['eig'], m['uni'], 0.0, 0.8, temp, Nw,
                        m['Nx'], m['Ny'], m['Nz'], sw_out, sw_in, eps=1.0e-6)

    def read_sigma_bin(Nw):
        with scio.FortranFile('sigma.bin', 'r') as f:
            f.read_record(np.float64)
            f.read_record(np.float64)
            return f.read_record(np.complex128).reshape((-1, Nw, 1, 1), order='F')

    olddir = os.getcwd()
    os.chdir(tmp_path)
    try:
        with _silence_stdout():
            run_mkself(0.1, 32, sw_out=True, sw_in=False)
            orig = read_sigma_bin(32)
            # temp_old/Norb/Nw_old are auto-detected from the metadata footer
            Nk, Nw2 = P.regrid_sigma_bin(temp_new=0.1)
            new = read_sigma_bin(32)
        assert (Nk, Nw2) == (orig.shape[0], 32)
        # spline is exact on the kept nodes; only the dropped last point changes
        assert np.abs(new[:, :31] - orig[:, :31]).max() < 1e-10
        assert (new[:, :, 0, 0].imag <= 1e-12).all()          # causality
        # explicit values contradicting the footer must be rejected
        try:
            with _silence_stdout():
                P.regrid_sigma_bin(0.1, 0.1, Norb=1, Nw_old=16)
            raise AssertionError("wrong Nw_old must be rejected by the footer check")
        except ValueError:
            pass
        # cool + enlarge Nw (impossible with raw reuse), index-map-like w_scale
        with _silence_stdout():
            run_mkself(0.1, 32, sw_out=True, sw_in=False)
            P.regrid_sigma_bin(temp_new=0.08, Nw_new=48, w_scale=0.1 / 0.08)
            sg, mu_s = run_mkself(0.08, 48, sw_out=False, sw_in=True)
        assert np.isfinite(sg).all() and np.isfinite(mu_s)
        assert np.abs(sg).max() > 0
    finally:
        os.chdir(olddir)


def test_auto_regrid_sigma_seed(tmp_path):
    """plibs._calc._auto_regrid_sigma_seed (sw_in_self helper): a sigma.bin
    seed whose footer Nw differs from the run's is re-gridded in place before
    mkself reads it; a matching Nw and a footer-less (old-format) file are
    left byte-identical."""
    import scipy.io as scio
    import libs.plibs._calc as PC
    m = _tiny_one_orbital_model(Nx=4, Ny=4, Nw=32, temp=0.1)
    Smat, Cmat = F.gen_SCmatrix(m['olist'], m['site'], U=1.0, J=0.0)

    def run_mkself(temp, Nw, sw_out, sw_in):
        return F.mkself(Smat, Cmat, m['kmap'], m['invk'], m['olist'], m['hamk'],
                        m['eig'], m['uni'], 0.0, 0.8, temp, Nw,
                        m['Nx'], m['Ny'], m['Nz'], sw_out, sw_in, eps=1.0e-6)

    olddir = os.getcwd()
    os.chdir(tmp_path)
    try:
        with _silence_stdout():
            run_mkself(0.1, 32, sw_out=True, sw_in=False)
        meta = PC._read_sigma_bin_meta()
        assert meta is not None
        temp0, Nw0, Norb0, Nk0 = meta
        assert (round(Nw0), round(Norb0)) == (32, 1) and abs(temp0 - 0.1) < 1e-12

        # matching Nw: the seed must not be touched
        before = pathlib.Path('sigma.bin').read_bytes()
        with _silence_stdout():
            PC._auto_regrid_sigma_seed(0.1, 32)
        assert pathlib.Path('sigma.bin').read_bytes() == before

        # Nw mismatch (cool + enlarge): re-gridded in place, footer updated,
        # and the seed is then accepted by mkself via sw_in
        with _silence_stdout():
            PC._auto_regrid_sigma_seed(0.08, 48)
        meta = PC._read_sigma_bin_meta()
        assert (round(meta[1]), round(meta[3])) == (48, round(Nk0))
        assert abs(meta[0] - 0.08) < 1e-12
        with _silence_stdout():
            sg, mu_s = run_mkself(0.08, 48, sw_out=False, sw_in=True)
        assert np.isfinite(sg).all() and np.isfinite(mu_s)
        assert np.abs(sg).max() > 0

        # footer-less (old io_sigma) file: meta is None and the file is left alone
        with scio.FortranFile('sigma.bin', 'r') as f:
            mu = f.read_record(np.float64)
            mu_old = f.read_record(np.float64)
            flat = f.read_record(np.complex128)
        with scio.FortranFile('sigma.bin', 'w') as f:
            f.write_record(mu)
            f.write_record(mu_old)
            f.write_record(flat)
        assert PC._read_sigma_bin_meta() is None
        before = pathlib.Path('sigma.bin').read_bytes()
        with _silence_stdout():
            PC._auto_regrid_sigma_seed(0.1, 64)
        assert pathlib.Path('sigma.bin').read_bytes() == before
    finally:
        os.chdir(olddir)


def test_flex_seed_is_checked_before_fortran_reads_it(tmp_path):
    """sw_in_self with no sigma.bin used to end the process inside io_sigma (a Fortran read
    error) and leave an empty sigma.bin behind; a seed from another k-mesh stopped it in the
    footer check.  Both are now Python exceptions raised before the Fortran reader runs."""
    m = _tiny_one_orbital_model()

    def flex(N, sw_out, sw_in):
        with T.silence():
            P.calc_flex(N, N, 1, 16, m['ham_r'], [], m['rvec'], 0.0, 0.1, m['olist'], m['site'], False,
                        1.0, 0.0, 0.5, sw_out, sw_in)

    olddir = os.getcwd()
    os.chdir(tmp_path)
    try:
        try:
            flex(4, False, True)
            raise AssertionError('a missing seed must raise')
        except FileNotFoundError:
            pass
        assert not os.path.exists('sigma.bin')
        flex(4, True, False)                    # a seed of the 4x4 mesh
        try:
            flex(6, False, True)
            raise AssertionError('a seed of another k-mesh must raise')
        except ValueError as err:
            assert 'Nk*Nw*Norb^2' in str(err)
        flex(4, False, True)                    # ... and is accepted on its own mesh
    finally:
        os.chdir(olddir)


def test_fortran_errors_raise_instead_of_stopping():
    """A kernel that cannot go on records the error and returns; the ctypes layer raises
    FortranError (it used to STOP, which ends the Python process).  This covers a serial
    exit (gen_imp_ham) and a failure inside an OpenMP loop (singular RPA denominator), and
    the error state must be cleared for the next call."""
    rvec = np.array([[1., 0., 0.], [-1., 0., 0.]])
    h = np.ones((2, 1, 1), dtype=np.complex128)
    rlist = np.array([[0., 0., 0.], [1., 0., 0.]])
    for call in (lambda: F.gen_imp_ham(rvec, h, h, h, rlist, np.array([0], dtype=np.int64)),
                 lambda: F.get_chis(np.full((3, 1, 1), 0.5, dtype=np.complex128), np.full((1, 1), 2.0))):
        try:
            with T.silence():
                call()
            raise AssertionError('the Fortran error was not raised')
        except F.FortranError:
            pass
    chis = F.get_chis(np.full((3, 1, 1), 0.25, dtype=np.complex128), np.full((1, 1), 2.0))
    assert np.allclose(chis, 0.25 / (1.0 - 0.5))


# --------------------------------------------------------------------------- #
#  real-frequency chi0 kernel: static limit and near-degenerate bands
#  (occ_factor in fmod.f90, used by calc_chi / irr_chi_sc)
# --------------------------------------------------------------------------- #
def _two_band_split_model(tp):
    """Two identical square-lattice bands hybridized on site by tp, so the pair is
    split by exactly 2*tp everywhere.  tp -> 0 must be a continuous limit."""
    rvec = np.array([[i, j, 0] for i in (-1, 0, 1) for j in (-1, 0, 1)], dtype=np.float64)
    ham_r = np.zeros((len(rvec), 2, 2), dtype=np.complex128)
    for n, r in enumerate(rvec):
        if abs(r[0]) + abs(r[1]) == 1:
            ham_r[n, 0, 0] = -1.0
            ham_r[n, 1, 1] = -1.0
        if abs(r[0]) + abs(r[1]) == 0:
            ham_r[n, 0, 1] = tp
            ham_r[n, 1, 0] = tp
    return rvec, ham_r


def test_static_chi0_is_real():
    """chi0(q, w=0) is a thermodynamic (real) response: idelta must not leak into
    it.  The old kernel divided by (e_m-e_l+i*idelta) even at w=0 and produced a
    spurious imaginary part."""
    rvec, ham_r = _two_band_split_model(0.3)
    Nk, klist = P.gen_klist(12, 12, 1, sw_pp=False)
    eig, uni = P.get_eigs(klist, ham_r, np.array([]), rvec)
    ff = F.get_ffermi(eig, -0.2, 0.03)
    olist = np.array([[1, 1], [1, 2], [2, 1], [2, 2]], dtype=np.int64)
    for q in ([0., 0., 0.], [0.5, 0.5, 0.], [0.25, 0.5, 0.]):
        qs = F.get_qshift(klist, np.array(q))
        chi = F.get_chi_irr(uni, eig, ff, qs, olist, np.array([0.0]), 1.0e-3, 0.03)[0]
        assert np.abs(chi.imag).max() < 1e-12


def test_static_chi0_continuous_across_band_splitting():
    """A band pair split by less than idelta must keep its full -df/de weight.

    The old kernel treated |de| < 1e-9 as degenerate and everything above it with
    a 1/(de + i*idelta) denominator, so for 1e-9 < |de| < idelta the intra-band
    weight vanished and chi0(q=0, w=0) collapsed to exactly half its correct
    value.  Here the splitting is swept straight through that window."""
    Nk, klist = P.gen_klist(16, 16, 1, sw_pp=False)
    olist = np.array([[1, 1], [1, 2], [2, 1], [2, 2]], dtype=np.int64)
    temp, mu, idelta = 0.02, 0.0, 1.0e-3
    q, wl = np.zeros(3), np.array([0.0])
    vals = []
    for tp in (0.0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4):
        rvec, ham_r = _two_band_split_model(tp)
        eig, uni = P.get_eigs(klist, ham_r, np.array([]), rvec)
        ff = F.get_ffermi(eig, mu, temp)
        chi = F.get_chi_irr(uni, eig, ff, F.get_qshift(klist, q), olist, wl, idelta, temp)
        vals.append(chi[0, 0, 0].real)
    vals = np.array(vals)
    assert vals[0] > 0.0
    # every splitting far below T must reproduce the degenerate value
    assert np.abs(vals - vals[0]).max() < 1e-4 * vals[0]


def test_static_chi0_matches_exact_lindhard_one_orbital():
    """Single band: chi0(q,0) must equal the delta-free static Lindhard sum."""
    rvec = np.array([[i, j, 0] for i in (-1, 0, 1) for j in (-1, 0, 1)], dtype=np.float64)
    ham_r = np.zeros((len(rvec), 1, 1), dtype=np.complex128)
    for n, r in enumerate(rvec):
        if abs(r[0]) + abs(r[1]) == 1:
            ham_r[n, 0, 0] = -1.0
    Nk, klist = P.gen_klist(24, 24, 1, sw_pp=False)
    temp, mu = 0.03, -0.4
    eig, uni = P.get_eigs(klist, ham_r, np.array([]), rvec)
    ff = F.get_ffermi(eig, mu, temp)
    olist = np.array([[1, 1]], dtype=np.int64)
    for q in ([0., 0., 0.], [0.5, 0.5, 0.], [0.5, 0.0, 0.]):     # commensurate only
        qs = F.get_qshift(klist, np.array(q))
        got = F.get_chi_irr(uni, eig, ff, qs, olist, np.array([0.0]), 1.0e-3, temp)[0, 0, 0]
        kq = qs - 1
        de = eig[:, 0] - eig[kq, 0]
        big = np.abs(de) > 1e-9
        p = np.where(big, (ff[kq, 0] - ff[:, 0]) / np.where(big, de, 1.0),
                     ff[:, 0] * (1 - ff[:, 0]) / temp)
        assert abs(got.real - p.mean()) < 1e-7
        assert abs(got.imag) < 1e-12


def _complex_two_orbital(N=24):
    """Two-orbital square lattice whose H(k) is genuinely complex (time-reversal
    symmetric, H(-k) = H(k)*): the inter-orbital term i*0.4 sin kx + 0.2 cos ky.
    With real H(k) the BdG eigenvectors can be taken real and an eigenvector-phase
    (gauge) error in the SC bubble stays invisible -- this model exposes it."""
    Nk, klist = P.gen_klist(N, N, 1, sw_pp=False)
    kx, ky = 2 * np.pi * klist[:, 0], 2 * np.pi * klist[:, 1]
    hamk = np.zeros((Nk, 2, 2), dtype=np.complex128)
    hamk[:, 0, 0] = -2.0 * (np.cos(kx) + np.cos(ky))
    hamk[:, 1, 1] = -1.0 * (np.cos(kx) + np.cos(ky)) + 0.3
    hamk[:, 0, 1] = 0.4j * np.sin(kx) + 0.2 * np.cos(ky)
    hamk[:, 1, 0] = np.conj(hamk[:, 0, 1])
    olist, _ = P.get_chi_orb_list(2, [1])
    return Nk, klist, hamk, olist


def _sc_bubble(ub, eb, temp, qs, olist, wl, idelta):
    c = F.get_chi_irr_sc(ub, eb, F.get_ffermi(eb, 0.0, temp), qs, olist, wl, idelta, temp, False)
    return c[:, :, :, 0] + c[:, :, :, 1]


def test_chi0_sc_is_gauge_invariant_for_complex_hamiltonian():
    """Each BdG eigenvector carries an arbitrary phase from LAPACK; no susceptibility
    may depend on it.  The old F.F-dagger term paired h(l)p(l) without a conjugate,
    picked up exp(2i theta), and on a complex multi-orbital H(k) turned 1/T1T into
    gauge noise of either sign (negative at low T for the 000AsP model)."""
    Nk, klist, hamk, olist = _complex_two_orbital()
    mu, temp, idelta = -0.5, 0.01, 2.0e-3
    dk = np.broadcast_to(0.1 * np.eye(2, dtype=np.complex128), (Nk, 2, 2)).copy()
    eb, ub = F.get_eig(F.mkBdGhamk(hamk - mu * np.eye(2), dk))
    ph = np.exp(2j * np.pi * np.random.default_rng(3).random((Nk, 4)))
    ub2 = np.ascontiguousarray(ub * ph[:, :, None])               # ub[k, n, :] = state n
    wl = np.array([0.0, 1.0e-3])
    for q in ([0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.375, 0.125, 0.0]):
        qs = F.get_qshift(klist, np.array(q))
        a = _sc_bubble(ub, eb, temp, qs, olist, wl, idelta)
        b = _sc_bubble(ub2, eb, temp, qs, olist, wl, idelta)
        assert np.abs(a - b).max() < 1e-10 * np.abs(a).max()


def test_chi0_sc_complex_multiorbital_reduces_to_normal_state():
    """Delta -> 0 must give the normal-state chi0 element by element, also when H(k)
    is complex and the orbital pair order matters (the hole part swaps it)."""
    Nk, klist, hamk, olist = _complex_two_orbital()
    mu, temp, idelta = -0.5, 0.02, 2.0e-3
    eig, uni = F.get_eig(hamk)
    wl = np.array([0.0, 1.0e-3])
    dk = np.broadcast_to(1e-9 * np.eye(2, dtype=np.complex128), (Nk, 2, 2)).copy()
    eb, ub = F.get_eig(F.mkBdGhamk(hamk - mu * np.eye(2), dk))
    for q in ([0.25, 0.0, 0.0], [0.5, 0.5, 0.0]):
        qs = F.get_qshift(klist, np.array(q))
        normal = F.get_chi_irr(uni, eig, F.get_ffermi(eig, mu, temp), qs, olist, wl, idelta, temp)
        sc = _sc_bubble(ub, eb, temp, qs, olist, wl, idelta)
        assert np.abs(sc - normal).max() < 1e-6 * np.abs(normal).max()


def test_chi0_sc_singlet_spin_response_is_yosida_suppressed_complex_multiorbital():
    """A full s-wave gap far above T must suppress the uniform static spin response
    (Yosida) on a complex multi-orbital H(k) too, and the dynamic q-summed response
    at w0 << 2Delta must be small and non-negative (it is a relaxation rate)."""
    Nk, klist, hamk, olist = _complex_two_orbital()
    mu, temp, idelta, d0 = -0.5, 0.01, 2.0e-3, 0.15
    eig, uni = F.get_eig(hamk)
    dk = np.broadcast_to(d0 * np.eye(2, dtype=np.complex128), (Nk, 2, 2)).copy()
    eb, ub = F.get_eig(F.mkBdGhamk(hamk - mu * np.eye(2), dk))
    wl = np.array([0.0, 1.0e-3])
    def tr(c):
        return F.get_tr_chi(c, c, olist)[1]
    qs = F.get_qshift(klist, np.zeros(3))
    k_n = tr(F.get_chi_irr(uni, eig, F.get_ffermi(eig, mu, temp), qs, olist, wl, idelta, temp))[0].real
    k_s = tr(_sc_bubble(ub, eb, temp, qs, olist, wl, idelta))[0].real
    assert k_s < 0.02 * k_n
    r_n = r_s = 0.0
    for q in klist[::7]:
        qs = F.get_qshift(klist, q)
        r_n += tr(F.get_chi_irr(uni, eig, F.get_ffermi(eig, mu, temp), qs, olist, wl, idelta, temp))[1].imag
        r_s += tr(_sc_bubble(ub, eb, temp, qs, olist, wl, idelta))[1].imag
    assert -1e-3 * r_n < r_s < 0.1 * r_n


def test_chi0_sc_reduces_to_normal_state_at_zero_gap():
    """The BdG susceptibility must go over into the normal-state chi0 as the gap
    is switched off, continuously (the +-E Bogoliubov branches are degenerate at
    the gap nodes, exactly the window the old kernel dropped)."""
    rvec = np.array([[i, j, 0] for i in (-1, 0, 1) for j in (-1, 0, 1)], dtype=np.float64)
    ham_r = np.zeros((len(rvec), 1, 1), dtype=np.complex128)
    for n, r in enumerate(rvec):
        if abs(r[0]) + abs(r[1]) == 1:
            ham_r[n, 0, 0] = -1.0
    Nk, klist = P.gen_klist(20, 20, 1, sw_pp=False)
    temp, mu, idelta = 0.02, -0.3, 1.0e-3
    olist = np.array([[1, 1]], dtype=np.int64)
    eig, uni = P.get_eigs(klist, ham_r, np.array([]), rvec)
    hamk = F.gen_ham(klist, ham_r, rvec)
    q, wl = np.array([0.5, 0.5, 0.]), np.array([0.0])
    qs = F.get_qshift(klist, q)
    normal = F.get_chi_irr(uni, eig, F.get_ffermi(eig, mu, temp),
                           qs, olist, wl, idelta, temp)[0, 0, 0].real
    ff_row = np.cos(2 * np.pi * klist[:, 0]) - np.cos(2 * np.pi * klist[:, 1])   # d-wave
    vals = []
    for d0 in (0.0, 1e-9, 1e-7, 1e-5, 1e-3, 1e-2):
        dk = (d0 * ff_row).astype(np.complex128).reshape(Nk, 1, 1)
        eb, ub = F.get_eig(F.mkBdGhamk(hamk - mu * np.eye(1), dk))
        c = F.get_chi_irr_sc(ub, eb, F.get_ffermi(eb, 0.0, temp), qs, olist,
                             wl, idelta, temp, False)
        vals.append((c[:, :, :, 0] + c[:, :, :, 1])[0, 0, 0].real)
    vals = np.array(vals)
    # gaps far below T (the first four) must be indistinguishable from Delta=0
    assert np.abs(vals[:4] - normal).max() < 1e-6 * abs(normal)
    # and the approach stays smooth once the gap becomes comparable to T
    assert np.abs(np.diff(vals)).max() < 0.05 * abs(normal)


# --------------------------------------------------------------------------- #
#  particle-particle (Cooper) bubble: pair-degenerate line must be kept
#  (pair_factor in fmod.f90, used by calc_phi)
# --------------------------------------------------------------------------- #
def _half_filled_square(mesh=32):
    """Square lattice at half filling: xi_k = 0 on a whole nested Fermi-surface
    line that passes exactly through mesh points, so xi_m + xi_l = 0 exactly for
    many pairs - the configuration that exposes the pair-degenerate handling."""
    rvec = np.array([[i, j, 0] for i in (-1, 0, 1) for j in (-1, 0, 1)], dtype=np.float64)
    ham_r = np.zeros((len(rvec), 1, 1), dtype=np.complex128)
    for n, r in enumerate(rvec):
        if abs(r[0]) + abs(r[1]) == 1:
            ham_r[n, 0, 0] = -1.0
    Nk, klist = P.gen_klist(mesh, mesh, 1, sw_pp=False)
    eig, uni = P.get_eigs(klist, ham_r, np.array([]), rvec)
    return Nk, klist, eig, uni


def test_static_phi0_matches_exact_pair_bubble():
    """phi0(q, w=0) must equal the delta-free particle-particle sum, including
    the xi_l = -xi_m pairs where numerator and denominator vanish together and
    the ratio tends to f(1-f)/T.  The old kernel either damped those with
    i*idelta or (idelta=0, phi_qmap) skipped them outright."""
    Nk, klist, eig, uni = _half_filled_square()
    mu, olist = 0.0, np.array([[1, 1]], dtype=np.int64)
    assert (np.abs(eig[:, 0] - mu) < 1e-12).sum() > 0        # FS hits mesh points
    for temp in (0.1, 0.02):
        ff = F.get_ffermi(eig, mu, temp)
        for q in ([0., 0., 0.], [0.5, 0.5, 0.]):
            qs = F.get_iqshift(klist, np.array(q))
            got = F.get_phi_irr(uni, eig, ff, qs, olist, np.array([0.0]),
                                1.0e-3, mu, temp)[0, 0, 0]
            kq = qs - 1
            s = (eig[:, 0] - mu) + (eig[kq, 0] - mu)
            big = np.abs(s) > 1e-12
            p = np.where(big, (1.0 - ff[kq, 0] - ff[:, 0]) / np.where(big, s, 1.0),
                         ff[:, 0] * (1 - ff[:, 0]) / temp)
            assert abs(got.real - p.mean()) < 1e-7
            assert abs(got.imag) < 1e-12


def test_static_phi0_keeps_growing_as_temperature_drops():
    """The Cooper channel must not saturate: phi0(0,0) has to keep growing as
    T falls (BCS log).  Dropping the Fermi-surface pairs made it level off."""
    Nk, klist, eig, uni = _half_filled_square()
    mu, olist = 0.0, np.array([[1, 1]], dtype=np.int64)
    qs = F.get_iqshift(klist, np.zeros(3))
    temps = np.array([0.1, 0.05, 0.02, 0.01])
    phi = []
    for temp in temps:
        ff = F.get_ffermi(eig, mu, temp)
        phi.append(F.get_phi_irr(uni, eig, ff, qs, olist, np.array([0.0]),
                                 1.0e-3, mu, temp)[0, 0, 0].real)
    phi = np.array(phi)
    assert (np.diff(phi) > 0).all()                          # monotonically growing
    # growth per decade of 1/T must not shrink (a saturating phi would)
    slopes = np.diff(phi) / np.diff(np.log(1.0 / temps))
    assert (np.diff(slopes) > 0).all()


# --------------------------------------------------------------------------- #
#  round-off threshold must be relative, not absolute
# --------------------------------------------------------------------------- #
def test_chi0_survives_when_its_natural_scale_is_tiny():
    """chi0 scales as 1/bandwidth.  With every energy blown up by 1e10 the whole
    bubble sits at ~1e-10, below the ABSOLUTE 1e-9 cut the code used to apply -
    which silently returned zero.  The cut is now relative to max|chi0|."""
    st = _tiny_one_orbital_model()
    chi_ref = F.get_chi0_conv(st['Gk'], st['kmap'], st['invk'], st['olist'],
                              st['temp'], st['Nx'], st['Ny'], st['Nz'])
    scale = 1.0e10                     # G ~ 1/E, so chi ~ G^2 * T ~ 1/scale
    chi_small = F.get_chi0_conv(st['Gk'] / scale, st['kmap'], st['invk'], st['olist'],
                                st['temp'] * scale, st['Nx'], st['Ny'], st['Nz'])
    assert np.abs(chi_small).max() > 0.0                     # not wiped out
    assert np.abs(chi_small).max() < 1.0e-9                  # genuinely below the old cut
    assert np.allclose(chi_small * scale, chi_ref, rtol=1e-10, atol=0.0)


# --------------------------------------------------------------------------- #
#  gap w_n -> 0 extrapolation (fermionic Matsubara frequencies are never
#  exactly zero, so reading Delta(iw_0) directly carries an O((pi*T)^2) bias)
# --------------------------------------------------------------------------- #
def test_gap_extrapolate_w0_recovers_delta0_and_flags_iw0_bias():
    """Delta(iw_n) = Delta0 + c*w_n^2 (the leading-order shape implied by
    Delta(-iw_n)=Delta(iw_n)^*): the w_n^2 fit must recover Delta0 far more
    accurately than reading off Delta(iw_0), and the reported bias must match
    the known analytic (pi*T)^2*|c|/Delta0 offset of that iw_0 shortcut."""
    import libs.plibs._calc as _calc
    temp = 0.02
    Nw, Norb, Nk = 200, 2, 3
    wn = (2 * np.arange(Nw) + 1) * np.pi * temp
    delta0_true = np.array([0.010, 0.006])
    c_true = -0.5
    gap = np.zeros((Norb, Norb, Nw, Nk), dtype=np.complex128)
    rng = np.random.default_rng(0)
    for k in range(Nk):
        scale = 1.0 + 0.1 * k
        for i in range(Norb):
            gap[i, i, :, k] = (delta0_true[i] * scale + c_true * wn**2
                               + 1.0e-6 * rng.standard_normal(Nw))

    gap0, bias = _calc.gap_extrapolate_w0(gap, temp, n_points=4, order=1)

    for i in range(Norb):
        assert abs(gap0[i, i, 0].real - delta0_true[i]) < 1.0e-3 * delta0_true[i]
    iw0 = gap[:, :, 0, :]
    naive_err = np.abs(iw0[0, 0, 0].real - delta0_true[0]) / delta0_true[0]
    assert naive_err > 0.15                                   # the iw_0 shortcut really is biased
    # bias is |gap0 - iw0| normalized by the PEAK gap (max over all orbitals/k);
    # here that peak is delta0_true[0]*(1+0.1*(Nk-1)) at k=Nk-1, orbital 0.
    gap_scale = delta0_true[0] * (1.0 + 0.1 * (Nk - 1))
    expected_bias_00 = abs(c_true) * wn[0]**2 / gap_scale
    assert abs(bias[0, 0, 0] - expected_bias_00) < 1.0e-2 * expected_bias_00
    # off-diagonal components are identically zero and must not blow up the max
    assert np.isfinite(bias).all()
    assert bias.max() < 1.0                                   # correction stays below the peak gap


# --------------------------------------------------------------------------- #
#  irreducible k-mesh under time reversal (finv.f90 generate_irr_kpoint_inv)
# --------------------------------------------------------------------------- #
def _irr_k_violations(Nx, Ny, Nz):
    """Count exact-integer violations of the three invariants invk must satisfy.

    Every full-grid point must (a) be its irreducible representative when the
    flag is 0, (b) be MINUS it mod 1 when the flag is 1, and (c) carry the
    correct full-grid index of its own -k.  Checking on integer mesh indices
    rather than on the float coordinates is the point: the routine used to
    match coordinates with a tolerance of 1/max(Nx,Ny,Nz) -- exactly one mesh
    spacing -- and silently matched a NEIGHBOUR whenever 1/N was not a binary
    fraction.  32^3 and 64^3 were fine; 12^3 mismapped 919 of 1728 points.
    """
    A = np.array([Nx, Ny, Nz], dtype=np.int64)
    klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, Nz)
    assert invk[:, 0].min() >= 1 and invk[:, 0].max() <= len(klist)
    ki = np.rint(klist*A).astype(np.int64) % A                 # irreducible points as indices
    j = invk[:, 0] - 1
    rep = np.where(invk[:, 1][:, None] == 0, ki[j], (-ki[j]) % A)
    negk = (-kmap) % A
    flat = negk[:, 0] + 1 + negk[:, 1]*Nx + negk[:, 2]*Nx*Ny
    return int((~(rep == kmap).all(axis=1)).sum()) + int((invk[:, 2] != flat).sum())


def test_irr_k_mapping_is_exact_on_non_binary_meshes():
    """The TRS mapping must be exact for every mesh, not only for powers of two."""
    for mesh in [(2, 2, 2), (4, 4, 4), (5, 5, 5), (6, 6, 6), (9, 9, 9), (12, 12, 12),
                 (3, 3, 1), (6, 4, 2), (7, 7, 3), (10, 6, 5), (1, 1, 5), (8, 6, 4),
                 (5, 4, 3), (3, 2, 4), (7, 6, 5), (1, 2, 1)]:
        assert _irr_k_violations(*mesh) == 0, f"mesh {mesh}"


def test_irr_k_covers_the_full_grid_exactly_once():
    """Every full-grid point is claimed, and the weights sum back to Nkall."""
    for Nx, Ny, Nz in [(6, 6, 6), (4, 5, 3), (5, 4, 3), (12, 8, 6)]:
        klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, Nz)
        Nkall = Nx*Ny*Nz
        assert len(kmap) == Nkall
        # kmap must be a permutation of the whole [0,Nx)x[0,Ny)x[0,Nz) grid
        flat = kmap[:, 0] + Nx*(kmap[:, 1] + Ny*kmap[:, 2])
        assert np.array_equal(np.sort(flat), np.arange(Nkall))
        # -k is an involution on the full grid
        assert np.array_equal(invk[invk[:, 2] - 1, 2], np.arange(1, Nkall + 1))
        # multiplicities of the irreducible points add up to the full grid
        assert np.bincount(invk[:, 0], minlength=len(klist) + 1).sum() == Nkall


def _Nk_from_trs_note(Nx, Ny, Nz):
    """N_k of the irreducible wedge, transcribed from TRS_irr.typ.

    k_z = 0 (and k_z = pi when N_z is even) are self-paired planes and take the
    2-D reduction; the remaining planes pair up with their -k_z partner and are
    kept whole.  The 2-D count depends on the parity of N_x and N_y, which is
    what leaves the +4 / +2 / +1 offsets on N/2.
    """
    ex, ey, ez = Nx % 2 == 0, Ny % 2 == 0, Nz % 2 == 0
    N = Nx*Ny*Nz
    if ez:
        return N//2 + 4 if (ex and ey) else (N//2 + 2 if (ex or ey) else N//2 + 1)
    return N//2 + 2 if (ex and ey) else (N//2 + 1 if (ex or ey) else (N + 1)//2)


def test_irr_wedge_matches_the_trs_note_for_every_parity():
    """gen_irr_k must build the wedge TRS_irr.typ describes, for all 8 parities.

    Four properties pin it down: the point count matches the note, the points
    are distinct, no k and -k are both present (that would double-count), and
    k plus -k covers the full grid (nothing is lost).

    Nx odd with Ny even used to fail all four: that branch of gen_irr_k was a
    bare `continue`, so the wedge was left unfilled and the routine wrote past
    the end of klist.  The note only derives the mixed-parity case for Nx even /
    Ny odd; the COUNT is symmetric under swapping the axes, but the
    CONSTRUCTION is not -- with Nx even both kx=0 and kx=pi are self-paired and
    lose half their ky, with Nx odd only kx=0 is.
    """
    meshes = [(4, 4, 4), (5, 5, 5), (4, 5, 5), (5, 4, 5),      # ee/oo/eo/oe with Nz odd
              (4, 4, 5), (5, 5, 4), (4, 5, 4), (5, 4, 4),      # ... and with Nz even
              (1, 2, 1), (3, 2, 4), (7, 6, 5), (1, 8, 6),      # more Nx-odd/Ny-even
              (6, 4, 2), (9, 9, 9), (12, 8, 6), (2, 2, 2)]
    for Nx, Ny, Nz in meshes:
        A = np.array([Nx, Ny, Nz], dtype=np.int64)
        klist, _, _ = F.gen_irr_k_TRS(Nx, Ny, Nz)
        ki = np.rint(klist*A).astype(np.int64) % A
        pts = {tuple(r) for r in ki}
        neg = {tuple(r) for r in ((-ki) % A)}
        mesh = (Nx, Ny, Nz)
        assert len(ki) == _Nk_from_trs_note(*mesh), f"{mesh}: count"
        assert len(pts) == len(ki), f"{mesh}: duplicate wedge points"
        assert not any(a != b and b in pts
                       for a, b in zip((tuple(r) for r in ki),
                                       (tuple(r) for r in ((-ki) % A)))), f"{mesh}: k and -k"
        assert len(pts | neg) == Nx*Ny*Nz, f"{mesh}: does not cover the grid"


def _multiorbital_trs_model(Norb=3, Nx=4, Ny=4, Nz=1, Nw=4, temp=0.05, mu=0.13, seed=3):
    """Multi-orbital model with H(R) real (TRS) and H(-R)=H(R)^T (hermitian H(k)), but
    H(R) deliberately NOT symmetric.  A one-orbital model, or one with symmetric H(k),
    cannot distinguish a transposed orbital index in the G(-k)=G(k)^T expansion."""
    rng = np.random.default_rng(seed)
    hop = {}
    for R in [(a, b, 0) for a in (-1, 0, 1) for b in (-1, 0, 1)]:
        if R == (0, 0, 0):
            A = rng.standard_normal((Norb, Norb))
            hop[R] = A + A.T
        elif R not in hop:
            A = rng.standard_normal((Norb, Norb))
            hop[R] = A
            hop[(-R[0], -R[1], -R[2])] = A.T
    rvec = np.array([[float(a) for a in R] for R in hop], dtype=np.float64)
    ham_r = np.array([hop[tuple(int(x) for x in R)] for R in rvec], dtype=np.complex128)
    assert np.abs(ham_r - np.transpose(ham_r, (0, 2, 1))).max() > 1e-3, "H(R) must be asymmetric"
    klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, Nz)
    Nk = len(klist)
    Gk = F.gen_green(np.zeros((Norb, Norb, Nw, Nk), dtype=np.complex128),
                     F.gen_ham(klist, ham_r, rvec), mu, temp)
    olist, site = P.get_chi_orb_list(Norb, [1])
    Smat, Cmat = F.gen_SCmatrix(olist, site, U=0.0, J=0.0)
    return dict(Norb=Norb, Nx=Nx, Ny=Ny, Nz=Nz, Nw=Nw, Nk=Nk, Nkall=Nx*Ny*Nz, temp=temp,
                mu=mu, rvec=rvec, ham_r=ham_r, klist=klist, kmap=kmap, invk=invk,
                Gk=Gk, olist=olist, site=site, Smat=Smat, Cmat=Cmat)


def test_green_symmetry_relations_used_by_chi0_and_sigma():
    """The relations the k->-k / w->-w expansions rely on, for hermitian H with TRS:
    G(k,-iw) = G(k,iw)^dagger  and  G(-k,iw) = G(k,iw)^T."""
    st = _multiorbital_trs_model()
    rvec, ham_r, temp, mu, Norb = st['rvec'], st['ham_r'], st['temp'], st['mu'], st['Norb']

    def G(kf, n):
        w = (2 * n + 1) * np.pi * temp
        H = np.einsum('r,rab->ab', np.exp(-2j * np.pi * (np.asarray(kf) @ rvec.T)), ham_r)
        return np.linalg.inv((1j * w + mu) * np.eye(Norb) - H)

    rng = np.random.default_rng(11)
    ks = rng.random((8, 3))
    ks[:, 2] = 0.0
    for k in ks:
        for n in range(3):
            g = G(k, n)
            assert np.allclose(G(k, -n - 1), g.conj().T, atol=1e-12)   # hermiticity
            assert np.allclose(G(-k, n), g.T, atol=1e-12)              # TRS
            assert np.allclose(G(-k, -n - 1), g.conj(), atol=1e-12)    # both
    # the relations without the transpose must NOT hold, else the test is blind
    g = G(ks[0], 0)
    assert not np.allclose(G(ks[0], -1), g.conj(), atol=1e-6)
    assert not np.allclose(G(-ks[0], 0), g, atol=1e-6)


def test_chi0_symmetry_expansion_matches_unreduced_k_grid():
    """get_chi0 rebuilds half the BZ through G(-k,iw)=G(k,iw)^T.  Feeding it G on the full
    grid with every k its own representative bypasses that branch entirely; both must agree."""
    st = _multiorbital_trs_model()
    Nx, Ny, Nz, Nw, Norb = st['Nx'], st['Ny'], st['Nz'], st['Nw'], st['Norb']
    Nkall, kmap, invk = st['Nkall'], st['kmap'], st['invk']
    with _silence_stdout():
        chi_a, _ = F.get_chi0(st['Smat'], st['Cmat'], st['Gk'], st['olist'],
                              kmap, invk, st['temp'], Nx, Ny, Nz)
        kfull = np.ascontiguousarray(kmap / np.array([Nx, Ny, Nz]))
        invk_full = np.zeros_like(invk)
        invk_full[:, 0] = np.arange(1, Nkall + 1)
        invk_full[:, 2] = invk[:, 2]
        Gk_full = F.gen_green(np.zeros((Norb, Norb, Nw, Nkall), dtype=np.complex128),
                              F.gen_ham(kfull, st['ham_r'], st['rvec']), st['mu'], st['temp'])
        chi_b, _ = F.get_chi0(st['Smat'], st['Cmat'], Gk_full, st['olist'],
                              kmap, invk_full, st['temp'], Nx, Ny, Nz)
    sel = np.zeros(st['Nk'], dtype=int)
    for i in range(Nkall):
        if invk[i, 1] == 0:
            sel[invk[i, 0] - 1] = i
    assert np.allclose(chi_a, chi_b[:, :, :, sel], atol=1e-12)


def test_flex_filling_weights_irreducible_k_by_multiplicity():
    """The TRS wedge is not uniformly weighted: the time-reversal invariant momenta are
    their own partner (multiplicity 1) while every other k has 2.  An unweighted average
    over the wedge biases n(mu) -- and hence mu -- by O(1/Nk)."""
    for (Nx, Ny, Nz) in [(4, 4, 1), (8, 8, 1), (4, 4, 2)]:
        klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, Nz)
        Nk, Nkall = len(klist), Nx * Ny * Nz
        mult = np.zeros(Nk)
        for i in range(Nkall):
            mult[invk[i, 0] - 1] += 1
        assert mult.sum() == Nkall
        assert set(np.unique(mult)) <= {1.0, 2.0}
        assert (mult == 1).sum() > 0, "there must be TRIM points, else the bias is invisible"
        temp = 0.1
        eig = -2 * (np.cos(2 * np.pi * klist[:, 0]) + np.cos(2 * np.pi * klist[:, 1]))
        occ = 0.5 * (1 - np.tanh(0.5 * (eig - 0.35) / temp))
        assert not np.isclose(occ.sum() / Nk, (mult * occ).sum() / Nkall, atol=1e-6)


# --------------------------------------------------------------------------- #
#  Cartesian (R-shell) gap harmonics
# --------------------------------------------------------------------------- #
_HARM_RVEC = np.array([[i, j, k] for i in (-2, -1, 0, 1, 2) for j in (-2, -1, 0, 1, 2)
                       for k in (-2, -1, 0, 1, 2)], dtype=np.float64)
_HARM_GAPS = (0, 1, 2, 3, 4, 5, -1, -2, 6, 7, -3)


def _cart_rot(kfrac, bvec, M):
    """Rotate k in CARTESIAN space by M and return the fractional coordinates."""
    return ((kfrac @ bvec) @ M.T) @ np.linalg.inv(bvec)


def test_cartesian_harmonic_reproduces_fractional_on_orthogonal_lattices():
    """The Cartesian R-shell route must be a drop-in replacement wherever the fractional
    formulas are already right: an orthogonal single-site lattice, every gap_sym
    (chiral ones included) and every axis ratio (a=b<c, a=b>c, a!=b!=c, cubic).
    Bit-level agreement is what makes switching it on by default safe for old inputs."""
    rng = np.random.default_rng(3)
    kf = rng.random((400, 3))
    deg = np.array([90., 90., 90.])
    for abc in ([4., 4., 6.], [4., 4., 3.], [3., 5., 7.], [4., 4., 4.]):
        avec, _ = P.get_ptv(np.array(abc), deg, 0)
        for gs in _HARM_GAPS:
            old = P.gap_symms(kf, 1, gs)[0]
            new = P.gap_symms(kf, 1, gs, avec=avec, rvec=_HARM_RVEC)[0]
            assert np.abs(old - new).max() < 1e-12, (abc, gs)


def test_cartesian_harmonic_is_periodic_and_carries_the_labelled_irrep():
    """On a centred lattice the fractional harmonic is periodic but is NOT the symmetry
    it is named after: cos(2 pi k_x) - cos(2 pi k_y) fails to change sign under the
    Cartesian C4z of an fcc/bcc cell.  The R-shell harmonic does, because the symmetry
    sits in the coefficients K(R_hat) while the phase 2 pi k.n stays basis independent
    -- so no axis decomposition (sw_dec_axis) is needed and periodicity is untouched."""
    rng = np.random.default_rng(7)
    kf = rng.random((300, 3))
    deg = np.array([90., 90., 90.])
    C4 = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    for brav in (1, 2, 6, 7):
        avec, _ = P.get_ptv(np.array([4., 4., 4.]), deg, brav)
        bvec = P.get_bvec(avec)
        kw = dict(avec=avec, rvec=_HARM_RVEC)
        k4 = _cart_rot(kf, bvec, C4)
        p0 = P.gap_symms(kf, 1, 1, **kw)[0].real
        p4 = P.gap_symms(k4, 1, 1, **kw)[0].real
        assert np.abs(p0).max() > 0.1
        assert np.abs(p4 + p0).max() / np.abs(p0).max() < 1e-10, brav   # B1g: phi(C4k) = -phi(k)
        for e in np.eye(3):                                             # periodic in every G
            assert np.abs(p0 - P.gap_symms(kf + e, 1, 1, **kw)[0].real).max() < 1e-10
        f0 = P.gap_symms(kf, 1, 1)[0].real                              # fractional: not B1g
        f4 = P.gap_symms(k4, 1, 1)[0].real
        assert np.abs(f4 + f0).max() / np.abs(f0).max() > 0.5, brav


def test_cartesian_chiral_partners_share_a_shell_on_a_hexagonal_lattice():
    """d+id is a 2D irrep (E2g) on a hexagonal lattice, so |phi| must be invariant under
    C3z -- which holds only if BOTH partners are built on the same R set (hence the
    common cutoff in _cart_gap_row).  The fractional harmonics miss this by O(1)."""
    rng = np.random.default_rng(11)
    kf = rng.random((300, 3))
    avec, _ = P.get_ptv(np.array([4., 4., 6.]), np.array([90., 90., 90.]), 3)
    bvec = P.get_bvec(avec)
    th = 2 * np.pi / 3
    C3 = np.array([[np.cos(th), -np.sin(th), 0.], [np.sin(th), np.cos(th), 0.], [0., 0., 1.]])
    k3 = _cart_rot(kf, bvec, C3)
    kw = dict(avec=avec, rvec=_HARM_RVEC)
    a0 = np.abs(P.gap_symms(kf, 1, 6, **kw)[0])
    a3 = np.abs(P.gap_symms(k3, 1, 6, **kw)[0])
    assert np.abs(a3 - a0).max() / a0.max() < 1e-10
    f0 = np.abs(P.gap_symms(kf, 1, 6)[0])
    f3 = np.abs(P.gap_symms(k3, 1, 6)[0])
    assert np.abs(f3 - f0).max() / f0.max() > 0.5


def test_initial_gap_of_an_unknown_index_is_zero():
    """gap_symms turns a mistyped gap_sym into a vanishing gap rather than a crash; the
    symmetry label get_initial_gap prints first must not raise on it either."""
    kf = np.random.default_rng(2).random((16, 3))
    for gs in (8, -4):
        with T.silence():
            gap = P.get_initial_gap(kf, 2, gs, use_global=False)
        assert gap.shape == (2, 16) and not np.any(gap)


def test_set_harmonic_lattice_switches_the_route_and_survives_a_tiny_r_set():
    """The module default (what main.py registers) must reach gap_symms, be clearable,
    and degrade to the fractional formula with a warning -- not raise -- when the R set
    of the model cannot carry the requested symmetry."""
    rng = np.random.default_rng(5)
    kf = rng.random((64, 3))
    avec, _ = P.get_ptv(np.array([4., 4., 4.]), np.array([90., 90., 90.]), 1)
    frac = P.gap_symms(kf, 1, 1)[0]
    try:
        P.set_harmonic_lattice(avec, _HARM_RVEC)
        assert np.abs(P.gap_symms(kf, 1, 1)[0]
                      - P.gap_symms(kf, 1, 1, avec=avec, rvec=_HARM_RVEC)[0]).max() == 0.0
        assert np.abs(P.gap_symms(kf, 1, 1)[0] - frac).max() > 0.1
        P.set_harmonic_lattice(avec, np.zeros((1, 3)))          # only R = 0
        with contextlib.redirect_stdout(io.StringIO()) as out:
            fallback = P.gap_symms(kf, 1, 1)[0]
        assert 'falling back' in out.getvalue()
        assert np.abs(fallback - frac).max() == 0.0
    finally:
        P.set_harmonic_lattice(None, None)
    assert np.abs(P.gap_symms(kf, 1, 1)[0] - frac).max() == 0.0


def test_s_rcut_names_the_apm_shell_and_matches_the_1fe_and_2fe_cells():
    """A1g is carried by EVERY shell, so K cannot pick one out and the seed-pattern
    cutoff stands in for it -- but that cutoff is fractional, so on a body-centred cell
    it inflates and a far shell is taken (KFe2As2: 4a for the 2-Fe cell, 2*sqrt(2)*a_Fe
    for the 1-Fe one).  s_rcut names the shell instead: one number, the crystal axis a,
    gives the SAME s+- harmonic in both cells -- the one that changes sign between the
    Gamma pocket and the zone corner."""
    a = 3.825                                   # crystal axis (2-Fe cell)
    a1fe = a / np.sqrt(2.0)                     # Fe-Fe (1-Fe cell)
    deg = np.array([90., 90., 90.])
    v2, _ = P.get_ptv(np.array([a, a, 13.78]), deg, 2)          # 2-Fe (10-orbital)
    v1, _ = P.get_ptv(np.array([a1fe, a1fe, 6.89]), deg, 2)     # 1-Fe (5-orbital)
    R45 = np.array([[1., 1., 0.], [-1., 1., 0.], [0., 0., np.sqrt(2.)]]) / np.sqrt(2.)
    g = np.linspace(-np.pi / a, np.pi / a, 21)
    KX, KY = np.meshgrid(g, g)
    kc = np.stack([KX.ravel(), KY.ravel(), np.zeros(KX.size)], axis=1)   # crystal Cartesian

    def phi(avec, kcart):                       # 2 pi k_frac = avec . k_cart
        return P.gap_symms((np.asarray(kcart) @ avec.T) / (2 * np.pi), 1, 2)[0]

    try:
        P.set_harmonic_lattice(v2, _HARM_RVEC, s_rcut=a)
        p2 = phi(v2, kc)
        P.set_harmonic_lattice(v1, _HARM_RVEC, s_rcut=a)
        p1 = phi(v1, kc @ R45.T)                # the 1-Fe model axes are rotated by 45 deg
        assert np.abs(p2 - p1).max() < 1e-10                    # same harmonic in both cells
        assert np.abs(p2 - (np.cos(a * kc[:, 0]) + np.cos(a * kc[:, 1]))).max() < 1e-10
        corner = np.array([[np.pi / a, np.pi / a, 0.]])         # 1-Fe (pi,0): electron pocket
        P.set_harmonic_lattice(v2, _HARM_RVEC, s_rcut=a)
        assert phi(v2, np.zeros((1, 3)))[0] > 1.9               # Gamma
        assert phi(v2, corner)[0] < -1.9                        # sign change = s+-
        assert abs(P._response._HARM_LAST_RC - a) < 1e-6        # the shell really used
    finally:
        P.set_harmonic_lattice(None, None)


# --------------------------------------------------------------------------- #
#  SOC counterparts.  The SOC entry points had no coverage at all, which is how
#  a missing ndpointer in lin_eliash_soc.argtypes (the `prt` slot) survived: it
#  shifted every later argument and made the call raise, but nothing called it.
#  These mirror the non-SOC tests above so the two paths stay in step.
# --------------------------------------------------------------------------- #
def test_get_chi0_soc_returns_the_four_soc_tables():
    """chi0 with SOC hands back the sign tables and the inverse orbital map."""
    st = _soc_model()
    with _silence_stdout():
        chi, sgnsig, sgnsig2, invschi = F.get_chi0_soc(
            st['Vmat'], st['Gk'], st['olist'], st['slist'], st['kmap'], st['invk'],
            st['invs'], st['temp'], st['Nx'], st['Ny'], st['Nz'],
        )
    Nchi, Norb = len(st['olist']), st['Norb']
    assert chi.shape == (Nchi, Nchi, st['Nw'], len(st['klist']))
    assert sgnsig.shape == (Norb, Norb)
    assert sgnsig2.shape == (Nchi, Nchi)
    assert invschi.shape == (Nchi,)
    assert np.isfinite(chi).all()
    # invschi is a 1-based permutation of the orbital-pair index
    assert sorted(invschi.tolist()) == list(range(1, Nchi + 1))


def _soc_spin_channels(rvec, ham_r, Nx=8, Nw=8, temp=0.05, U=0.8, J=0.1):
    """Static RPA spin channels of get_chis_chic_soc for a spinful model [up orbs, down orbs]."""
    Norb = ham_r.shape[1]
    klist, kmap, invk = F.gen_irr_k_TRS(Nx, Nx, 1)
    eig, uni = F.get_eig(F.gen_ham(klist, ham_r, rvec))
    mu = P.calc_mu(eig, len(klist), fill=Norb/2.0, temp=temp)
    Gk = F.gen_Green0(eig, uni, mu=mu, temp=temp, Nw=Nw)
    slist = np.ones(Norb, dtype=np.int64)
    slist[(Norb + 1)//2:] = -1
    invs = np.concatenate([np.arange((Norb + 1)//2, Norb), np.arange((Norb + 1)//2)]) + 1
    olist, site = P.get_chi_orb_list(Norb, [Norb])
    Vmat = F.gen_Vmatrix(olist, slist, site, invs, U=U, J=J)
    with _silence_stdout():
        chi, *_ = F.get_chi0_soc(Vmat, Gk, olist, slist, kmap, invk, invs, temp, Nx, Nx, 1)
    return dict(zip(('c', 'zz', 'pm', 'xx', 'yy'), F.get_chis_chic_soc(chi, Vmat, olist, slist, invs)))


def _spin_rotated(ham_r, axis, theta):
    """H(R) with the spin frame rotated by theta about axis, basis [orb up..., orb down...]."""
    s = {'x': np.array([[0, 1], [1, 0]]), 'y': np.array([[0, -1j], [1j, 0]]), 'z': np.diag([1, -1])}[axis]
    R = np.kron(np.cos(theta/2)*np.eye(2) - 1j*np.sin(theta/2)*s, np.eye(ham_r.shape[1]//2))
    return np.ascontiguousarray(np.einsum('ab,rbc,dc->rad', R, ham_r, R.conj()))


def test_soc_chis_xx_yy_follow_zz_under_spin_rotations():
    """chisxx / chisyy of get_chis_chic_soc are tied to the established chiszz: rotating the spin
    frame of the whole model by pi/2 about y (x) carries S^x (S^y) into S^z, so chiszz of the rotated
    model must equal chisxx (chisyy) of the original, and a pi/2 turn about z swaps xx and yy (the
    Kanamori vertex is spin-rotation invariant).  An L.S-like on-site SOC with its axis in the xz
    plane makes all three channels different, so none of this holds by accident.  Without SOC the
    channels coincide and chispm = <S^-S^+> = 2 chiszz."""
    import _tools as T
    root = pathlib.Path(__file__).resolve().parent.parent
    rvec, ham_r, Norb, _ = P.import_hoppings(str(root / 'inputs' / 'square_2orb_soc.hop'), 1)
    rvec = np.vstack([rvec, [[0.0, 0.0, 0.0]]])
    hs = np.concatenate([ham_r, np.zeros((1, Norb, Norb), dtype=np.complex128)])
    hs[-1] += np.kron(0.6*np.diag([1, -1]) + 0.8*np.array([[0, 1], [1, 0]]), 0.3*np.array([[0, -1j], [1j, 0]]))
    hs = np.ascontiguousarray(hs)
    c = _soc_spin_channels(rvec, hs)
    n = np.abs(c['zz']).max()
    assert np.abs(c['xx'] - c['yy']).max() > 0.1*n and np.abs(c['xx'] - c['zz']).max() > 0.05*n
    for axis, src, dst in (('y', 'zz', 'xx'), ('x', 'zz', 'yy'), ('z', 'xx', 'yy')):
        r = _soc_spin_channels(rvec, _spin_rotated(hs, axis, np.pi/2))
        assert np.abs(r[src] - c[dst]).max() < 1e-12*n, axis
    m = T.one_orbital_square(Nx=8, Ny=8, Nw=8, temp=0.05, mu=0.0, tx=1.0, ty=1.0)
    ham2, _, _, _ = P.spin_double_model(m['ham_r'], [])
    ns = _soc_spin_channels(m['rvec'], np.ascontiguousarray(ham2))
    n0 = np.abs(ns['zz']).max()
    assert np.abs(ns['xx'] - ns['zz']).max() < 1e-12*n0 and np.abs(ns['yy'] - ns['zz']).max() < 1e-12*n0
    assert np.abs(ns['pm'] - 2*ns['zz']).max() < 1e-12*n0


def _dp_model(soc=False):
    """Three-orbital d-p (Emery-like) square lattice, orbital order [px, py, d] -- the correlated d
    LAST, which is what a correlated-subspace chiolist has to cope with (periodic Anderson models
    put f after the conduction orbitals).  soc=True spin-doubles it and adds an L.S-like p-orbital
    SOC with its axis in the xz plane, so S_z is not conserved."""
    terms = {}

    def hop(R, a, b, t):
        for RR, aa, bb, tt in ((tuple(R), a, b, t), (tuple(-np.array(R)), b, a, np.conj(t))):
            terms.setdefault(RR, np.zeros((3, 3), dtype=np.complex128))[aa, bb] += tt
    terms[(0, 0, 0)] = np.diag([-2.5, -2.5, 0.0]).astype(np.complex128)
    for R, a, b, t in (((0, 0, 0), 2, 0, 1.2), ((-1, 0, 0), 2, 0, -1.2), ((0, 0, 0), 2, 1, 1.2),
                       ((0, -1, 0), 2, 1, -1.2), ((0, 0, 0), 0, 1, 0.5), ((1, 0, 0), 0, 1, -0.5),
                       ((0, -1, 0), 0, 1, -0.5), ((1, -1, 0), 0, 1, 0.5)):
        hop(R, a, b, t)
    rvec = np.array(list(terms.keys()), dtype=np.float64)
    ham = np.array(list(terms.values()))
    if not soc:
        return rvec, np.ascontiguousarray(ham), None, None
    h2, _, slist, invs = P.spin_double_model(ham, [])
    h2 = np.array(h2)
    tauy = np.zeros((3, 3), dtype=np.complex128)
    tauy[0, 1], tauy[1, 0] = -1j, 1j
    h2[[i for i, r in enumerate(rvec) if not r.any()][0]] += \
        np.kron(0.6*np.diag([1, -1]) + 0.8*np.array([[0, 1], [1, 0]]), 0.3*tauy)
    return rvec, np.ascontiguousarray(h2), slist, invs


def test_correlated_subspace_chiolist_matches_the_full_basis_without_soc():
    """A chiolist holding only the correlated d pairs must give what the full basis gives with U
    on d alone: the same chi0_dd, Eliashberg eigenvalue and FLEX self-energy, Sigma and Delta
    vanishing on the uncorrelated p orbitals."""
    N, Nw, temp, U, fill = 8, 32, 0.05, 1.5, 2.5
    rvec, ham_r, _, _ = _dp_model()
    klist, kmap, invk = F.gen_irr_k_TRS(N, N, 1)
    hamk = F.gen_ham(klist, ham_r, rvec)
    eig, uni = F.get_eig(hamk)
    mu = P.calc_mu(eig, len(klist), fill, temp)
    Gk = F.gen_Green0(eig, uni, mu, temp, Nw)
    olA, siA = P.get_chi_orb_list(3, [3])
    SA, CA = F.gen_SCmatrix_orb(olA, siA, np.diag([0.0, 0.0, U]), np.zeros((3, 3)))
    olB = np.asfortranarray(np.array([[3, 3]], dtype=np.int64))
    siB = np.ones(1, dtype=np.int64)
    SB, CB = F.gen_SCmatrix(olB, siB, U, 0.0)
    out = {}
    with _silence_stdout():
        for lab, ol, si, S, C in (('A', olA, siA, SA, CA), ('B', olB, siB, SB, CB)):
            chi, _ = F.get_chi0(S, C, Gk, ol, kmap, invk, temp, N, N, 1)
            g, lam = F.linearized_eliashberg(chi.copy(), Gk, uni, P.get_initial_gap(klist, 3, 1), S, C, ol,
                                             F.get_plist(rvec, ham_r), kmap, invk, N, N, 1, temp, 1, eps=1e-10)
            sig, mus = F.mkself(S, C, kmap, invk, ol, hamk, eig, uni, mu, fill, temp, Nw, N, N, 1,
                                False, False, eps=1e-9, scf_loop=300)
            out[lab] = (chi, lam, g, sig, mus)
    (cA, lA, _, sA, mA), (cB, lB, gB, sB, mB) = out['A'], out['B']
    iA = [i for i, (a, b) in enumerate(np.asarray(olA)) if a == 3 and b == 3][0]
    assert np.abs(cA[iA, iA] - cB[0, 0]).max() < 1e-13*np.abs(cB).max()
    assert abs(lA - lB) < 1e-9*abs(lA)
    assert np.abs(sA - sB).max() < 1e-12*np.abs(sA).max() and abs(mA - mB) < 1e-12
    assert np.abs(sB[:2]).max() == 0.0 and np.abs(sB[:, :2]).max() == 0.0
    assert max(np.abs(gB[:2]).max(), np.abs(gB[:, :2]).max()) < 1e-10*np.abs(gB).max()


def test_correlated_subspace_chiolist_matches_the_full_basis_with_soc():
    """The same with SOC.  get_chis_chic_soc used to index the spinless pairs by every up orbital of
    the model, so a chiolist of the correlated d alone (d LAST) wrote past its [Nchi/4, Nchi/4]
    outputs; it must now return the d-d block of the full-basis channels, all five of them
    (xx, yy and zz differ here), and the SOC Eliashberg and FLEX must agree as well."""
    N, Nw, temp, U, fill, Norb = 8, 32, 0.05, 1.5, 5.0, 6
    rvec, h2, slist, invs = _dp_model(soc=True)
    klist, kmap, invk = F.gen_irr_k_TRS(N, N, 1)
    hamk = F.gen_ham(klist, h2, rvec)
    eig, uni = F.get_eig(hamk)
    mu = P.calc_mu(eig, len(klist), fill, temp)
    Gk = F.gen_Green0(eig, uni, mu, temp, Nw)
    olA, siA = P.get_chi_orb_list(Norb, [Norb])
    Um = np.zeros((Norb, Norb))
    Um[np.ix_([2, 5], [2, 5])] = U                       # U on d up / d down only
    VA = F.gen_Vmatrix_orb(olA, slist, siA, invs, Um, np.zeros((Norb, Norb)))
    olB = np.asfortranarray(np.array([[a, b] for b in (3, 6) for a in (3, 6)], dtype=np.int64))
    siB = np.ones(4, dtype=np.int64)
    VB = F.gen_Vmatrix(olB, slist, siB, invs, U, 0.0)
    out = {}
    with _silence_stdout():
        for lab, ol, si, V in (('A', olA, siA, VA), ('B', olB, siB, VB)):
            chi, sg, sg2, isc = F.get_chi0_soc(V, Gk, ol, slist, kmap, invk, invs, temp, N, N, 1)
            ch = F.get_chis_chic_soc(chi, V, ol, slist, invs)
            _, lam = F.linearized_eliashberg_soc(chi.copy(), Gk, uni, P.get_initial_gap(klist, Norb, 1), V, sg, sg2,
                                                 F.get_plist(rvec, h2), slist, ol, kmap, invk, invs, isc,
                                                 N, N, 1, temp, 1, eps=1e-10)
            sig, mus = F.mkself_soc(V, kmap, invk, invs, ol, slist, hamk, eig, uni, mu, fill, temp, Nw,
                                    N, N, 1, False, False, eps=1e-9, scf_loop=300)
            out[lab] = (ch, lam, sig, mus)
    (chA, lA, sA, mA), (chB, lB, sB, mB) = out['A'], out['B']
    jd = 2*3 + 2                                          # spinless (d, d) pair in the 3x3 grid of A
    for a, b in zip(chA, chB):
        assert b.shape[:2] == (1, 1)
        assert np.abs(a[jd, jd] - b[0, 0]).max() < 1e-12*np.abs(a[jd, jd]).max()
    zz, xx, yy = (np.abs(chB[i][0, 0]).max() for i in (1, 3, 4))
    assert abs(xx - yy) > 1e-3*zz and abs(xx - zz) > 1e-3*zz           # a genuinely anisotropic case
    assert abs(lA - lB) < 1e-9*abs(lA)
    assert np.abs(sA - sB).max() < 1e-12*np.abs(sA).max() and abs(mA - mB) < 1e-12
    p = [0, 1, 3, 4]
    assert np.abs(sB[np.ix_(p, list(range(Norb)))]).max() == 0.0


def test_linearized_eliashberg_soc_returns_the_printed_lambda_and_a_finite_gap():
    """The SOC solver must return (gap, lambda) like the non-SOC one, both finite, and lambda
    must be exactly the eigenvalue the Fortran driver prints.

    A wrong or missing argtype entry shifts the argument list and the call raises before the
    solver runs.  The driver runs two eigenvalue passes and prints 'eliash=' after each; the
    PHYSICAL eigenvalue is the last one, and that is what has to come back.
    """
    st = _soc_model()
    log = {}
    with _capture_fortran_stdout(log):
        chi, sgnsig, sgnsig2, invschi = F.get_chi0_soc(
            st['Vmat'], st['Gk'], st['olist'], st['slist'], st['kmap'], st['invk'],
            st['invs'], st['temp'], st['Nx'], st['Ny'], st['Nz'],
        )
        init_delta = P.get_initial_gap(st['klist'], st['Norb'], 1)
        out = F.linearized_eliashberg_soc(
            chi, st['Gk'], st['uni'], init_delta, st['Vmat'], sgnsig, sgnsig2,
            st['plist'], st['slist'], st['olist'], st['kmap'], st['invk'],
            st['invs'], invschi, st['Nx'], st['Ny'], st['Nz'], st['temp'],
            gap_sym=1, itemax=15, arnoldi_m=0,
        )
    assert isinstance(out, tuple) and len(out) == 2, 'SOC solver must return (gap, lambda)'
    gap, lam = out
    assert gap.shape == (st['Norb'], st['Norb'], st['Nw'], len(st['kmap']))
    assert np.isfinite(gap).all()
    assert isinstance(lam, float) and np.isfinite(lam), 'lambda must be a finite float'
    printed = re.findall(r'eliash=\s*(\S+)', log['text'])
    assert printed, 'the driver should print eliash='
    assert abs(float(printed[-1].replace('E', 'e')) - lam) < 1e-12


# --------------------------------------------------------------------------- #
#  array layout handed to Fortran / q-path commensurability
# --------------------------------------------------------------------------- #
def test_pade_with_trace_accepts_a_noncontiguous_matsubara_slice():
    """G[:, :, :Niw, :] is a strided view; ndpointer would pass its raw buffer, so the
    wrapper must copy it, giving the same result as an explicitly contiguous array."""
    rng = np.random.default_rng(0)
    Norb, Nw, Nk, temp = 2, 64, 3, 0.01
    iw = (2*np.arange(Nw)+1)*np.pi*temp
    eps = rng.normal(size=(Nk, Norb))
    G = np.zeros((Norb, Norb, Nw, Nk), dtype=np.complex128)
    for o in range(Norb):
        G[o, o] = 1.0/(1j*iw[:, None]-eps[None, :, o])
    w = np.linspace(-2.0, 2.0, 7)+0.05j
    a = F.pade_with_trace(G[:, :, :40, :], 1j*iw[:40], w)
    b = F.pade_with_trace(np.ascontiguousarray(G[:, :, :40, :]), 1j*iw[:40], w)
    assert np.allclose(a, b, rtol=0, atol=1e-12)
    # and it is the exact free spectrum, -Im Tr G = sum_n delta/((w-e)^2+delta^2)
    ref = (0.05/((w.real[None, :, None]-eps[:, None, :])**2+0.05**2)).sum(axis=2)
    assert np.allclose(-a.imag, ref, rtol=1e-6)


def test_remap_gap_rejects_a_dropped_matsubara_axis():
    """remap_gap needs [Norb,Norb,Nw,Nk]; a 3-D slice used to be read as Nw=Nk."""
    klist, kmap, invk = F.gen_irr_k_TRS(4, 4, 1)
    Nk, Norb = len(klist), 2
    d = np.ones((Norb, Norb, 3, Nk), dtype=np.complex128)
    plist = np.ones(Norb)
    try:
        F.remap_gap(d[:, :, 0, :], plist, invk, 1)
    except ValueError:
        pass
    else:
        raise AssertionError('a 3-D delta0 must raise')
    one = F.remap_gap(d[:, :, :1, :], plist, invk, 1)
    assert one.shape == (Norb, Norb, 1, 16) and np.allclose(one, 1.0)


def test_mk_qlist_puts_every_q_on_the_k_mesh():
    """Hexagonal K = (2/3,-1/3) and Z on an Nz=1 mesh are not commensurate with the step
    mk_qlist picks; get_qshift needs exact mesh points, so they are snapped.  Snapping must
    not leave the same q twice in a row (Z falls onto Gamma at the start of the simple
    path and at the end of the hexagonal one), and a symmetry point that is on the mesh
    keeps its own position on the axis."""
    for brav, abc, deg in [(3, [3.0, 3.0, 5.0], [90., 90., 120.]), (0, [4.0, 4.0, 6.0], [90., 90., 90.])]:
        bvec = P.get_bvec(P.get_ptv(np.array(abc), np.array(deg), brav)[0])
        k_sets, _ = P.get_symm_line(brav)
        for N in [(64, 64, 4), (16, 16, 1)]:
            with T.silence():
                qlist, splen, xticks = P.mk_qlist(k_sets, *N, bvec)
            n = qlist*np.array(N)
            assert np.allclose(n, np.round(n), atol=1e-9)
            assert len(splen) == len(qlist) and np.all(np.diff(splen) > 0)
            assert np.all(np.any(np.diff(qlist, axis=0) != 0, axis=1))
            for k, x in zip(np.array(k_sets), xticks):
                if np.allclose(k*N, np.round(k*N)):
                    i = np.argmin(np.abs(splen-x))
                    assert np.isclose(splen[i], x) and np.allclose(qlist[i], k)


def test_get_chi_orb_list_raises_on_an_inconsistent_site_profile():
    try:
        P.get_chi_orb_list(10, [4, 5])
    except ValueError:
        pass
    else:
        raise AssertionError('site_prof not adding up to Norb must raise')
    ol, site = P.get_chi_orb_list(10, [5, 5])
    assert len(ol) == 50 and ol.flags['F_CONTIGUOUS'] and set(site.tolist()) == {1, 6}


# --------------------------------------------------------------------------- #
#  standalone runner (no pytest required)
# --------------------------------------------------------------------------- #


# --------------------------------------------------------------------------- #
#  Non-orthogonal (MLO) Green functions, FLEX and Eliashberg
# --------------------------------------------------------------------------- #
# Non-orthogonal Green functions and FLEX basis-normalization invariance.


def test_nonorthogonal_green_matches_matrix_dyson():
    ham = np.array([[[1.0, 0.2+0.3j], [0.2-0.3j, -0.4]]], dtype=np.complex128)
    overlap = np.array([[[1.3, 0.1+0.2j], [0.1-0.2j, 0.9]]], dtype=np.complex128)
    eig, uni = F.get_eig(ham, overlap)
    temp, mu, nw = 0.1, 0.2, 4
    sigma = np.zeros((2, 2, nw, 1), dtype=np.complex128)
    free = F.gen_Green0(eig, uni, mu, temp, nw)
    assert np.allclose(F.gen_green(sigma, ham, mu, temp, overlap), free, atol=1e-12)
    sigma[0, 0, :, 0] = 0.2-0.04j
    sigma[1, 1, :, 0] = -0.1-0.03j
    sigma[0, 1, :, 0] = 0.07+0.02j
    sigma[1, 0, :, 0] = 0.04-0.01j
    actual = F.gen_green(sigma, ham, mu, temp, overlap)
    assert np.allclose(F.gen_green_from_eig(sigma, eig, uni, mu, temp, overlap), actual, atol=1e-12)
    from libs.plibs._calc import _green_at, _metric_green
    wn = (2*np.arange(nw)+1)*np.pi*temp
    assert np.allclose(_green_at(sigma, ham, mu, wn, overlap), actual, atol=1e-12)
    weighted = _metric_green(actual, overlap)
    for j in range(nw):
        z = mu+1j*(2*j+1)*np.pi*temp
        expected = np.linalg.inv(z*overlap[0]-ham[0]-sigma[:, :, j, 0])
        assert np.allclose(actual[:, :, j, 0], expected, atol=1e-12)
        assert np.allclose(np.trace(weighted[:, :, j, 0]), np.trace(overlap[0] @ expected), atol=1e-12)


def test_nonorthogonal_flex_normal_and_soc_match_scaled_orthogonal_model():
    n, nw, temp, fill, scale, u = 4, 32, 0.12, 0.4, 1.7, 1.2
    m = T.one_orbital_square(Nx=n, Ny=n, Nw=nw, temp=temp, mu=-0.4, U=u)
    ham = np.ascontiguousarray(scale*m['hamk'])
    overlap = np.full_like(ham, scale)
    eig, uni = F.get_eig(ham, overlap)
    smat, cmat = F.gen_SCmatrix(m['olist'], m['site'], U=u*scale**2, J=0.0)
    ham2_r, _, slist, invs = P.spin_double_model(scale*m['ham_r'], [])
    ol2, site2 = P.spin_double_chiolist(m['olist'], m['site'], 1)
    ham2 = F.gen_ham(m['klist'], ham2_r, m['rvec'])
    ov2 = np.ascontiguousarray(np.broadcast_to(scale*np.eye(2), ham2.shape), dtype=np.complex128)
    eig2, uni2 = F.get_eig(ham2, ov2)
    vmat = F.gen_Vmatrix(ol2, slist, site2, invs, u*scale**2, 0.0)
    with T.silence():
        ref, mu_ref = F.mkself(m['Smat'], m['Cmat'], m['kmap'], m['invk'], m['olist'], m['hamk'],
                               m['eig'], m['uni'], m['mu'], fill, temp, nw, n, n, 1, False, False,
                               sub_sigma=0, eps=1e-9, scf_loop=200)
        actual, mu_actual = F.mkself(smat, cmat, m['kmap'], m['invk'], m['olist'], ham, eig, uni,
                                     m['mu'], fill, temp, nw, n, n, 1, False, False, sub_sigma=0,
                                     eps=1e-9, scf_loop=200, overlap=overlap)
        soc, mu_soc = F.mkself_soc(vmat, m['kmap'], m['invk'], invs, ol2, slist, ham2, eig2, uni2,
                                   m['mu'], 2*fill, temp, nw, n, n, 1, False, False, sub_sigma=0,
                                   eps=1e-9, scf_loop=200, overlap=ov2)
    assert abs(mu_actual-mu_ref) < 1e-8
    assert abs(mu_soc-mu_ref) < 1e-8
    assert T.rel_err(actual, scale*ref) < 1e-7
    assert T.rel_err(soc[:1, :1], actual) < 1e-7
    with T.silence():
        gref = F.gen_green(ref, m['hamk'], mu_ref, temp)
        g = F.gen_green(actual, ham, mu_actual, temp, overlap)
        gsoc = F.gen_green(soc, ham2, mu_soc, temp, ov2)
        chi_ref, _ = F.get_chi0(m['Smat'], m['Cmat'], gref, m['olist'], m['kmap'], m['invk'], temp, n, n, 1)
        chi, _ = F.get_chi0(smat, cmat, g, m['olist'], m['kmap'], m['invk'], temp, n, n, 1)
        init = P.get_initial_gap(m['klist'], 1, 1)
        dref, lam_ref = F.linearized_eliashberg(chi_ref, gref, m['uni'], init, m['Smat'], m['Cmat'],
                                                m['olist'], m['plist'], m['kmap'], m['invk'], n, n, 1,
                                                temp, 1, eps=1e-9)
        _, lam = F.linearized_eliashberg(chi, g, uni, init, smat, cmat, m['olist'], m['plist'],
                                         m['kmap'], m['invk'], n, n, 1, temp, 1, eps=1e-9, overlap=overlap)
        chis, sg, sg2, isc = F.get_chi0_soc(vmat, gsoc, ol2, slist, m['kmap'], m['invk'], invs,
                                            temp, n, n, 1)
        _, lam_soc = F.linearized_eliashberg_soc(chis, gsoc, uni2, P.get_initial_gap(m['klist'], 2, 1),
                                                 vmat, sg, sg2, np.ones(2), slist, ol2, m['kmap'], m['invk'],
                                                 invs, isc, n, n, 1, temp, 1, eps=1e-9, overlap=ov2)
        seed = np.ascontiguousarray(dref*0.01)
        d1, s1 = F.nonlinear_eliashberg(seed.copy(), gref.copy(), m['hamk'], m['Smat'], m['Cmat'],
                                        m['olist'], m['plist'], m['kmap'], m['invk'], mu_ref, temp, 1, n, n, 1,
                                        sw_sigma=True, sw_Vconst=True, itemax=2, m_diis=1,
                                        sw_amp_newton=False, gap_min=0.0, sub_sigma=0)
        d2, s2 = F.nonlinear_eliashberg(scale*seed.copy(), g.copy(), ham, smat, cmat, m['olist'], m['plist'],
                                        m['kmap'], m['invk'], mu_actual, temp, 1, n, n, 1,
                                        sw_sigma=True, sw_Vconst=True, itemax=2, m_diis=1,
                                        sw_amp_newton=False, gap_min=0.0, sub_sigma=0, overlap=overlap)
    assert abs(lam-lam_ref) < 1e-8
    assert abs(lam_soc-lam_ref) < 1e-8
    assert T.rel_err(d2, scale*d1) < 1e-7
    assert T.rel_err(s2, scale*s1) < 1e-7


def test_nonorthogonal_multiorbital_flex_soc_matches_nosoc():
    n, temp, fill = 4, 0.1, 0.8
    m = T.two_orbital_square(Nx=n, Ny=n, Nw=16, temp=temp, mu=-0.2, U=0.5, J=0.05)
    sr = np.zeros_like(m['ham_r'])
    sr[0] = [[1.2, 0.15], [0.15, 0.9]]
    sr[1] = sr[2] = [[0.08, 0.02], [0.02, -0.03]]
    ham, overlap = F.gen_ham(m['klist'], m['ham_r'], m['rvec'], Ovl_r=sr)
    eig, uni = F.get_eig(ham, overlap)
    ham2_r, sr2, slist, invs = P.spin_double_model(m['ham_r'], sr)
    ham2, overlap2 = F.gen_ham(m['klist'], ham2_r, m['rvec'], Ovl_r=sr2)
    eig2, uni2 = F.get_eig(ham2, overlap2)
    ol2, site2 = P.spin_double_chiolist(m['olist'], m['site'], 2)
    vmat = F.gen_Vmatrix(ol2, slist, site2, invs, 0.5, 0.05)
    grids = [None]
    if importlib.util.find_spec('sparse_ir') is not None:
        grids.append(P.ir_grid(temp, 10.0, eps=1e-8))
    for grid in grids:
        nw = 16 if grid is None else grid['Nw']
        try:
            P.set_freq_grid(grid)
            with T.silence():
                normal, mu1 = F.mkself(m['Smat'], m['Cmat'], m['kmap'], m['invk'], m['olist'], ham, eig, uni,
                                       m['mu'], fill, temp, nw, n, n, 1, False, False, sub_sigma=0,
                                       eps=1e-9, scf_loop=200, overlap=overlap)
                soc, mu2 = F.mkself_soc(vmat, m['kmap'], m['invk'], invs, ol2, slist, ham2, eig2, uni2,
                                        m['mu'], 2*fill, temp, nw, n, n, 1, False, False, sub_sigma=0,
                                        eps=1e-9, scf_loop=200, overlap=overlap2)
            assert abs(mu1-mu2) < 1e-8
            assert T.rel_err(normal, soc[:2, :2]) < 1e-7
        finally:
            P.set_freq_grid(None)


def test_saved_gap_checks_mesh_soc_and_legacy_shape(tmp_path):
    from libs.plibs import _calc

    mesh, temp = (4, 2, 1), 0.1
    nk = len(F.gen_irr_k_TRS(*mesh)[0])
    gap = np.ones((1, 1, 8, nk), dtype=np.complex128)
    with contextlib.chdir(tmp_path):
        _calc._save_gap(gap, temp, mesh, soc=False)
        assert np.array_equal(np.load('gap.npy', mmap_mode='r'), gap)
        assert np.array_equal(_calc._load_gap(temp, mesh, False, gap.shape), gap)
        for other_mesh, soc in (((2, 4, 1), False), (mesh, True)):
            error = T.assert_raises(ValueError, _calc._load_gap, temp, other_mesh, soc, gap.shape)
            assert 'k-mesh' in str(error) and 'SOC' in str(error)
        assert _calc._load_gap(2*temp, mesh, False, gap.shape) is None
        np.save('gap.npy', gap)  # pre-metadata files, with and without the frequency sidecar
        assert np.array_equal(_calc._load_gap(temp, mesh, False, gap.shape), gap)
        assert _calc._load_gap(2*temp, mesh, False, gap.shape) is None
        os.unlink('gap_iw.npy')
        assert np.array_equal(_calc._load_gap(temp, mesh, False, gap.shape), gap)
        for shape in ((2, 2, 8, nk), (1, 1, 8, nk+1), (1, 1, 8)):
            np.save('gap.npy', np.zeros(shape))
            error = T.assert_raises(ValueError, _calc._load_gap, temp, mesh, False, gap.shape)
            assert 'gap shape' in str(error)


def test_output_fk_soc_spin_order(tmp_path):
    from libs.plibs import _calc

    mesh, nw, temp = (2, 2, 1), 8, 0.1
    rvec = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0]], dtype=float)
    ham = np.array([np.eye(4)*v for v in (0.1, -0.25, -0.25)], dtype=np.complex128)
    slist = np.array([1, 1, -1, -1])
    partner = np.array([2, 3, 0, 1])
    with contextlib.chdir(tmp_path):
        for sym, sign in ((0, -1), (-1, 1)):
            gap = np.zeros((4, 4, nw, 4), dtype=np.complex128)
            for i in (0, 1):
                gap[i, partner[i]] = i+1
                gap[partner[i], i] = sign*(i+1)
            for order, explicit in (([0, 1, 2, 3], False), ([0, 2, 1, 3], False), ([0, 3, 1, 2], True)):
                default = order == [0, 1, 2, 3]
                labels = None if default else slist[order]
                invs = np.argsort(order)[partner[order]] + 1 if explicit else None
                _calc._save_gap(gap[order][:, order].copy(), temp, mesh, soc=True)
                P.output_Fk(*mesh, nw, ham, [], rvec, np.ones(4), 0.0, temp, False,
                            sw_soc=True, slist=labels, invs=invs, gap_sym=sym)
                trace = np.loadtxt('Fk_tr.dat')[:, 2:]
                if default:
                    reference = trace
                    assert np.max(np.abs(reference)) > 1.0
                else:
                    np.testing.assert_allclose(trace, reference)


def test_linearized_flex_gap_reloads_its_sigma(tmp_path):
    mesh, nw, temp = (2, 2, 1), 8, 0.1
    for soc in (False, True):
        st = _tiny_one_orbital_model(*mesh, nw, temp)
        ham, rvec = st['ham_r'], st['rvec']
        if soc:
            ham, _, slist, invs = P.spin_double_model(ham, [])
        common = (*mesh, nw, ham, [], rvec)
        plist = np.ones(ham.shape[1])
        olist, site = P.get_chi_orb_list(len(plist), [len(plist)])
        folder = tmp_path / ('soc' if soc else 'normal')
        folder.mkdir()
        with contextlib.chdir(folder), T.silence():
            np.savez('self_en', np.full((len(plist), len(plist), nw, len(st['klist'])), 10j), 50.)
            if soc:
                P.calc_lin_eliash_soc(*common, 0., temp, olist, slist, plist, invs, site, False, 0.1, 0.,
                                      1., 0, True, False, True, False)
            else:
                P.calc_lin_eliashberg_eq(*common, olist, site, plist, 0., temp, 0, True, False, 0.1, 0.,
                                         0.5, False, True, False)
            iw, sigma = P.output_Fk(*common, plist, 0., temp, True, sw_soc=soc)
            with np.load('self_en.npz') as saved:
                np.testing.assert_array_equal(saved['mesh'], mesh)
                np.testing.assert_array_equal(saved['iw'], iw)
                np.testing.assert_array_equal(saved['arr_0'][0, 0, :, 0], sigma)
                assert np.max(np.abs(sigma)) < 1.0
            assert np.isfinite(np.loadtxt('Fk_tr.dat')).all()


def test_sigma_archive_mesh_and_legacy_shape_checks(tmp_path):
    from libs.plibs import _calc

    mesh = (4, 2, 1)
    nk = len(F.gen_irr_k_TRS(*mesh)[0])
    temp, nw, mu = 0.05, 3, -0.4
    sigma = np.ones((1, 1, nw, nk), dtype=np.complex128)
    with contextlib.chdir(tmp_path):
        _calc._save_sigma(sigma, mu, temp, mesh)
        # Exchanging axes preserves both the full and irreducible point counts.
        error = T.assert_raises(ValueError, _calc._load_sigma_from_file, temp, nw, (2, 4, 1), (nk, 1))
        assert 'k-mesh' in str(error)
        for metadata in ({}, {'iw': P.uniform_fermion_frequencies(temp, nw)}):
            np.savez('self_en', sigma, mu, **metadata)
            loaded, mu_read = _calc._load_sigma_from_file(temp, nw, mesh, (nk, 1))
            assert np.array_equal(loaded, sigma) and mu_read == mu
            for bands in ((nk - 1, 1), (nk + 1, 1), (nk, 2)):
                error = T.assert_raises(ValueError, _calc._load_sigma_from_file, temp, nw, mesh, bands)
                assert 'Sigma shape' in str(error)


def test_green_rejects_incompatible_sigma_shapes():
    st = _tiny_one_orbital_model()
    nk = len(st['klist'])
    for shape in ((1, 1, 4, nk-1), (2, 2, 4, nk), (1, 1, nk)):
        sigma = np.zeros(shape, dtype=np.complex128)
        T.assert_raises(ValueError, F.gen_green, sigma, st['hamk'], 0, st['temp'])
        T.assert_raises(ValueError, F.gen_green_from_eig, sigma, st['eig'], st['uni'], 0, st['temp'])


def test_nonorthogonal_reload_uses_overlap_for_both_spin_paths(tmp_path):
    from libs.plibs import _calc
    cwd = os.getcwd()
    os.chdir(tmp_path)   # _save_sigma / the reload use the working directory
    try:
        n, nw, temp, mu = 4, 8, 0.1, -0.2
        m = T.one_orbital_square(Nx=n, Ny=n, Nw=nw, temp=temp, mu=mu)
        sr = np.zeros_like(m['ham_r'])
        sr[0, 0, 0] = 1.4
        state = _calc._prepare_kspace_state(n, n, 1, m['ham_r'], sr, m['rvec'], need_ham=True)
        sigma = np.full((1, 1, nw, len(m['klist'])), 0.2-0.1j, dtype=np.complex128)
        _calc._save_sigma(sigma, mu, temp, (n, n, 1))
        with T.silence():
            result = _calc._prepare_green_state_normal(state, m['olist'], (m['Smat'], m['Cmat']), mu, 0.5,
                                                       temp, nw, n, n, 1, True, sw_from_file=True)
        assert np.allclose(result['Gk'], F.gen_green(sigma, state['ham_k'], mu, temp, state['overlap_k']))
        ham2_r, sr2, slist, invs = P.spin_double_model(m['ham_r'], sr)
        state2 = _calc._prepare_kspace_state(n, n, 1, ham2_r, sr2, m['rvec'], need_ham=True)
        ol2, site2 = P.spin_double_chiolist(m['olist'], m['site'], 1)
        vmat = F.gen_Vmatrix(ol2, slist, site2, invs, 0.0, 0.0)
        sigma2 = np.zeros((2, 2, nw, len(m['klist'])), dtype=np.complex128)
        sigma2[0, 0] = sigma2[1, 1] = sigma[0, 0]
        _calc._save_sigma(sigma2, mu, temp, (n, n, 1))
        with T.silence():
            result2 = _calc._prepare_green_state_soc(state2, ol2, slist, invs, vmat, mu, 1.0, temp, nw,
                                                     n, n, 1, True, sw_from_file=True)
        assert np.allclose(result2['Gk'], F.gen_green(sigma2, state2['ham_k'], mu, temp, state2['overlap_k']))
    finally:
        os.chdir(cwd)


def test_nonorthogonal_flex_with_soc_matches_scaled_orthogonal_model():
    n, nw, temp, scale, u, j = 4, 12, 0.1, 1.5, 0.4, 0.05
    m = _soc_model(Nx=n, Ny=n, Nw=nw, temp=temp, U=u, J=j)
    ham = F.gen_ham(m['klist'], m['ham_r'], m['rvec'])
    ham_scaled = np.ascontiguousarray(scale*ham)
    overlap = np.ascontiguousarray(np.broadcast_to(scale*np.eye(m['Norb']), ham.shape), dtype=np.complex128)
    eig, uni = F.get_eig(ham_scaled, overlap)
    vmat = F.gen_Vmatrix(m['olist'], m['slist'], m['site'], m['invs'], u*scale**2, j*scale**2)
    common = (m['kmap'], m['invk'], m['invs'], m['olist'], m['slist'])
    with T.silence():
        ref, mu_ref = F.mkself_soc(m['Vmat'], *common, ham, m['eig'], m['uni'], 0.0, 2.0, temp, nw,
                                   n, n, 1, False, False, sub_sigma=0, eps=1e-9, scf_loop=200)
        actual, mu_actual = F.mkself_soc(vmat, *common, ham_scaled, eig, uni, 0.0, 2.0, temp, nw,
                                         n, n, 1, False, False, sub_sigma=0, eps=1e-9, scf_loop=200,
                                         overlap=overlap)
    assert abs(mu_actual-mu_ref) < 1e-8
    assert T.rel_err(actual, scale*ref) < 1e-7


def test_nonorthogonal_chi0_tail_correction_is_second_order():
    """chi0_ref_tau's tau=0 jump: G0 jumps by S(k)^-1, not 1, so J(q) is a k-convolution of S^-1 and rho.
    With the identity in its place the tail-corrected chi0 stays O(1/Nw) on an MLO basis."""
    n, temp, mu = 8, 0.1, -0.2
    m = T.two_orbital_square(Nx=n, Ny=n, Nw=16, temp=temp, mu=mu, U=0.5, J=0.05)
    sr = np.zeros_like(m['ham_r'])
    sr[0] = [[1.2, 0.15], [0.15, 0.9]]
    sr[1] = sr[2] = [[0.08, 0.02], [0.02, -0.03]]
    ham, overlap = F.gen_ham(m['klist'], m['ham_r'], m['rvec'], Ovl_r=sr)
    eig, uni = F.get_eig(ham, overlap)

    def chi(Nw, tail):
        G = F.gen_Green0(eig, uni, mu, temp, Nw)
        with T.silence():
            if tail:
                c = F.get_chi0_tail(m['Smat'], m['Cmat'], G, eig, uni, m['olist'], m['kmap'], m['invk'],
                                    mu, temp, n, n, 1)[0]
            else:
                c = F.get_chi0(m['Smat'], m['Cmat'], G, m['olist'], m['kmap'], m['invk'], temp, n, n, 1)[0]
        return c[:, :, :4]
    ref = 2*chi(8192, False)-chi(4096, False)    # Richardson: plain convolution is O(1/Nw)
    e64, e128 = T.rel_err(chi(64, True), ref), T.rel_err(chi(128, True), ref)
    assert e128 < 0.3*e64, (e64, e128)          # second order: ~1/4 per doubling (first order: 1/2)
    assert e128 < 1e-3


def test_mlo_orbital_normalization_keeps_bands_and_fixes_the_local_norm():
    """normalize_mlo_orbitals: S_aa(R=0) -> 1 with the bands unchanged (ecalj MLOs are not normalized)."""
    m = T.two_orbital_square(Nx=4, Ny=4, Nw=8, temp=0.1, mu=-0.2)
    sr = np.zeros_like(m['ham_r'])
    sr[0] = [[0.02, 0.003], [0.003, 0.5]]
    sr[1] = sr[2] = [[0.001, 0.0005], [0.0005, -0.02]]
    hr = m['ham_r']*np.sqrt(np.outer(sr[0].diagonal().real, sr[0].diagonal().real))
    h1, s1 = P.normalize_mlo_orbitals(m['rvec'], hr, sr)
    i0 = np.flatnonzero((np.abs(m['rvec']) < 1e-9).all(1))[0]
    assert np.allclose(s1[i0].diagonal(), 1.0)
    e0 = F.get_eig(*F.gen_ham(m['klist'], hr, m['rvec'], Ovl_r=sr), sw=False)
    e1 = F.get_eig(*F.gen_ham(m['klist'], h1, m['rvec'], Ovl_r=s1), sw=False)
    assert np.allclose(e0, e1, atol=1e-10)


def test_nonorthogonal_flex_is_covariant_under_an_orbital_rescaling():
    """Rescaling the orbitals by W = diag(w) (H, S -> W^-1 H W^-1, W^-1 S W^-1, the vertex by the four w's of its
    orbital pair indices) is the same physics: mu and the Stoner factor are unchanged and Sigma -> W^-1 Sigma W^-1.
    A FLEX that dropped S from G^-1 (the pre-MLO code) breaks this, unlike the scalar-overlap checks above."""
    n, temp, fill, nw = 4, 0.1, 0.8, 32
    m = T.two_orbital_square(Nx=n, Ny=n, Nw=16, temp=temp, mu=-0.2, U=1.0, J=0.1)
    sr = np.zeros_like(m['ham_r'])
    sr[0] = [[1.2, 0.15], [0.15, 0.9]]
    sr[1] = sr[2] = [[0.08, 0.02], [0.02, -0.03]]
    w = np.array([0.4, 1.6])
    fac = np.array([w[a-1]*w[b-1] for a, b in m['olist']])
    models = {'norm': (m['ham_r'], sr, m['Smat'], m['Cmat']),
              'raw': (m['ham_r']/np.outer(w, w), sr/np.outer(w, w), m['Smat']/np.outer(fac, fac),
                      m['Cmat']/np.outer(fac, fac))}
    res = {}
    for tag, (hr, s_r, smat, cmat) in models.items():
        ham, overlap = F.gen_ham(m['klist'], hr, m['rvec'], Ovl_r=s_r)
        eig, uni = F.get_eig(ham, overlap)
        with T.silence():
            sigma, mu = F.mkself(smat, cmat, m['kmap'], m['invk'], m['olist'], ham, eig, uni, m['mu'], fill, temp,
                                 nw, n, n, 1, False, False, sub_sigma=1, eps=1e-10, scf_loop=300, overlap=overlap)
            g = F.gen_green(sigma, ham, mu, temp, overlap=overlap)
            _, stoner = F.get_chi0(smat, cmat, g, m['olist'], m['kmap'], m['invk'], temp, n, n, 1)
        res[tag] = (sigma, mu, stoner)
    (s1, mu1, st1), (s2, mu2, st2) = res['norm'], res['raw']
    assert abs(mu1-mu2) < 1e-8 and abs(st1-st2) < 1e-8
    assert T.rel_err(s2, s1/np.outer(w, w)[:, :, None, None]) < 1e-7


# --------------------------------------------------------------------------- #
#  Phonon-mediated pairing from EPA
# --------------------------------------------------------------------------- #
# Phonon-mediated pairing from EPA data (plibs.epa_pairing_vertex) and its entry into the
# linearized Eliashberg equation (flibs.linearized_eliashberg(..., vph=...)).
#
#   * vph enters V_Delta with the sign and weight of the spin/charge vertex: for a single band at
#     U = 0 the Eliashberg eigenvalue equals that of the isotropic gap equation
#     lambda Delta_n = -T sum_m W(w_n - w_m) <1/(w_m^2 + xi^2)>_k Delta_m, solved directly;
#   * epa_pairing_vertex builds W from the EPA table so that the Fermi-surface average of its
#     band-basis amplitude is -sum_nu <g^2>_FS D_nu, i.e. lambda = 2 N_F sum_nu <g^2>/w_nu;
#   * the overlap factor eta equals the explicit double Fermi-surface sum it stands for.


def _square(t=-0.25):
    rvec = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]], dtype=np.float64)
    ham_r = np.zeros((5, 1, 1), dtype=np.complex128)
    ham_r[1:, 0, 0] = t
    return rvec, ham_r


def _two_orbital(hyb=0.0):
    """Two square-lattice orbitals on one or two sites, coupled by an on-site hybridization."""
    rvec, h1 = _square()
    ham_r = np.zeros((5, 2, 2), dtype=np.complex128)
    ham_r[:, 0, 0] = h1[:, 0, 0]
    ham_r[:, 1, 1] = 0.8*h1[:, 0, 0]
    ham_r[0, 1, 1] = 0.05
    ham_r[0, 0, 1] = ham_r[0, 1, 0] = hyb
    return rvec, ham_r


def _write_epa(path, edge=(0.4, 0.45), step=(-0.1, 0.1), nbin=(8, 8), wcm=(200.0, 350.0), seed=0):
    rng = np.random.default_rng(seed)
    nm = len(wcm)
    lines = [f'{2:8d}{nm:8d}'] + [f'{e:14.8f}{s:14.8f}{n:8d}' for e, s, n in zip(edge, step, nbin)]
    lines.append(''.join(f'{w:18.8e}' for w in wcm))
    for ii in range(2):
        for jj in range(nbin[ii]):
            for kk in range(nbin[ii]):
                lines.append(f'{ii+1:8d}{jj+1:8d}{kk+1:8d}'
                             + ''.join(f'{x:18.8e}' for x in rng.uniform(1e-3, 5e-3, nm)))
    open(path, 'w').write('\n'.join(lines)+'\n')


def test_vph_enters_the_eliashberg_kernel_as_a_retarded_attraction():
    Nx = Ny = 16
    Nw, temp, mu = 64, 0.02, -0.1
    rvec, ham_r = _square()
    klist, kmap, invk = F.gen_irr_k_TRS(Nx, Ny, 1)
    eig, uni = F.get_eig(F.gen_ham(klist, ham_r, rvec))
    Gk = F.gen_Green0(eig, uni, mu=mu, temp=temp, Nw=Nw)
    olist, site = P.get_chi_orb_list(1, [1])
    Smat = Cmat = np.zeros((1, 1))
    vj = 2*np.pi*temp*np.arange(Nw)
    W = -0.004*2*0.03/(vj**2+0.03**2)
    with contextlib.redirect_stdout(io.StringIO()):
        chi, _ = F.get_chi0(Smat, Cmat, Gk, olist, kmap, invk, temp, Nx, Ny, 1)
        _, lam = F.linearized_eliashberg(chi, Gk, uni, P.get_initial_gap(klist, 1, 0), Smat, Cmat, olist,
                                         F.get_plist(rvec, ham_r), kmap, invk, Nx, Ny, 1, temp, gap_sym=0,
                                         eps=1e-9, vph=W[None, None, :])
    _, klf = P.gen_klist(Nx, Ny, 1, sw_pp=False)
    xi = P.get_eigs(klf, ham_r, [], rvec)[0][:, 0]-mu
    n = np.arange(-Nw, Nw)
    wn = (2*n+1)*np.pi*temp
    chim = (1/(wn[None, :]**2+xi[:, None]**2)).mean(axis=0)
    d = (n[:, None]-n[None, :]) % (2*Nw)          # the circular 2Nw convolution of the solver
    Wc = np.where(d < Nw, W[np.minimum(d, Nw-1)], np.where(d == Nw, 0.0, W[np.minimum(2*Nw-d, Nw-1)]))
    ref = np.linalg.eigvals(-temp*Wc*chim[None, :]).real.max()
    assert lam > 0 and abs(lam-ref) < 1e-8*ref


def test_epa_vertex_of_one_band_is_the_fermi_surface_coupling(tmp_path):
    _write_epa(str(tmp_path/'x.epa.e'))
    rvec, ham_r = _square()
    olist, site = P.get_chi_orb_list(1, [1])
    temp, mu, Nw = 0.01, 0.42, 16
    with contextlib.redirect_stdout(io.StringIO()):
        vph, info = P.epa_pairing_vertex(str(tmp_path/'x.epa.e'), ham_r+np.eye(1)*0.42*(np.arange(5) == 0)[:, None, None],
                                         [], rvec, 24, 24, 1, olist, site, mu, temp, Nw, gap_sym=0)
    assert abs(info['eta']-1.0) < 1e-12                       # one orbital: no overlap reduction
    _, _, edge, step, nbin, wavg, gavg = P.read_epa_output(str(tmp_path/'x.epa.e'))
    vj = 2*np.pi*temp*np.arange(Nw)
    W = -(info['g2_FS'][:, None]*2*wavg[:, None]/(vj**2+wavg[:, None]**2)).sum(axis=0)
    assert np.abs(vph[0, 0]-W).max() < 1e-14
    assert abs(info['lambda']-2*info['N_F']*np.sum(info['g2_FS']/wavg)) < 1e-12
    assert info['g2_FS'].min() >= gavg[gavg > 0].min() and info['g2_FS'].max() <= gavg.max()


def test_eta_is_the_fermi_surface_average_of_the_site_projected_overlaps(tmp_path):
    """eta = <sum_site |<u'|P_site|u>|^2>_FS,FS, the double sum written out, for one and two sites;
    two decoupled orbitals on one site give (Wa^2 + Wc^2)/(Wa + Wc)^2 with Wa, Wc their Fermi-window
    weights (no pair hopping between them: 1/2 for equal weights)."""
    _write_epa(str(tmp_path/'x.epa.e'))
    temp, mu, N = 0.02, 0.0, 12
    for hyb, prof in ((0.0, [2]), (0.07, [2]), (0.07, [1, 1])):
        rvec, ham_r = _two_orbital(hyb)
        olist, site = P.get_chi_orb_list(2, prof)
        with contextlib.redirect_stdout(io.StringIO()):
            _, info = P.epa_pairing_vertex(str(tmp_path/'x.epa.e'), ham_r, [], rvec, N, N, 1, olist, site,
                                           mu, temp, 4, gap_sym=0)
        _, _, eig, uni, _ = P.get_emesh(N, N, 1, ham_r, [], rvec, np.eye(3), sw_uni=True)
        w = (0.25/temp/np.cosh(0.5*(eig-mu)/temp)**2).ravel()
        u = np.conj(uni).reshape(-1, 2)                         # rows: <a|u_kn>
        blocks = [[0, 1]] if len(prof) == 1 else [[0], [1]]
        amp = sum(np.abs(u[:, b].conj().dot(u[:, b].T))**2 for b in blocks)
        ref = w.dot(amp).dot(w)/w.sum()**2
        assert abs(info['eta']-ref) < 1e-10*ref, (hyb, prof)
        if hyb == 0.0:                                          # decoupled: (Wa^2 + Wc^2)/(Wa + Wc)^2
            wb = (0.25/temp/np.cosh(0.5*(eig-mu)/temp)**2).sum(axis=0)
            assert abs(info['eta']-(wb**2).sum()/wb.sum()**2) < 1e-6  # eigenvectors mix at crossings


if __name__ == '__main__':
    import _tools
    sys.exit(_tools.run_standalone(globals()))
