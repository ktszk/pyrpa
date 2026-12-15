"""Checked, C-order bindings of the native kernels behind plibs.

  fbulk.f90        homogeneous Eilenberger: (g, f), gap equation, superfluid density
  fmesh.f90        band projection of a mesh self-energy, irreducible k map, model-FS
                   radii, London Fourier sum
  fresolvent.f90   non-orthogonal CPA, streamed resolvent trace and sampled Green function
  feilenberger.f90 surface chords and frequency-summed spin-projected chords

Each wrapper checks the shapes and passes C-order arrays (the Fortran side reads the
reversed index order).  Internal: plibs calls them as libs.flibs._kernels.<name>, and
libs.flibs does not re-export them.
"""
from ctypes import c_double as Real, c_int64 as Int

import numpy as np
from ._loader import _lib, c_array

__all__ = []      # internal bindings, see the module docstring

F = c_array(np.float64)
Z = c_array(np.complex128)
I = c_array(np.int64)


def _bind(name, *args):
    """The library function `name` with its argtypes set (Doc/gen_internals.py follows these)."""
    fn = getattr(_lib, name)
    fn.argtypes = list(args)
    fn.restype = None
    return fn


_bulk = _bind('bulk_gap_native', F, F, F, F, Int, Int, Real, Real, Real, Int, Real)
_density = _bind('superfluid_native', F, F, F, Int, Int, Real)
_gf = _bind('uniform_gf', Z, Z, Z, Z, F, Int, Int, Real, Real, Int, Real, Int)
_probe = _bind('impurity_probe', F, F, F, F, Int, Int, Real, Real, Real, Real, Int)
_gap = _bind('uniform_gap', F, Z, Z, F, Int, Int, Real, Real, Int, Real, Int, Real, Real, Real, Int)
_project = _bind('band_diag_linear', Z, Z, Z, I, F, Int, Int, Int, Int, Int)
_symmetry = _bind('symm_map', I, I, I, I, I, Int, Int)


def _vector(a, dtype):
    v = np.ascontiguousarray(a, dtype=dtype)
    if v.ndim != 1:
        raise ValueError('expected a one-dimensional array')
    return v


def _fields(omega, phi, weights, dtype=complex):
    om = _vector(omega, dtype)
    p = _vector(phi, dtype)
    w = _vector(weights, float)
    norm = w.sum()
    if len(w) != len(p) or not np.isfinite(norm) or norm <= 0:
        raise ValueError('need one weight per FS point and a positive weight sum')
    return om, p, w / norm


def impurity_probe(omega, phi, weights, gamma, cimp, probe, eps, itemax):
    """Sum <phi f> over positive frequencies for a real zero-field impurity probe."""
    om, p, w = _fields(omega, phi, weights, float)
    projected = np.empty(1, dtype=float)
    _probe(projected, om, p, w, len(p), len(om), gamma, cimp, probe, eps, itemax)
    return float(projected[0])


def uniform_gf(omega, delta, weights, gamma, cimp, method, eps, itemax):
    """Homogeneous (g, f) [Nfs, Nw] for a fixed gap with the self-consistent T-matrix
    impurity self-energy (rate gamma, cotangent cimp); the weights are normalized here."""
    om, p, w = _fields(omega, delta, weights)
    g = np.empty((len(p), len(om)), complex)
    f = np.empty_like(g)
    _gf(g, f, om, p, w, *g.shape, gamma, cimp, method == 'riccati', eps, itemax)
    return g, f


def uniform_gap(temp, weights, phi, omega, gamma, cimp, coupling, method, h, initial, eps, itemax, mix,
                *, warm=False):
    """Gap amplitude of the homogeneous gap equation at Zeeman energy h (0 if it collapses).
    The clean case on real frequencies goes to bulk_gap.  warm=True carries the impurity
    fields over from one gap update to the next (the surface solver's bulk reference)."""
    om, p, w = _fields(omega, phi, weights)
    om = om + 1j*h
    if gamma == 0 and method == 'normalization' and not om.imag.any():
        return bulk_gap(initial, p, w, om.real, temp, coupling, eps, itemax, mix)
    d = np.array([initial], dtype=float)
    _gap(d, om, p, w, len(p), len(om), gamma, cimp, method == 'riccati', eps, itemax,
         temp, coupling, mix, warm)
    return float(d[0])


def bulk_gap(initial, phi, weights, omega, temp, coupling, eps, itemax, mix):
    """Clean homogeneous gap amplitude D: fixed point of
    D = lambda 2T sum_n <|phi|^2 D / sqrt(w_n^2 + |phi|^2 D^2)>_FS (0 if it collapses)."""
    d = np.array([initial], dtype=float)
    a = np.abs(_vector(phi, complex))**2
    w, om = _vector(weights, float), _vector(omega, float)
    if len(w) != len(a):
        raise ValueError('one weight per FS point required')
    _bulk(d, a, w, om, len(w), len(om), temp, coupling, eps, itemax, mix)
    return float(d[0])


def superfluid_factor(d2, omega, temp):
    """2T sum_n d2 / (w_n^2 + d2)^(3/2) for each FS point with squared gap d2."""
    d2, om = _vector(d2, float), _vector(omega, float)
    out = np.empty_like(d2)
    _density(out, d2, om, len(d2), len(om), temp)
    return out


def band_diag_linear(sig, uni, corners):
    """Sigma_nn(k, e) [Nk, Norb, Ne]: the mesh self-energy sig [Nm, Norb, Norb, Ne] combined over
    the corners [(weights [Nk], mesh indices [Nk]), ...] of each k and projected with uni."""
    sig, uni = np.ascontiguousarray(sig, complex), np.ascontiguousarray(uni, complex)
    nk, nb, _ = uni.shape
    nm, _, _, ne = sig.shape
    weights, indices = zip(*corners)
    w = np.ascontiguousarray(weights, float)
    idx = np.ascontiguousarray(indices, np.int64)
    if (uni.shape[2] != nb or sig.shape[1:3] != (nb, nb) or idx.shape != (len(corners), nk)
            or idx.shape != w.shape or np.any(idx < 0) or np.any(idx >= nm)):
        raise ValueError('inconsistent mesh or orbital dimensions in band projection')
    out = np.empty((nk, nb, ne), complex)
    _project(out, sig, uni, idx, w, ne, nb, nk, nm, len(corners))
    return out


def symmetry_map(mesh, operations):
    """(representative flat indices, inv [Nk, 2]) of the periodic mesh under integer 3x3
    operations: the first point in flat order represents its star, and the first operation
    reaching a point is recorded."""
    mesh = np.ascontiguousarray(mesh, np.int64)
    ops = np.asarray(operations)
    if mesh.shape != (3,) or np.any(mesh <= 0):
        raise ValueError('expected three positive mesh dimensions')
    if ops.ndim != 3 or ops.shape[1:] != (3, 3) or not np.array_equal(ops, np.rint(ops)):
        raise ValueError('expected integral 3x3 symmetry operations')
    nk = int(np.prod(mesh))
    inv = np.empty((nk, 2), np.int64)
    reps = np.empty(nk, np.int64)
    count = np.empty(1, np.int64)
    _symmetry(inv, reps, count, np.ascontiguousarray(ops, np.int64), mesh, nk, len(ops))
    return reps[:count[0]], inv


_cpa = _bind('cpa_overlap', Z, Z, Z, Z, Z, Z, Real, Real, Real, Int, Int, Int, Int, I)
_trace = _bind('spectral_trace', F, Z, Z, Z, Z, Int, Int, Int, Int, I)
_green = _bind('sampled_green', Z, Z, Z, Z, Z, Int, Int, Int, Int, I)


def cpa_overlap(sigma, ham, overlap, va, vb, z, x, pp, tol, limit):
    """Non-orthogonal CPA self-consistency, updating sigma [Nw, Norb, Norb] in place.
    Raises LinAlgError for a singular matrix and RuntimeError without convergence."""
    nk, n, _ = ham.shape
    if (ham.shape[2] != n or overlap.shape != ham.shape or va.shape != (n, n) or vb.shape != (n, n)
            or z.ndim != 1 or sigma.shape != (len(z), n, n) or not sigma.flags.writeable):
        raise ValueError('invalid CPA buffers')
    status = np.empty(len(z), np.int64)
    _cpa(sigma, ham, overlap, va, vb, z, x, pp, tol, limit, n, nk, len(z), status)
    bad = np.flatnonzero(status)
    if len(bad):
        i = bad[0]
        if status[i] < 0:
            raise np.linalg.LinAlgError(f'solve_cpa: singular matrix at frequency index {i}')
        raise RuntimeError(f'solve_cpa: frequency index {i} did not converge after {limit} iterations')
    return sigma


def resolvent(ham, overlap, sigma, z, *, trace):
    """[(z S - H - Sigma)^-1]: trace=True streams -Im Tr(S G)/pi [Nk, Nw] for a local
    Sigma [Nw, Norb, Norb] (CPA spectrum); trace=False returns G [Norb, Norb, Nw, Nk] for
    Sigma(k) in the same layout.  A singular point is set to zero with a warning in the
    orthogonal trace and raises LinAlgError otherwise."""
    h = np.ascontiguousarray(ham, complex)
    nk, n, _ = h.shape
    z = _vector(z, complex)
    nw = len(z)
    sig = np.ascontiguousarray(sigma, complex)
    s = np.eye(n, dtype=complex)[None] if overlap is None else np.ascontiguousarray(overlap, complex)
    if h.shape[2] != n or not n or (overlap is not None and s.shape != h.shape):
        raise ValueError('expected matching square Hamiltonian and overlap matrices')
    if sig.shape != ((nw, n, n) if trace else (n, n, nw, nk)):
        raise ValueError('self-energy shape does not match the frequency mesh and Hamiltonian')
    out = np.empty((nk, nw)) if trace else np.empty_like(sig)
    failed = np.empty(1, np.int64)
    kernel = _trace if trace else _green
    kernel(out, h, s, sig, z, n, nk, nw, len(s), failed)
    if failed[0]:
        if not trace or overlap is not None:
            raise np.linalg.LinAlgError('singular Green function matrix')
        print(f'Warning: set {failed[0]} singular CPA spectral points to zero', flush=True)
    return out


_surface = _bind('surface_chords', Z, Z, Z, Z, Z, Z, Z, F, Int, Int, Int, Int, Int)
_spin = _bind('spin_project', Z, Z, Z, Z, Z, Real, Real, Int, Int, Int, Int, Int)


def surface_chords(amp, pout, pin, omega, step, sigf):
    """Scalar Riccati g, f on the unfolded surface chords (incoming branch x=L..0, then
    outgoing x=0..L) built from the gap amplitude amp [Ng] and the form factors pin, pout
    [Nchord]; step = ds/hbar v_F per chord.  Returns (g_out, f_out, g_in, f_in) [Ng, Nchord, Nw]."""
    amp, pout, pin = (_vector(v, complex) for v in (amp, pout, pin))
    step = _vector(step, float)
    om = np.ascontiguousarray(np.atleast_2d(omega), complex)
    ng, nc, nw = len(amp), len(pout), om.shape[-1]
    sf = np.zeros((1, nw), complex) if sigf is None else np.ascontiguousarray(sigf, complex)
    if (len(pin) != nc or len(step) != nc or not ng or om.shape not in ((1, nw), (ng, nw))
            or sf.shape not in ((1, nw), (ng, nw))):
        raise ValueError('inconsistent surface chord dimensions')
    g = np.empty((2*ng, nc, nw), complex)
    f = np.empty_like(g)
    _surface(g, f, amp, pout, pin, om, sf, step, ng, nc, nw, len(om), len(sf))
    return g[ng:], f[ng:], g[:ng][::-1], f[:ng][::-1]


def spin_project(omega, shift, path, sd, hvf, ds, *, center=False):
    """2x2 matrix Riccati along each chord of path [Ns, Nchord, 2, 2] at omega + shift, summed
    over the frequencies and projected: sum_w Tr(sd_a f) [Na, Ns, Nchord], or only the centre
    row [Na, Nchord] with center=True.  g, f are never stored."""
    om = _vector(omega, complex)
    path, sd = np.ascontiguousarray(path, complex), np.ascontiguousarray(sd, complex)
    ns, nc, _, _ = path.shape
    nr = 1 if center else ns
    shift = np.ascontiguousarray(shift, complex)
    if (path.shape[2:] != (2, 2) or sd.shape[1:] != (2, 2)
            or shift.shape != (ns, nc) or not ns):
        raise ValueError('inconsistent spin chord dimensions')
    out = np.empty((len(sd), nr, nc), complex)
    _spin(out, om, shift, path, sd, hvf, ds, ns, nc, len(om), len(sd), nr)
    return out[:, 0] if center else out


_radial = _bind('radial_tb', F, F, Real, Real, Int)
_london = _bind('london_sum', F, F, F, F, F, F, Z, Int, Int)


def radial_tb(theta, target, rmax):
    """Radius r of cos(r cos theta) + cos(r sin theta) = target on each ray (bisection on
    (0, rmax], rmax < pi); None if some ray has no root."""
    theta = _vector(theta, float)
    r = np.empty_like(theta)
    _radial(r, theta, target, rmax, len(theta))
    return None if np.any(r < 0) else r


def london_sum(x, y, k, coef):
    """(Qx, Qy, B/Bbar) on the grid (x, y): Re sum_K coef_K e^{i K.r} for the three columns of
    coef [NK, 3], plus 1 for the field (the K=0 term)."""
    x, y, k = (np.ascontiguousarray(v, float) for v in (x, y, k))
    coef = np.ascontiguousarray(coef, complex)
    if x.shape != y.shape or k.shape != (len(k), 2) or coef.shape != (len(k), 3):
        raise ValueError('inconsistent London grid or Fourier coefficients')
    out = tuple(np.empty_like(x) for _ in range(3))
    _london(*out, x, y, k, coef, x.size, len(k))
    return out
