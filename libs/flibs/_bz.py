"""Native triangle classification and clipping for the Brillouin-zone fold."""
import ctypes
import numpy as np
from . import _loader

_f64 = _loader.c_array(np.float64)
_real = ctypes.POINTER(ctypes.c_double)
_int = ctypes.POINTER(ctypes.c_int64)
_loader._lib.bz_classify.argtypes = [_loader.c_array(np.int8), _f64, _f64, _f64, _f64, _real, _int, _int]
_loader._lib.bz_classify.restype = None
_loader._lib.bz_clip.argtypes = [_f64, _loader.c_array(np.int64), _f64, _f64, _f64, _f64, _real, _int, _int]
_loader._lib.bz_clip.restype = None


def classify(tris: np.ndarray, shift: np.ndarray, normals: np.ndarray,
             dist: np.ndarray, eps: float) -> np.ndarray:
    """Return -1 for rejected triangles, 0 for boundary candidates and 1 for interior triangles."""
    kind = np.empty(len(tris), dtype=np.int8)
    _loader._lib.bz_classify(kind, tris, shift, normals, dist, _loader.dbl(eps),
                             _loader.i64(len(tris)), _loader.i64(len(dist)))
    return kind


def clip(tris: np.ndarray, normals: np.ndarray, dist: np.ndarray,
         eps: float) -> tuple[list, np.ndarray]:
    """Clip translated boundary triangles, retaining polygon order and their vertex means."""
    polys = np.empty((len(tris), 3+len(dist), 3))
    sizes = np.empty(len(tris), dtype=np.int64)
    centers = np.empty((len(tris), 3))
    _loader._lib.bz_clip(polys, sizes, centers, tris, normals, dist, _loader.dbl(eps),
                         _loader.i64(len(tris)), _loader.i64(len(dist)))
    return [p[:n] for p, n in zip(polys, sizes) if n >= 3], centers[sizes >= 3]
