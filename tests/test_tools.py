#!/usr/bin/env python
# -*- coding:utf-8 -*-
"""
Tests of the runtime selection and loading of the Fortran library
(libs/flibs/_loader.py): the per-CPU dispatch, skipping stale builds, and the
environment a gfortran build needs.

Runs standalone (no pytest needed):  python tests/test_tools.py
Also works under pytest if installed:  pytest tests/test_tools.py
Requires the Fortran library libfmod.so (cd libs && make FC=ifx SL=MKL).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import _tools as T


def test_runtime_library_selection(tmp_path):
    """Per-CPU choice of libfmod_*.so, skipping stale builds, and the runtime environment of a gfortran build."""
    _tmp_root = tmp_path
    # runtime dispatch skips stale kernels
    tmp_path = _tmp_root / 'runtime_dispatch_skips_stale_kernels'
    tmp_path.mkdir()
    from types import SimpleNamespace
    from unittest.mock import patch
    from libs.flibs import _loader

    stale = tmp_path / 'libfmod_znver3.so'
    generic = tmp_path / 'libfmod.so'
    stale.touch()
    generic.touch()
    libraries = {str(stale): SimpleNamespace(lin_eliash_v2=object()), str(generic): _loader._lib}
    with patch.object(_loader, '_LIB_DIR', tmp_path), patch.object(_loader, '_cpu_flags', return_value={'avx2'}), \
         patch.object(_loader, '_CheckedCDLL', side_effect=libraries.__getitem__):
        assert _loader._load_library() is _loader._lib
        generic.unlink()
        error = T.assert_raises(OSError, _loader._load_library)
        assert stale.name in str(error) and 'incompatible ABI' in str(error)

    # `make auto` builds one libfmod_<-march>.so per CPU type in the cluster and
    # _loader.py picks at import.  The one failure that must not happen is offering an
    # AVX-512 build to a CPU without AVX-512: that is a SIGILL at the first vector
    # instruction, not an exception.  Check the ranking on both node classes of a mixed
    # Zen 3 / Zen 4 cluster, plus the plain-`make` fallback.
    import libs.flibs._loader as _loader

    zen3, zen4 = {'sse2', 'avx', 'avx2'}, {'sse2', 'avx', 'avx2', 'avx512f'}
    built = ['libfmod', 'libfmod_znver3', 'libfmod_znver4']

    assert 'libfmod_znver4' not in _loader._select_library(built, zen3)   # the SIGILL case
    assert _loader._select_library(built, zen3)[0] == 'libfmod_znver3'
    assert _loader._select_library(built, zen4)[0] == 'libfmod_znver4'    # use AVX-512 where safe
    # the generic build of a plain `make` is usable everywhere but always last,
    # since its ARCH is whatever the person who built it happened to pick
    assert _loader._select_library(built, zen4)[-1] == 'libfmod'
    assert _loader._select_library(['libfmod'], zen3) == ['libfmod']
    assert _loader._select_library(['libfmod_znver4'], zen3) == []        # nothing usable
    # an unknown -march is offered, but only behind everything recognised
    mixed = _loader._select_library(['libfmod_znver3', 'libfmod_futurearch'], zen3)
    assert mixed[0] == 'libfmod_znver3' and 'libfmod_futurearch' in mixed
    # Intel: make auto / dispatch build the x86-64 levels; x86-64-v4 needs the whole AVX-512 set
    v3 = {'sse2', 'avx', 'avx2', 'fma', 'bmi1', 'bmi2', 'f16c', 'movbe'}
    v4 = v3 | {'avx512f', 'avx512bw', 'avx512cd', 'avx512dq', 'avx512vl'}
    intel = ['libfmod_x86-64-v3', 'libfmod_x86-64-v4']
    assert _loader._select_library(intel, v4)[0] == 'libfmod_x86-64-v4'
    assert _loader._select_library(intel, v3) == ['libfmod_x86-64-v3']
    assert _loader._select_library(intel, v3 | {'avx512f'}) == ['libfmod_x86-64-v3']   # AVX-512F alone (KNL-like)
    assert _loader._select_library(['libfmod_sapphirerapids'], v4) == []                # no AMX, BF16, VNNI

    # A gfortran build (libgomp, libgfortran) next to numpy's libiomp5 needs OMP_WAIT_POLICY=PASSIVE and an
    # unbuffered stdout; an Intel build is left alone, and a value the user set is kept.
    tmp_path = _tmp_root / 'gfortran_build_gets_its_runtime_environment'
    tmp_path.mkdir()
    import libs.flibs._loader as _loader
    gnu, intel = tmp_path/'libfmod_gnu.so', tmp_path/'libfmod_intel.so'
    gnu.write_bytes(b'\x7fELF...libgomp.so.1\x00...libgfortran.so.5\x00...')
    intel.write_bytes(b'\x7fELF...libiomp5.so\x00...')
    keys = ('OMP_WAIT_POLICY', 'GFORTRAN_UNBUFFERED_PRECONNECTED')
    saved = {k: os.environ.pop(k, None) for k in keys}
    try:
        _loader._gfortran_runtime_env(intel)
        assert not any(k in os.environ for k in keys)
        _loader._gfortran_runtime_env(gnu)
        assert os.environ['OMP_WAIT_POLICY'] == 'PASSIVE' and os.environ['GFORTRAN_UNBUFFERED_PRECONNECTED'] == 'y'
        os.environ['OMP_WAIT_POLICY'] = 'ACTIVE'
        _loader._gfortran_runtime_env(gnu)
        assert os.environ['OMP_WAIT_POLICY'] == 'ACTIVE'
    finally:
        for k, v in saved.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v


if __name__ == '__main__':
    sys.exit(T.run_standalone(globals()))
