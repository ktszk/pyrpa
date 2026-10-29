#Makefile
# Compiler to use; override with `make FC=...` or environment variable.
# valid values: ifort, ifx, flang, amdflang, gfortran
#
# Default toolchain is ifx+MKL (the toolchain the shipped libfmod.so is built
# with). `-march=<ARCH>` makes ifx emit vector code with NO Intel CPUID dispatch
# (verified), so it runs at full width on AMD as well as on Intel CPUs.
#
# flang/amdflang (ROCm's LLVM flang) + AOCL is a fully supported alternative:
#   module load AMD/ROCm AMD/AOCL && make FC=flang
# AOCL supplies BLAS/LAPACK (libblis/libflame); the FFT comes from AOCL-FFTZ
# when it is installed (FFTZ_ROOT, see the FFT block below), else from the
# bundled pocketfft.
#
# --- Target CPU architecture -------------------------------------------------
# ARCH selects the -march target. The default is the portable AVX2 level of the
# build host's vendor, so ONE binary works on every node of that kind:
#   AMD    znver3     Zen 3 (e.g. EPYC 7003, Ryzen 5000) -- AVX2, DEFAULT on AMD
#          znver4     Zen 4 (e.g. EPYC 9004, Ryzen 7000) -- AVX-512, SIGILLs on Zen 3
#   Intel  x86-64-v3  AVX2/FMA (Haswell and later) -- DEFAULT on Intel
#          x86-64-v4  AVX-512 F/BW/CD/DQ/VL (Skylake-SP and later) -- SIGILLs without it
#          or a CPU name (skylake-avx512, icelake-server, sapphirerapids, ...)
# Build the portable default with `make`; for AVX-512 on nodes that have it:
#   make ARCH=znver4          (Zen 4)
#   make ARCH=x86-64-v4       (Intel Xeon with AVX-512)
# x86-64-v3 also runs on Zen, so a cluster mixing both vendors can use it alone.
_CPU_VENDOR := $(shell awk -F: '/^vendor_id/{gsub(/[ \t]/,"",$$2); print $$2; exit}' /proc/cpuinfo 2>/dev/null)
ifeq ($(_CPU_VENDOR),GenuineIntel)
  ARCH ?= x86-64-v3
  DISPATCH_ARCHS ?= x86-64-v3 x86-64-v4
else
  ARCH ?= znver3
  DISPATCH_ARCHS ?= znver3 znver4
endif
# -mtune takes CPU names only: an x86-64-vN level tunes for 'generic'
MTUNE = $(if $(filter x86-64%,$(ARCH)),generic,$(ARCH))
# ifort (classic) knows neither znver* nor the x86-64-vN levels: plain ISA switches
# for those (no Intel CPUID check, unlike -x<code>), its own -march for Intel CPU names
IFORT_ARCH = $(if $(filter znver% x86-64-v3,$(ARCH)),-mavx2,$(if $(filter x86-64-v4,$(ARCH)),-march=skylake-avx512,$(if $(filter x86-64 x86-64-v2,$(ARCH)),-msse4.2,-march=$(ARCH))))
#
# MKL picks its BLAS/FFT kernels by CPUID. On Intel CPUs that is automatic; on AMD
# CPUs let it use the wider kernels with, e.g.,
#   export MKL_ENABLE_INSTRUCTIONS=AVX512   (Zen 4)   or  AVX2 (Zen 3)
#
# Auto-selection: take the first toolchain actually installed, in preference
# order, instead of assuming ifx is there.  `make FC=...` and an exported FC
# still win.  (`?=` alone does not override make's built-in default, whose
# origin is 'default', hence the origin test.)
_FC_AVAIL := $(strip $(foreach c,ifx ifort flang amdflang gfortran,\
               $(if $(shell command -v $(c) 2>/dev/null),$(c))))
ifeq ($(origin FC),default)
  FC := $(if $(_FC_AVAIL),$(firstword $(_FC_AVAIL)),ifx)
endif
FC ?= $(if $(_FC_AVAIL),$(firstword $(_FC_AVAIL)),ifx)
# other examples:
# FC = ifort
# FC = ifx
# FC = amdflang
# FC = gfortran

# --- Compiler family ---------------------------------------------------------
# Every flag/library block below keys off FCFAM, never off FC itself: FC is
# often an absolute path (FC=/opt/AMD/aocc-compiler-5.2.0/bin/flang) or a
# wrapper script (FC=.../aoccflang), and matching those against the literal
# string "flang" used to fail silently -- the build then got no -march, no
# -fopenmp and, worst of all, an empty LIBS, i.e. a libfmod.so with unresolved
# BLAS symbols that only blows up at import time. Match on the basename.
# Covered names: ifort/ifx/gfortran, and anything ending in "flang"
# (flang, amdflang, aoccflang, flang-new).
FCNAME := $(notdir $(FC))
ifneq ($(filter %flang %flang-new,$(FCNAME)),)
  FCFAM := flang
else ifeq ($(FCNAME),ifx)
  FCFAM := ifx
else ifeq ($(FCNAME),ifort)
  FCFAM := ifort
else ifeq ($(FCNAME),gfortran)
  FCFAM := gfortran
else
  $(error Unrecognised Fortran compiler FC='$(FC)' (basename '$(FCNAME)'). \
    Use ifx, ifort, gfortran, or a driver whose name ends in "flang". \
    Note FC is also picked up from the environment -- `make FC=ifx` overrides it.)
endif

# C++ compiler for fft_wrapper.cpp: auto-selected to match the FC family.
# (Unused on the MKL FFT path, which needs no C++ wrapper -- see below.)
# Explicit `make CXX=...` on the command line takes priority;
# environment CXX is ignored so FC always picks the matching compiler.
ifeq ($(FCFAM),ifort)
  _CXX_DEFAULT := icpc
else ifeq ($(FCFAM),ifx)
  _CXX_DEFAULT := icpx
else ifeq ($(FCFAM),flang)
  # Prefer the C++ driver sitting next to the Fortran driver, so a path- or
  # wrapper-style FC keeps both halves of the toolchain in the same install.
  _CXX_SIBLING := $(wildcard $(dir $(FC))aoccclang++ $(dir $(FC))clang++)
  _CXX_DEFAULT := $(if $(_CXX_SIBLING),$(firstword $(_CXX_SIBLING)),clang++)
else
  _CXX_DEFAULT := g++
endif

ifneq ($(origin CXX),command line)
  CXX := $(_CXX_DEFAULT)
endif
CXXFLAGS := -O3 -march=$(ARCH) -mtune=$(MTUNE) -funroll-loops -fPIC -std=c++17

# Scalar libraries (MKL/AOCL/OpenBLAS); override via SL variable, e.g. SL=OpenBLAS.
# Auto-selection follows the modules actually loaded: AMD's compiler pairs with
# AOCL when AOCL_ROOT is exported (`module load AMD/AOCL`), everything else with
# MKL when MKLROOT is exported, and OpenBLAS as the last resort.  `make SL=...`
# overrides.  Selecting a library whose root is not set is what used to produce
# a libfmod.so with unresolved BLAS symbols that only failed at import time.
ifeq ($(FCFAM),flang)
  ifneq ($(AOCL_ROOT),)
    SL ?= AOCL
  endif
endif
ifneq ($(MKLROOT),)
  SL ?= MKL
endif
ifneq ($(AOCL_ROOT),)
  SL ?= AOCL
endif
SL ?= OpenBLAS
# SL = AOCL
# SL = OpenBLAS

# --- AOCL location -----------------------------------------------------------
# `module load AMD/AOCL` exports AOCL_ROOT. Link against it explicitly rather
# than relying on LIBRARY_PATH, so the build also works when only AOCL_ROOT is
# set, and -rpath makes the resulting .so loadable from Python without the
# module being loaded.
ifneq ($(AOCL_ROOT),)
  AOCL_LIBDIR := $(AOCL_ROOT)/lib
  AOCL_LDFLAGS := -L$(AOCL_LIBDIR) -Wl,-rpath,$(AOCL_LIBDIR)
endif

SRCDIR := src
# Per-compiler, per-arch object dir: objects/modules from different compilers
# are not interchangeable, and znver3/znver4 builds (see `make dispatch`) must
# never mix either.
OBJDIR := obj/$(FCNAME)-$(ARCH)
FLIBSO := libfmod.so
# automatically track all source files in src/
SOURCES := $(wildcard $(SRCDIR)/*.f90)
# create object list from sources; fmod.f90 provides constant module
OBJS := $(patsubst $(SRCDIR)/%.f90,$(OBJDIR)/%.o,$(SOURCES))
# ensure the object for fmod.f90 (constant module) is first
OBJS := $(OBJDIR)/fmod.o $(filter-out $(OBJDIR)/fmod.o,$(OBJS))
# FFT backend selection (the sources call the legacy dfftw_* Fortran entry points):
#   MKL provides its own FFTW3-compatible Fortran wrappers, under the ISSL --
#   build them from $MKLROOT/interfaces/fftw3xf/ first.
#   Everything else uses the bundled pocketfft (BSD-3-Clause) via fft_wrapper.cpp.
#   flang uses AOCL-FFTZ (AMD's own FFT, BSD-3-Clause) through its FFTW3
#   wrapper library when it is found, pocketfft otherwise.
# ifort/ifx always use MKL; gfortran uses MKL only when SL=MKL.
#
# NOTE: AOCL also ships a libfftw3.so (AMD-FFTW) that exports dfftw_plan_dft_
# &c. -- but that is upstream FFTW, which is GPL, and linking it would put
# libfmod.so as a whole under the GPL. Deliberately not used. AOCL-FFTZ's
# wrapper carries the same name (libfftw3.so) but is AMD's BSD code, see below.
ifeq ($(FCFAM),ifort)
  USE_MKL_FFT := 1
else ifeq ($(FCFAM),ifx)
  USE_MKL_FFT := 1
else ifeq ($(FCFAM),gfortran)
  ifeq ($(SL),MKL)
    USE_MKL_FFT := 1
  endif
endif

# --- AOCL-FFTZ (flang only) -------------------------------------------------
# Not part of the AOCL 5.2 packages; built from github.com/amd/aocl-fftz with
# -DBUILD_THIRD_PARTY_WRAPPERS=ON, which installs libaocl_fftz.so plus an
# FFTW3-compatible libfftw3.so (threads included) exporting the legacy dfftw_*
# Fortran entry points the sources call. Point FFTZ_ROOT at the install prefix;
# a libaocl_fftz.so under $(AOCL_ROOT)/lib (newer AOCL releases) is also picked
# up. `make FC=flang FFTZ=0` falls back to pocketfft.
#
# Library lookup: AOCL's lib dir holds AMD-FFTW's libfftw3.so (GPL) under the
# very same soname, and `module load AMD/AOCL` puts that dir on
# LD_LIBRARY_PATH, which beats a modern DT_RUNPATH. So the FFTZ dir is linked
# with -L/-rpath *before* AOCL's, and --disable-new-dtags emits an old-style
# DT_RPATH, which the loader searches before LD_LIBRARY_PATH.
FFTZ ?= 1
FFTZ_ROOT ?= $(HOME)/opt/aocl-fftz
ifeq ($(FCFAM)$(FFTZ),flang1)
  ifeq ($(SL),MKL)
    # MKL brings its own FFTW3 interface; do not mix two dfftw_* providers.
  else ifneq ($(wildcard $(FFTZ_ROOT)/lib/libaocl_fftz.so),)
    FFTZ_LIBDIR := $(FFTZ_ROOT)/lib
  else ifneq ($(wildcard $(AOCL_LIBDIR)/libaocl_fftz.so),)
    $(warning libaocl_fftz.so found in AOCL_ROOT, but its libfftw3.so there may be \
      AMD-FFTW (GPL); set FFTZ_ROOT to a standalone AOCL-FFTZ install. Using pocketfft.)
  endif
endif

ifdef USE_MKL_FFT
  FFT_OBJ  :=
  FFT_DEP  :=
  FFT_LIBS :=
else ifdef FFTZ_LIBDIR
  FFT_OBJ  :=
  FFT_DEP  :=
  FFT_LDFLAGS := -L$(FFTZ_LIBDIR) -Wl,--disable-new-dtags -Wl,-rpath,$(FFTZ_LIBDIR)
  # Wrapper by full path: ROCm's clang driver turns LIBRARY_PATH (which the
  # AOCL module points at AMD-FFTW's dir) into -L flags ahead of ours, so
  # -lfftw3 would silently pick up the GPL libfftw3.so.3.
  FFT_LIBS := $(FFTZ_LIBDIR)/libfftw3.so -laocl_fftz
else
  FFT_OBJ  := $(OBJDIR)/fft_wrapper.o
  FFT_DEP  :=
  ifeq ($(FCFAM),flang)
    # ROCm clang++ defaults to GCC 14 headers; point it at the installed GCC.
    # Also pass libstdc++.so by full path since ld.lld skips GCC toolchain dirs.
    GCC_TOOLCHAIN  := $(shell g++ -print-file-name=crtbegin.o | xargs dirname)
    CXXFLAGS       += --gcc-install-dir=$(GCC_TOOLCHAIN)
    FFT_LIBS       := $(shell g++ -print-file-name=libstdc++.so)
  else
    FFT_LIBS := -lstdc++
  endif
endif
# dependency files generated by compiler
DEPFILES := $(OBJS:.o=.d)


FFLAGS_COMMON := -O3 -fPIC
# Keep .mod files in the object directory for every compiler. Both flang
# drivers accept -J (alias of -module-dir) for writing *and* searching, and the
# Intel drivers spell the same thing -module. Leaving them in the working
# directory is not merely untidy: a .mod written by one compiler makes the next
# compiler abort on it ("Reading module ... Unexpected EOF" from gfortran,
# "#7013: not generated by any release of this compiler" from ifx).
# Kept out of FFLAGS_COMMON because that is reused for the link step, where
# flang warns "argument unused during compilation: '-J...'".
ifneq ($(filter $(FCFAM),gfortran flang),)
  MODDIRFLAG := -J$(OBJDIR)
else ifneq ($(filter $(FCFAM),ifort ifx),)
  MODDIRFLAG := -module $(OBJDIR)
endif
FFLAGS_DEBUG := -g -O0

# Helpers for rewriting colon-separated environment path lists (see below).
_EMPTY :=
_SPACE := $(_EMPTY) $(_EMPTY)
_pathjoin = $(subst $(_SPACE),:,$(strip $1))
_pathsplit = $(subst :,$(_SPACE),$1)

# Having several compiler modules loaded at once makes their environment
# variables collide, and the loser is whichever toolchain we are actually
# invoking. Both fixes below are about that, not about the compilers themselves.
ifneq ($(filter $(FCFAM),ifort ifx),)
  # `module load AMD/AOCC` puts /opt/AMD/aocc-compiler-*/include on C_INCLUDE_PATH,
  # which ifx also searches for .mod files. It finds AOCC's omp_lib.mod first and
  # dies with "#7013: This module file was not generated by any release of this
  # compiler", which then cascades into bogus errors about iso_c_binding.
  # The sources contain no INCLUDE statements at all, so dropping foreign
  # toolchain include dirs costs nothing.
  CPATH          := $(call _pathjoin,$(filter-out /opt/AMD/% /opt/rocm%,$(call _pathsplit,$(CPATH))))
  C_INCLUDE_PATH := $(call _pathjoin,$(filter-out /opt/AMD/% /opt/rocm%,$(call _pathsplit,$(C_INCLUDE_PATH))))
  export CPATH C_INCLUDE_PATH
endif

ifeq ($(FCFAM),ifort)
  FFLAGS_COMMON += $(IFORT_ARCH) -qopenmp -heap-arrays
  # Threaded MKL layer (same libiomp5 as -qopenmp): FFTs, planned from serial code with
  # dfftw_plan_with_nthreads, run on all threads; MKL stays single-threaded when called
  # from inside our own OpenMP regions (MKL_DYNAMIC default), so those BLAS calls do not
  # oversubscribe.  MKL_NUM_THREADS=1 restores the old sequential behaviour.
  LIBS := -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core $(FFT_LIBS)
endif
ifeq ($(FCFAM),ifx)
  # ifx is LLVM-based: -march=$(ARCH) tunes for the target core and emits vector
  # code with no Intel CPUID dispatch (znver4, x86-64-v4 -> AVX-512; znver3,
  # x86-64-v3 -> AVX2). ifx does not accept -mtune=znver*, so -march alone carries
  # the tuning.
  FFLAGS_COMMON += -march=$(ARCH) -funroll-loops \
                   -qopenmp -init:snan -finline-functions -heap-arrays
  # Threaded MKL layer (same libiomp5 as -qopenmp): FFTs, planned from serial code with
  # dfftw_plan_with_nthreads, run on all threads; MKL stays single-threaded when called
  # from inside our own OpenMP regions (MKL_DYNAMIC default), so those BLAS calls do not
  # oversubscribe.  MKL_NUM_THREADS=1 restores the old sequential behaviour.
  LIBS := -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core $(FFT_LIBS)
endif
ifeq ($(FCFAM),gfortran)
  # gfortran needs preprocessing enabled when using -MMD
  # also use free form and unlimited line length to avoid truncation errors
  FFLAGS_COMMON += -cpp -ffree-form -ffree-line-length-none \
                   -march=$(ARCH) -mtune=$(MTUNE) -funroll-loops \
                   -fopenmp -finline-functions -fimplicit-none \
                   -finit-integer=NaN -finit-real=NaN
  LIBS= -lopenblas $(FFT_LIBS)
  ifeq ($(SL),MKL)
    LIBS := -lmkl_gf_lp64 -lmkl_gnu_thread -lmkl_core $(FFT_LIBS)
  endif
  ifeq ($(SL),AOCL)
    LIBS := -lblis -lflame -lm -lpthread $(FFT_LIBS)
    LDFLAGS_EXTRA := $(AOCL_LDFLAGS)
  endif
endif
# flang / amdflang (ROCm's LLVM flang): inlining is automatic at -O3, and this
# AMD flang has no -finline-functions flag, so it is omitted. BLAS/LAPACK is
# SL-driven; default AOCL (see the compiler-aware SL block above), loaded via
# `module load AMD/AOCL`. The single-threaded libblis (not libblis-mt) is used
# for the same reason MKL uses mkl_sequential: BLAS is called from inside our
# own OpenMP regions, so a threaded BLAS would oversubscribe. MKL likewise uses
# the sequential layer to avoid clashing with flang's own libomp.
ifeq ($(FCFAM),flang)
  FFLAGS_COMMON += -march=$(ARCH) -mtune=$(MTUNE) -funroll-loops -fopenmp
  # FFTZ's -L/-rpath must precede AOCL's (AMD-FFTW libfftw3.so lives there).
  LDFLAGS_EXTRA := $(FFT_LDFLAGS) $(AOCL_LDFLAGS)
  LIBS := -lblis -lflame -lm -lpthread $(FFT_LIBS)
  ifeq ($(SL),MKL)
    LIBS := -lmkl_intel_lp64 -lmkl_sequential -lmkl_core $(FFT_LIBS)
  endif
  ifeq ($(SL),OpenBLAS)
    LIBS := -lopenblas $(FFT_LIBS)
  endif
  # The AOCC module puts a 32-bit library directory on LIBRARY_PATH, and clang
  # injects every LIBRARY_PATH entry as -L *ahead* of our own -L flags. ld.lld
  # then finds aocc .../lib32/libomp.so first and aborts with
  #   "is incompatible with elf64-x86-64".
  # Drop any lib32 entry -- a 32-bit directory has no role in this link.
  LIBRARY_PATH := $(call _pathjoin,\
                    $(filter-out %/lib32 %/lib32/,$(call _pathsplit,$(LIBRARY_PATH))))
  export LIBRARY_PATH

  # --- AMD LibM ---------------------------------------------------------------
  # ROCm's flang, unlike AOCC's, does not route math intrinsics through AMD's
  # math library on its own. Two independent mechanisms bring it back, and both
  # are needed because they cover different call sites:
  #
  #  * -fveclib=AMDLIBM lets the vectoriser emit amd_vrd4_*/amd_vrd8_* calls for
  #    exp/log/pow/sin/cos/tan/sinh/cosh/erf/... (~5x on an exp-heavy loop --
  #    also faster than AOCC, which does not vectorise exp either). Those names
  #    are unique to AMD LibM, so nothing can interpose them. NOTE there is no
  #    vector tanh in AMD LibM, and get_ffermi is tanh-bound, hence the second
  #    mechanism.
  #  * The scalar names (exp, tanh, ...) are a different matter: libfmod.so is
  #    dlopen'd by ctypes and glibc's libm is already in the process's global
  #    scope, so a plain -lalm always loses the lookup (verified with
  #    LD_DEBUG=bindings). Linking libalm.a *statically* under
  #    -Bsymbolic-functions binds them inside the library instead (~1.2x on
  #    get_ffermi); --exclude-libs keeps them from leaking back out.
  #    libalm.a needs au_cpuid_* from libaoclutils.
  #
  # Cost: results move by <=1 ULP (exp) / <=2 ULP (tanh) against the glibc/MKL
  # build -- physically irrelevant, but no longer bit-identical. `make AMDLIBM=0`
  # opts out when an exact match with the ifx build matters.
  AMDLIBM ?= 1
  _HAS_VECLIB := $(shell $(FC) -fveclib=AMDLIBM --version >/dev/null 2>&1 && echo yes)
  ifeq ($(AMDLIBM)$(_HAS_VECLIB),1yes)
    ifneq ($(wildcard $(AOCL_LIBDIR)/libalm.a),)
      FFLAGS_COMMON += -fveclib=AMDLIBM
      LIBS := -Wl,-Bsymbolic-functions -Wl,--exclude-libs,ALL \
              $(AOCL_LIBDIR)/libalm.a -laoclutils $(LIBS)
    endif
  endif
endif

# Directory of this makefile, so `make -C libs auto` finds detect_arch.sh.
THISDIR := $(dir $(lastword $(MAKEFILE_LIST)))

.PHONY: all clean dispatch auto

all: $(FLIBSO)

# Runtime CPU dispatch across machines: build BOTH a portable AVX2 library and an
# AVX-512 one -- DISPATCH_ARCHS, by default znver3 znver4 on an AMD build host and
# x86-64-v3 x86-64-v4 on an Intel one. _loader.py picks the AVX-512 library at
# import when the running CPU has AVX-512, else the AVX2 one -- so ONE checkout
# runs everywhere yet uses AVX-512 only where it is safe.
# (A single fat binary is not viable here: Intel -ax auto-dispatch gates on a
#  genuine-Intel CPUID and would never take the AVX-512 path on AMD, and Fortran
#  has no per-function multiversioning like C's target_clones.)
dispatch:
	@for a in $(DISPATCH_ARCHS); do \
	    $(MAKE) ARCH=$$a FLIBSO=libfmod_$$a.so || exit 1; \
	 done
	@echo "Built: $(foreach a,$(DISPATCH_ARCHS),libfmod_$(a).so); _loader.py selects at runtime."

# Same idea, but with the target list DETECTED from the cluster's node inventory
# instead of hard-coded: detect_arch.sh asks every compute node what gcc calls
# its CPU and prints the distinct -march targets (cached in .arch_cache; pass
# ARCH_LIST=... to override, `sh detect_arch.sh --refresh` to re-probe).  Never
# uses -march=native: that would target the BUILD host and SIGILL on any older
# node.  Recursive '=' so the probe only runs when this target is actually used.
ARCH_LIST = $(shell sh $(THISDIR)detect_arch.sh 2>/dev/null || echo $(ARCH))
auto:
	@sh $(THISDIR)detect_arch.sh --table
	@for a in $(ARCH_LIST); do \
	    echo "=== building libfmod_$$a.so ==="; \
	    $(MAKE) ARCH=$$a FLIBSO=libfmod_$$a.so || exit 1; \
	 done
	@echo "Built: $(foreach a,$(ARCH_LIST),libfmod_$(a).so); _loader.py selects at runtime."

$(OBJDIR):
	mkdir -p $@

# compile each source into object.
# Generate a dependency file only for compilers that accept -MMD; ifx and both
# flang drivers reject it ("unknown argument: '-MMD'"), so they are excluded.
DEPFLAGS = $(if $(filter $(FCFAM),ifx flang),,-MMD -MF $(@:.o=.d))
$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR)
	$(FC) $(FFLAGS_COMMON) $(MODDIRFLAG) $(if $(DEBUG),$(FFLAGS_DEBUG)) -c $< -o $@ $(DEPFLAGS)

# compile C++ pocketfft wrapper
$(FFT_OBJ): $(SRCDIR)/fft_wrapper.cpp $(SRCDIR)/pocketfft_hdronly.h | $(OBJDIR)
	$(CXX) $(CXXFLAGS) $(if $(DEBUG),$(FFLAGS_DEBUG)) -c $< -o $@

# module rule: constant.mod comes from fmod.o
$(OBJDIR)/constant.mod: $(OBJDIR)/fmod.o
	@# module file produced as side effect of compiling fmod.f90

constant.mod: $(OBJDIR)/constant.mod
	@# shortcut to satisfy dependencies that mention unprefixed name

# ensure that every other object waits for fmod.o (order-only)
$(filter-out $(OBJDIR)/fmod.o,$(OBJS)): | $(OBJDIR)/fmod.o

$(FLIBSO): $(OBJS) $(FFT_OBJ) $(FFT_DEP)
	$(FC) $(FFLAGS_COMMON) $(if $(DEBUG),$(FFLAGS_DEBUG)) -shared $(OBJS) $(FFT_OBJ) -o $@ \
		$(LDFLAGS_EXTRA) $(LIBS)

# include generated dependency files (ignore missing initially)
-include $(DEPFILES)

clean:
	rm -rf obj $(FLIBSO) libfmod_*.so *.mod *.d .arch_cache
