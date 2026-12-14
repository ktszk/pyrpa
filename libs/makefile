# Build the shared Fortran kernel. Examples (after loading the toolchain):
#   make FC=ifx SL=MKL
#   make FC=gfortran SL=OpenBLAS
#   make FC=/path/to/aocc/bin/flang SL=AOCL AOCL_ROOT=/path/to/aocl/aocc/ST
#   make FC=/path/to/aocc/bin/aof SL=AOCL AOCL_ROOT=/path/to/aocl/aocc/ST   (AOCC 6.0+)
#
.DEFAULT_GOAL := all
FLIBSO := libfmod.so
.PHONY: clean
clean:
	rm -rf obj $(FLIBSO) libfmod_*.so *.mod *.d .arch_cache

ifneq ($(MAKECMDGOALS),clean)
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
# The default is the first compiler found below (ifx). Only FC/CXX given on the make
# command line override it: the environment's are ignored, because toolchain modules
# (e.g. AOCC's) export them and would silently change the default.
# AOCC 6.0 ships two Fortran drivers: aof (LLVM Flang based) and the classic
# PGI-derived flang. aof comes first because a bare 'flang' may be ROCm's.
ifeq ($(filter command override,$(origin FC)),)
  FC := $(firstword $(foreach c,ifx ifort aof flang amdflang flang-new gfortran,$(shell command -v $(c))))
endif
FC_PATH := $(shell command -v $(FC))
FCNAME := $(notdir $(FC))
ifneq ($(filter %flang %flang-new flang-% %aof aof-%,$(FCNAME)),)
  FCFAM := flang
else ifneq ($(findstring gfortran,$(FCNAME)),)
  FCFAM := gfortran
else ifneq ($(filter ifx ifort,$(FCNAME)),)
  FCFAM := $(FCNAME)
else
  $(error Set FC to ifx, ifort, gfortran, flang or aof (got '$(FC)'))
endif

# Keep the C++ driver in the same installation when several flangs are on PATH.
ifeq ($(FCFAM),flang)
  CXX_NAME := clang++
else ifeq ($(FCFAM),ifx)
  CXX_NAME := icpx
else ifeq ($(FCFAM),ifort)
  CXX_NAME := icpc
else
  CXX_NAME := $(subst gfortran,g++,$(FCNAME))
endif
ifeq ($(filter command override,$(origin CXX)),)
  CXX := $(firstword $(wildcard $(dir $(FC_PATH))$(CXX_NAME) $(dir $(realpath $(FC_PATH)))$(CXX_NAME)) $(shell command -v $(CXX_NAME)) g++)
endif
CXXFLAGS_COMMON := -O3 -march=$(ARCH) -mtune=$(MTUNE) -funroll-loops -fPIC -std=c++17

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

SRCDIR := src
SOURCES := $(wildcard $(SRCDIR)/*.f90)

# The numerical kernels call LP64 BLAS/LAPACK. Prefer AOCL's explicit LP64
# directory even on installations where the generic lib symlink selects ILP64.
ifneq ($(AOCL_ROOT),)
  AOCL_LIBDIR := $(firstword $(wildcard $(AOCL_ROOT)/lib_LP64 $(AOCL_ROOT)/lib))
endif
# Resolve a supplied prefix explicitly: compiler modules can inject other -L
# directories (including ILP64 libraries with the same names) ahead of ours.
library = $(if $(1),$(or $(firstword $(wildcard $(1)/lib$(2).so $(1)/lib$(2).a)),$(error Missing lib$(2) in $(1))),-l$(2))
ifeq ($(SL),MKL)
  ifneq ($(MKLROOT),)
    MKL_LIBDIR := $(dir $(firstword $(wildcard $(MKLROOT)/lib/libmkl_core.so $(MKLROOT)/lib/intel64/libmkl_core.so $(MKLROOT)/lib/libmkl_core.a $(MKLROOT)/lib/intel64/libmkl_core.a)))
    ifeq ($(MKL_LIBDIR),)
      $(error Cannot find libmkl_core under MKLROOT=$(MKLROOT))
    endif
    BLAS_LDFLAGS := -Wl,-rpath,$(MKL_LIBDIR)
  endif
  ifeq ($(FCFAM),gfortran)
    MKL_NAMES := mkl_gf_lp64 mkl_gnu_thread
  else ifeq ($(FCFAM),flang)
    MKL_NAMES := mkl_intel_lp64 mkl_sequential
  else
    MKL_NAMES := mkl_intel_lp64 mkl_intel_thread
  endif
  # Keep the threading layer and core even with a distribution's --as-needed.
  BLAS_LIBS := -Wl,--push-state,--no-as-needed,--start-group \
               $(foreach lib,$(MKL_NAMES) mkl_core,$(call library,$(MKL_LIBDIR),$(lib))) \
               -Wl,--end-group,--pop-state -lpthread -lm -ldl
else ifeq ($(SL),AOCL)
  ifneq ($(AOCL_ROOT),)
    ifeq ($(AOCL_LIBDIR),)
      $(error Cannot find lib_LP64 or lib under AOCL_ROOT=$(AOCL_ROOT))
    endif
    # libflame also needs AOCL utilities in this directory at runtime.
    BLAS_LDFLAGS := -Wl,--disable-new-dtags -Wl,-rpath,$(AOCL_LIBDIR)
  endif
  BLAS_LIBS := $(call library,$(AOCL_LIBDIR),flame) $(call library,$(AOCL_LIBDIR),blis) -lm -lpthread
else ifeq ($(SL),OpenBLAS)
  BLAS_LIBS := -lopenblas
else
  $(error Unknown SL='$(SL)'. Choose MKL, AOCL or OpenBLAS)
endif

# MKL supplies all the legacy dfftw_* entry points for every compiler.
# For flang a standalone AOCL-FFTZ can supply them as well. Its wrapper
# shares its soname with AMD-FFTW, so bind to the standalone prefix first.
FFTZ ?= 1
FFTZ_ROOT ?= $(HOME)/opt/aocl-fftz
ifneq ($(SL),MKL)
  ifeq ($(FCFAM)$(FFTZ),flang1)
    ifeq ($(words $(wildcard $(FFTZ_ROOT)/lib/libaocl_fftz.so $(FFTZ_ROOT)/lib/libfftw3.so)),2)
      FFTZ_LIBDIR := $(FFTZ_ROOT)/lib
    endif
  endif
  ifdef FFTZ_LIBDIR
    FFT_LDFLAGS := -Wl,--disable-new-dtags -Wl,-rpath,$(FFTZ_LIBDIR)
    FFT_LIBS := $(FFTZ_LIBDIR)/libfftw3.so $(FFTZ_LIBDIR)/libaocl_fftz.so
  else
    FFT_SRC := $(SRCDIR)/fft_wrapper.cpp
    FFT_LIBS := -lstdc++
    # Clang can otherwise choose a newer GCC installation missing its C++ headers.
    ifneq ($(filter %clang++ clang++-% icpx,$(notdir $(CXX))),)
      GCC_CRT := $(shell g++ -print-file-name=crtbegin.o 2>/dev/null)
      ifneq ($(filter /%,$(GCC_CRT)),)
        CXXFLAGS_COMMON += --gcc-install-dir=$(dir $(GCC_CRT))
      endif
    endif
    ifeq ($(FCFAM),flang)
      STDCXX := $(shell $(CXX) $(CXXFLAGS_COMMON) -print-file-name=libstdc++.so)
      ifneq ($(filter /%,$(STDCXX)),)
        FFT_LIBS := $(STDCXX)
      endif
    endif
  endif
endif

FFLAGS_COMMON := -O3 -fPIC
ifneq ($(filter ifort ifx,$(FCFAM)),)
  OMP_LIB := libiomp5.so
  OMPFLAG := -qopenmp
  MODDIRFLAG = -module $(OBJDIR)
  FFLAGS_COMMON += -heap-arrays
  ifeq ($(FCFAM),ifx)
    FFLAGS_COMMON += -march=$(ARCH) -funroll-loops -init:snan -finline-functions
  else
    FFLAGS_COMMON += $(IFORT_ARCH)
  endif
else
  OMP_LIB := $(if $(filter gfortran,$(FCFAM)),libgomp.so,libomp.so)
  OMPFLAG := -fopenmp
  MODDIRFLAG = -J$(OBJDIR)
  FFLAGS_COMMON += -march=$(ARCH) -mtune=$(MTUNE) -funroll-loops
  ifeq ($(FCFAM),gfortran)
    FFLAGS_COMMON += -cpp -ffree-form -ffree-line-length-none -finline-functions \
                     -fimplicit-none -finit-integer=0 -finit-real=NaN
  endif
endif
ifneq ($(filter 1 yes true on debug,$(DEBUG)),)
  DEBUGFLAGS := -g -O0
endif

# AOCC also ships libraries named libgomp.so and libiomp5.so. Ask the
# selected driver for its runtime before module-provided library search paths.
ifneq ($(FC_PATH),)
  OMP_LIBPATH := $(shell env -u LIBRARY_PATH $(FC) -print-file-name=$(OMP_LIB) 2>/dev/null)
  # aof rejects -print-file-name: take the runtime installed beside the driver.
  ifeq ($(FCFAM)$(OMP_LIBPATH),flang)
    OMP_LIBPATH := $(realpath $(dir $(realpath $(FC_PATH)))../lib/libomp.so)
  endif
  ifneq ($(filter /%,$(OMP_LIBPATH)),)
    OMP_LDFLAGS := -L$(dir $(OMP_LIBPATH)) -Wl,-rpath,$(dir $(OMP_LIBPATH))
  endif
endif
ifneq ($(filter ifx ifort,$(FCFAM)),)
  INTEL_OMP_MOD := $(shell $(FC) -print-file-name=../opt/compiler/include/intel64/omp_lib.mod)
  ifneq ($(wildcard $(INTEL_OMP_MOD)),)
    FFLAGS_COMMON += -I$(dir $(INTEL_OMP_MOD))
  endif
endif

ifeq ($(FCFAM),flang)
  # Bind scalar AMD LibM calls inside the Python-loaded library. The vector
  # entry points use unique names. AMDLIBM=0 disables both optimizations.
  AMDLIBM ?= 1
  ifneq ($(and $(filter 1,$(AMDLIBM)),$(AOCL_LIBDIR),$(wildcard $(AOCL_LIBDIR)/libalm.a)),)
    HAS_VECLIB := $(shell $(FC) -fveclib=AMDLIBM -c $(SRCDIR)/fgrid.f90 -o /dev/null >/dev/null 2>&1 && echo yes)
    ifeq ($(HAS_VECLIB),yes)
      FFLAGS_COMMON += -fveclib=AMDLIBM
      MATH_LIBS := -Wl,-Bsymbolic-functions -Wl,--exclude-libs,ALL $(AOCL_LIBDIR)/libalm.a $(call library,$(AOCL_LIBDIR),aoclutils)
      MATH_LDFLAGS := -Wl,-rpath,$(AOCL_LIBDIR)
    endif
  endif
endif

# Directory of this makefile, so `make -C libs auto` finds detect_arch.sh.
BUILD_MAKEFILE := $(lastword $(MAKEFILE_LIST))
THISDIR := $(dir $(BUILD_MAKEFILE))

.PHONY: all dispatch auto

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
ARCH_LIST ?= $(shell sh $(THISDIR)detect_arch.sh 2>/dev/null || echo $(ARCH))
auto:
ifeq ($(origin ARCH_LIST),file)
	@sh $(THISDIR)detect_arch.sh --table
endif
	@for a in $(ARCH_LIST); do \
	    echo "=== building libfmod_$$a.so ==="; \
	    $(MAKE) ARCH=$$a FLIBSO=libfmod_$$a.so || exit 1; \
	 done
	@echo "Built: $(foreach a,$(ARCH_LIST),libfmod_$(a).so); _loader.py selects at runtime."

# Cache each configuration separately. AOCC and ROCm both name their driver
# flang, and the public libfmod.so may be switched back to any cached build.
LINK_LIBS := $(FFT_LDFLAGS) $(BLAS_LDFLAGS) $(MATH_LDFLAGS) $(MATH_LIBS) $(BLAS_LIBS) $(FFT_LIBS) $(LDLIBS)
quote = '$(subst ','"'"',$(1))'
CONFIG := $(FC_PATH) $(FFLAGS_COMMON) $(FFLAGS) $(DEBUGFLAGS) $(SOURCES) $(FFT_SRC) \
          $(if $(FFT_SRC),$(shell command -v $(CXX)) $(CXXFLAGS_COMMON) $(CXXFLAGS)) \
          $(OMP_LDFLAGS) $(LDFLAGS) $(LINK_LIBS)
CONFIG_ID := $(shell printf '%s\n' $(call quote,$(CONFIG)) | cksum | cut -d' ' -f1)
OBJDIR := obj/$(FCNAME)-$(ARCH)/$(CONFIG_ID)
OBJS := $(patsubst $(SRCDIR)/%.f90,$(OBJDIR)/%.o,$(SOURCES))
FFT_OBJ := $(patsubst $(SRCDIR)/%.cpp,$(OBJDIR)/%.o,$(FFT_SRC))

$(OBJDIR):
	mkdir -p $@

$(OBJDIR)/%.o: $(SRCDIR)/%.f90 $(BUILD_MAKEFILE) | $(OBJDIR)
	$(FC) $(FFLAGS_COMMON) $(MODDIRFLAG) $(OMPFLAG) $(FFLAGS) $(DEBUGFLAGS) -c $< -o $@

# fmod.f90 provides the modules consumed by the other source files.
$(filter-out $(OBJDIR)/fmod.o,$(OBJS)): $(OBJDIR)/fmod.o

ifdef FFT_OBJ
$(FFT_OBJ): $(SRCDIR)/fft_wrapper.cpp $(SRCDIR)/pocketfft_hdronly.h $(BUILD_MAKEFILE) | $(OBJDIR)
	$(CXX) $(CXXFLAGS_COMMON) $(CXXFLAGS) $(DEBUGFLAGS) -c $< -o $@
endif

$(OBJDIR)/libfmod.so: $(OBJS) $(FFT_OBJ)
	$(FC) $(OMPFLAG) $(OMP_LDFLAGS) $(LDFLAGS) -shared -Wl,-z,defs -o $@ $(OBJS) $(FFT_OBJ) $(LINK_LIBS)

# Switching back to a cached compiler must also switch the library Python loads.
.PHONY: FORCE
$(FLIBSO): $(OBJDIR)/libfmod.so FORCE
	@sh $(THISDIR)publish-library.sh "$<" "$@"

endif
