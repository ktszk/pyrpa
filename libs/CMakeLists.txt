# Build libfmod.so for ARCH, or one library per CPU in ARCH_LIST / detect_arch.sh.
cmake_minimum_required(VERSION 3.18)

set(FC_COMPILER "" CACHE STRING "Fortran driver (alternative to CMAKE_Fortran_COMPILER)")
set(SL "" CACHE STRING "BLAS/LAPACK provider (automatic when empty)")
set_property(CACHE SL PROPERTY STRINGS "" MKL AOCL OpenBLAS)
set(MKLROOT "$ENV{MKLROOT}" CACHE PATH "oneMKL install prefix")
set(AOCL_ROOT "$ENV{AOCL_ROOT}" CACHE PATH "AOCL install prefix")
set(ARCH "" CACHE STRING "Single -march target for libfmod.so")
set(ARCH_LIST "" CACHE STRING "List of -march targets for runtime dispatch")
option(AMDLIBM "Use AMD LibM with flang when available" ON)
option(FFTZ "Use a standalone AOCL-FFTZ with flang when available" ON)
if(DEFINED ENV{FFTZ_ROOT})
  set(_fftz_default "$ENV{FFTZ_ROOT}")
else()
  set(_fftz_default "$ENV{HOME}/opt/aocl-fftz")
endif()
set(FFTZ_ROOT "${_fftz_default}" CACHE PATH "Standalone AOCL-FFTZ install prefix")

# Let project() load toolchain files and honour FC. Select the project's
# preferred compiler only when the caller left that decision to us.
if(NOT CMAKE_Fortran_COMPILER)
  if(FC_COMPILER)
    set(CMAKE_Fortran_COMPILER "${FC_COMPILER}")
  elseif("$ENV{FC}" STREQUAL "" AND NOT CMAKE_TOOLCHAIN_FILE AND NOT DEFINED ENV{CMAKE_TOOLCHAIN_FILE})
    # AOCC 6.0's aof (LLVM Flang based) before a bare flang, which may be ROCm's.
    find_program(CMAKE_Fortran_COMPILER NAMES ifx ifort aof flang amdflang flang-new gfortran REQUIRED)
  endif()
endif()
project(pyrpa LANGUAGES Fortran)

if(FC_COMPILER)
  get_filename_component(_requested_fc "${FC_COMPILER}" PROGRAM)
  get_filename_component(_requested_fc "${_requested_fc}" REALPATH)
  get_filename_component(_selected_fc "${CMAKE_Fortran_COMPILER}" REALPATH)
  if(NOT _requested_fc STREQUAL _selected_fc)
    message(FATAL_ERROR "FC_COMPILER=${FC_COMPILER} conflicts with ${CMAKE_Fortran_COMPILER}. "
                        "Use a separate build directory for each compiler.")
  endif()
endif()

if(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
  set(FCFAM ifx)
  set(_cxx_name icpx)
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
  set(FCFAM ifort)
  set(_cxx_name icpc)
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  set(FCFAM gfortran)
  get_filename_component(_fc_name "${CMAKE_Fortran_COMPILER}" NAME)
  string(REPLACE "gfortran" "g++" _cxx_name "${_fc_name}")
  if(_cxx_name STREQUAL _fc_name)
    set(_cxx_name g++)
  endif()
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^(Flang|LLVMFlang)$")
  # Flang: AOCC's classic flang; LLVMFlang: AOCC 6.0's aof, ROCm's amdflang, flang-new
  set(FCFAM flang)
  set(_cxx_name clang++)
else()
  message(FATAL_ERROR "Unsupported Fortran compiler: ${CMAKE_Fortran_COMPILER} (${CMAKE_Fortran_COMPILER_ID})")
endif()

if(NOT SL)
  if(FCFAM STREQUAL "flang" AND AOCL_ROOT)
    set(SL AOCL)
  elseif(MKLROOT)
    set(SL MKL)
  elseif(AOCL_ROOT)
    set(SL AOCL)
  else()
    set(SL OpenBLAS)
  endif()
endif()

# Resolve LP64 numerical libraries before compiling the kernel. A supplied
# prefix selects that installation even when several modules are loaded.
function(pyrpa_library out name)
  unset(_pyrpa_lib CACHE)
  if(ARGN)
    find_library(_pyrpa_lib NAMES "${name}" PATHS ${ARGN} NO_DEFAULT_PATH REQUIRED)
  else()
    find_library(_pyrpa_lib NAMES "${name}" REQUIRED)
  endif()
  set(${out} "${_pyrpa_lib}" PARENT_SCOPE)
  unset(_pyrpa_lib CACHE)
endfunction()

if(AOCL_ROOT)
  if(IS_DIRECTORY "${AOCL_ROOT}/lib_LP64")
    set(AOCL_LIBDIR "${AOCL_ROOT}/lib_LP64")
  else()
    set(AOCL_LIBDIR "${AOCL_ROOT}/lib")
  endif()
endif()
if(SL STREQUAL "MKL")
  if(MKLROOT)
    set(_mkl_dirs "${MKLROOT}/lib" "${MKLROOT}/lib/intel64")
  endif()
  if(FCFAM STREQUAL "gfortran")
    set(_mkl_names mkl_gf_lp64 mkl_gnu_thread)
  elseif(FCFAM STREQUAL "flang")
    set(_mkl_names mkl_intel_lp64 mkl_sequential)
  else()
    set(_mkl_names mkl_intel_lp64 mkl_intel_thread)
  endif()
  list(APPEND BLAS_LIBS -Wl,--push-state,--no-as-needed,--start-group)
  foreach(_name IN ITEMS ${_mkl_names} mkl_core)
    pyrpa_library(_lib "${_name}" ${_mkl_dirs})
    list(APPEND BLAS_LIBS "${_lib}")
  endforeach()
  list(APPEND BLAS_LIBS -Wl,--end-group,--pop-state pthread m dl)
  get_filename_component(_mkl_libdir "${_lib}" DIRECTORY)
  list(APPEND LINK_EXTRA "-Wl,-rpath,${_mkl_libdir}")
elseif(SL STREQUAL "AOCL")
  pyrpa_library(_flame flame ${AOCL_LIBDIR})
  pyrpa_library(_blis blis ${AOCL_LIBDIR})
  set(BLAS_LIBS "${_flame}" "${_blis}" m pthread)
  # Resolve libflame's own dependencies (including libaoclutils) at import.
  get_filename_component(_flame_dir "${_flame}" DIRECTORY)
  list(APPEND LINK_EXTRA -Wl,--disable-new-dtags "-Wl,-rpath,${_flame_dir}")
elseif(SL STREQUAL "OpenBLAS")
  pyrpa_library(BLAS_LIBS openblas)
else()
  message(FATAL_ERROR "Unknown SL='${SL}'. Choose MKL, AOCL or OpenBLAS.")
endif()

if(SL STREQUAL "MKL")
  set(FFT_BACKEND MKL)
elseif(FCFAM STREQUAL "flang" AND FFTZ AND EXISTS "${FFTZ_ROOT}/lib/libaocl_fftz.so"
       AND EXISTS "${FFTZ_ROOT}/lib/libfftw3.so")
  set(FFT_BACKEND AOCL-FFTZ)
  # The FFTZ wrapper shares its soname with AMD-FFTW. Keep FFTZ first even
  # when the AOCL module adds the latter to LD_LIBRARY_PATH.
  set(FFT_LIBS "${FFTZ_ROOT}/lib/libfftw3.so" "${FFTZ_ROOT}/lib/libaocl_fftz.so")
  list(PREPEND LINK_EXTRA -Wl,--disable-new-dtags "-Wl,-rpath,${FFTZ_ROOT}/lib")
else()
  set(FFT_BACKEND pocketfft)
  if(NOT CMAKE_CXX_COMPILER AND "$ENV{CXX}" STREQUAL "")
    get_filename_component(_fc_bin "${CMAKE_Fortran_COMPILER}" DIRECTORY)
    get_filename_component(_driver "${CMAKE_Fortran_COMPILER}" REALPATH)
    get_filename_component(_real_bin "${_driver}" DIRECTORY)
    find_program(CMAKE_CXX_COMPILER NAMES "${_cxx_name}" g++ HINTS "${_fc_bin}" "${_real_bin}" REQUIRED)
  endif()
  # A Clang driver may pick an incomplete GCC installation for libstdc++.
  # Use the working g++ toolchain when probing and compiling the C++ wrapper.
  if(CMAKE_CXX_COMPILER)
    get_filename_component(_cxx_name "${CMAKE_CXX_COMPILER}" NAME)
  else()
    get_filename_component(_cxx_name "$ENV{CXX}" NAME)
  endif()
  if(_cxx_name MATCHES "clang[+][+]|icpx")
    execute_process(COMMAND g++ -print-file-name=crtbegin.o
                    OUTPUT_VARIABLE _crt OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(IS_ABSOLUTE "${_crt}")
      get_filename_component(_gcc_dir "${_crt}" DIRECTORY)
      string(APPEND CMAKE_CXX_FLAGS_INIT " --gcc-install-dir=${_gcc_dir}")
    endif()
  endif()
  enable_language(CXX)
  set(FFT_SRC "${CMAKE_CURRENT_SOURCE_DIR}/src/fft_wrapper.cpp")
endif()

# ---- target CPU list -------------------------------------------------------
# Never -march=native: that targets the BUILD host, and an AVX-512 build started
# on an older node dies with SIGILL.  detect_arch.sh asks the compute nodes.
set(_SINGLE_LIB FALSE)
if(ARCH)
  set(ARCH_LIST "${ARCH}")
  set(_SINGLE_LIB TRUE)          # one target, plain libfmod.so, like `make ARCH=...`
elseif(NOT ARCH_LIST)
  execute_process(COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/detect_arch.sh"
                  OUTPUT_VARIABLE _detected RESULT_VARIABLE _rc
                  OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(_rc EQUAL 0 AND _detected)
    string(REPLACE "\n" ";" ARCH_LIST "${_detected}")
  else()
    # portable AVX2 level of the build host's vendor, as the makefile's default ARCH
    file(STRINGS /proc/cpuinfo _vendor REGEX "^vendor_id" LIMIT_COUNT 1)
    if(_vendor MATCHES "GenuineIntel")
      set(ARCH_LIST "x86-64-v3")
    else()
      set(ARCH_LIST "znver3")
    endif()
    message(WARNING "detect_arch.sh unavailable; falling back to ARCH_LIST=${ARCH_LIST}")
  endif()
endif()

# -mtune takes CPU names only (an x86-64-vN level tunes for 'generic'); ifort knows
# neither znver* nor the levels: plain ISA switches for those (no Intel CPUID check,
# unlike -x<code>), its own -march for Intel CPU names -- as in the makefile
function(arch_flags arch out_march out_mtune)
  if(arch MATCHES "^x86-64")
    set(${out_mtune} "generic" PARENT_SCOPE)
  else()
    set(${out_mtune} "${arch}" PARENT_SCOPE)
  endif()
  if(FCFAM STREQUAL "ifort")
    if(arch MATCHES "^znver" OR arch STREQUAL "x86-64-v3")
      set(${out_march} "-mavx2" PARENT_SCOPE)
    elseif(arch STREQUAL "x86-64-v4")
      set(${out_march} "-march=skylake-avx512" PARENT_SCOPE)
    elseif(arch STREQUAL "x86-64" OR arch STREQUAL "x86-64-v2")
      set(${out_march} "-msse4.2" PARENT_SCOPE)
    else()
      set(${out_march} "-march=${arch}" PARENT_SCOPE)
    endif()
  else()
    set(${out_march} "-march=${arch}" PARENT_SCOPE)
  endif()
endfunction()

# Keep configuration flags effective (in particular -O0/-g for Debug).
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build configuration" FORCE)
endif()
set(FFLAGS -fPIC)
if(FCFAM MATCHES "^if(x|ort)$")
  set(_omp_lib libiomp5.so)
  set(OMPFLAG -qopenmp)
  list(APPEND FFLAGS -heap-arrays)
  if(FCFAM STREQUAL "ifx")
    list(APPEND FFLAGS -funroll-loops -init:snan -finline-functions)
  endif()
  # AOCC's environment also exposes an incompatible omp_lib.mod to ifx.
  # Prefer the module belonging to the selected oneAPI compiler.
  execute_process(COMMAND "${CMAKE_Fortran_COMPILER}" -print-file-name=../opt/compiler/include/intel64/omp_lib.mod
                  OUTPUT_VARIABLE _omp_mod OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(IS_ABSOLUTE "${_omp_mod}" AND EXISTS "${_omp_mod}")
    get_filename_component(_omp_dir "${_omp_mod}" DIRECTORY)
    list(APPEND FFLAGS "-I${_omp_dir}")
  endif()
else()
  set(_omp_lib libomp.so)
  set(OMPFLAG -fopenmp)
  list(APPEND FFLAGS -funroll-loops)
  if(FCFAM STREQUAL "gfortran")
    set(_omp_lib libgomp.so)
    list(APPEND FFLAGS -cpp -ffree-form -ffree-line-length-none -finline-functions
                       -fimplicit-none -finit-integer=0 -finit-real=NaN)
  endif()
endif()

# AOCC exposes aliases for the Intel and GNU OpenMP runtimes on LIBRARY_PATH.
# Put the selected driver's own runtime first when creating the shared library.
execute_process(COMMAND "${CMAKE_COMMAND}" -E env --unset=LIBRARY_PATH
                "${CMAKE_Fortran_COMPILER}" "-print-file-name=${_omp_lib}"
                OUTPUT_VARIABLE _omp_libpath OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
# aof rejects -print-file-name: take the runtime installed beside the driver.
if(FCFAM STREQUAL "flang" AND NOT IS_ABSOLUTE "${_omp_libpath}")
  get_filename_component(_driver "${CMAKE_Fortran_COMPILER}" REALPATH)
  get_filename_component(_bin "${_driver}" DIRECTORY)
  set(_omp_libpath "${_bin}/../lib/libomp.so")
endif()
if(IS_ABSOLUTE "${_omp_libpath}" AND EXISTS "${_omp_libpath}")
  get_filename_component(_omp_libdir "${_omp_libpath}" DIRECTORY)
  list(APPEND LINK_EXTRA "-L${_omp_libdir}" "-Wl,-rpath,${_omp_libdir}")
endif()

if(FCFAM STREQUAL "flang" AND AMDLIBM AND AOCL_LIBDIR AND EXISTS "${AOCL_LIBDIR}/libalm.a")
  include(CheckFortranCompilerFlag)
  check_fortran_compiler_flag("-fveclib=AMDLIBM" HAS_AMDLIBM_FLAG)
  if(HAS_AMDLIBM_FLAG)
    pyrpa_library(_aoclutils aoclutils "${AOCL_LIBDIR}")
    list(APPEND FFLAGS -fveclib=AMDLIBM)
    set(MATH_LIBS -Wl,-Bsymbolic-functions -Wl,--exclude-libs,ALL "${AOCL_LIBDIR}/libalm.a" "${_aoclutils}")
  endif()
endif()

add_subdirectory(src)

function(add_fmod_variant arch outname)
  set(kernel "${outname}_kernel")
  add_library(${kernel} SHARED ${FMOD_SOURCES} ${FFT_SRC})
  set_target_properties(${kernel} PROPERTIES OUTPUT_NAME "${outname}" LINKER_LANGUAGE Fortran
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib"
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/${arch}")
  arch_flags("${arch}" _fmarch _mtune)
  target_compile_options(${kernel} PRIVATE
    "$<$<COMPILE_LANGUAGE:Fortran>:${FFLAGS};${OMPFLAG};${_fmarch}>")
  if(NOT FCFAM MATCHES "^if(x|ort)$")
    target_compile_options(${kernel} PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:-mtune=${_mtune}>")
  endif()
  if(FFT_SRC)
    set_target_properties(${kernel} PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES)
    target_compile_options(${kernel} PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:-funroll-loops;-march=${arch};-mtune=${_mtune}>")
  endif()
  target_link_options(${kernel} PRIVATE ${OMPFLAG} -Wl,-z,defs ${LINK_EXTRA})
  target_link_libraries(${kernel} PRIVATE ${MATH_LIBS} ${FFT_LIBS} ${BLAS_LIBS})

  # Separate build trees can target the same loader filename. Republish even
  # when a previously built tree already has an up-to-date kernel.
  add_custom_target(${outname} ALL
    COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/publish-library.sh" "$<TARGET_FILE:${kernel}>"
            "${CMAKE_CURRENT_SOURCE_DIR}/lib${outname}.so"
    BYPRODUCTS "${CMAKE_CURRENT_SOURCE_DIR}/lib${outname}.so"
    DEPENDS ${kernel} VERBATIM)
endfunction()

foreach(_arch IN LISTS ARCH_LIST)
  if(_SINGLE_LIB)
    add_fmod_variant(${_arch} fmod)
  else()
    add_fmod_variant(${_arch} fmod_${_arch})
  endif()
endforeach()

message(STATUS "Fortran compiler: ${CMAKE_Fortran_COMPILER} (${CMAKE_Fortran_COMPILER_ID})")
message(STATUS "BLAS/LAPACK: ${SL}")
message(STATUS "FFT backend: ${FFT_BACKEND}")
message(STATUS "CPU targets: ${ARCH_LIST}")
