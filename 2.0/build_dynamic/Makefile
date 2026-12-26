# Linux/macOS Makefile for PLINK 2.0.
#
# Compilation options (leave blank after "=" to disable, put "= 1" to enable):
#   Do not use AVX2 instructions: NO_AVX2
#   Do not use SSE4.2 instructions: NO_SSE42
#   Print clear error message if SSE42/AVX2 needed but missing: CPU_CHECK
#   Do not link to LAPACK: NO_LAPACK
#   Use only -O2 optimization for zstd (may be necessary for gcc 4.x): ZSTD_O2
#   Statically link zlib: STATIC_ZLIB
#   Statically link zstd: STATIC_ZSTD
#   Link to MKL with 64-bit indexes (dynamically): DYNAMIC_MKL
#     (this also requires MKLROOT and MKL_IOMP5_DIR to be defined, and
#     LD_LIBRARY_PATH to include the appropriate directories)
#   Link statically to AOCL with 64-bit indexes: STATIC_AOCL
#     (this supports older OSes than dynamic linking)
#   Link to generic -lcblas -llapacke -llapack -lblas, also on macOS instead
#     of Accelerate (e.g. conda's switchable libblas): CBLAS_LAPACKE
#   32-bit binary (also sets STATIC_ZLIB and ZSTD_O2):
#     FORCE_32BIT (warning: you may need to add a zconf.h symlink to make that
#     work)
#   Debug symbols: change DEBUG to -g (still incompatible with -flto?)
#   Enable S3 input support via libcurl: USE_S3
#     (requires libcurl >= 7.75.0)
NO_AVX2 = 1
NO_SSE42 = 1
CPU_CHECK = 1
NO_LAPACK =
ZSTD_O2 = 1
STATIC_ZLIB =
STATIC_ZSTD ?= 1
DYNAMIC_MKL =
MKLROOT = /opt/intel/oneapi/mkl/2025.1
MKL_IOMP5_DIR = /opt/intel/oneapi/compiler/2025.1/lib
STATIC_AOCL =
AOCLROOT = /home/admin/aocl/5.1.0/gcc
CBLAS_LAPACKE =
FORCE_32BIT =
USE_S3 =
# Giving up on -flto default for now (Mar 2026) due to the high frequency of
# gcc 10.2 crashes.  Will try again after next upgrade of my own build
# machines.
# DEBUG = -flto
DEBUG =
CC ?= gcc
CXX ?= g++

BASEFLAGS= -DZSTD_MULTITHREAD -ffp-contract=off
# ***** end configuration *****

BASEFLAGS += ${DEBUG}

include ../Makefile.src

CFLAGS ?=
CXXFLAGS ?=
MAC_NEW_LAPACK ?= -DACCELERATE_NEW_LAPACK
LDFLAGS ?=
LDLIBS = -lm -lpthread ${DEBUG}
ZLIB=
ARCH32=
CPUCHECK_FLAGS = ${DEBUG}

ifdef FORCE_32BIT
  # this should work on Debian 10 with the right packages installed.
  STATIC_ZLIB = 1
  ZSTD_O2 = 1
  BASEFLAGS += -msse -mfpmath=sse
  ARCH32 = -m32 -march=i686
  CXXFLAGS += -std=c++17
else
  ifdef NO_AVX2
    # Omitting -mavx2 is not enough on its own: some toolchains (e.g. GCC on
    # the ubuntu-26.04 GitHub runner image) target x86-64-v3 by default, which
    # would still yield an AVX2 binary.  Reset to the x86-64 baseline first.
    ifneq (,$(findstring x86_64,$(shell $(CC) -dumpmachine)))
      BASEFLAGS += -march=x86-64
    endif
    ifndef NO_SSE42
      BASEFLAGS += -msse4.2
      ifdef CPU_CHECK
        BASEFLAGS += -DCPU_CHECK_SSE42
        CPUCHECK_FLAGS = ${DEBUG} -O2 -DCPU_CHECK_SSE42 ${CXXWARN2}
      endif
    endif
  else
    BASEFLAGS += -mavx2 -mbmi -mbmi2 -mfma -mlzcnt
    ifdef CPU_CHECK
      BASEFLAGS += -DCPU_CHECK_AVX2
      CPUCHECK_FLAGS = ${DEBUG} -O2 -DCPU_CHECK_AVX2 ${CXXWARN2}
    endif
  endif
  # plink2_base tries to use C++ <execution> header when compiled with C++20 or
  # newer; this typically requires something like -ltbb to be added to
  # LDLIBS.
  CXXFLAGS += -std=c++17
endif
BASEFLAGS += ${ARCH32}

CFLAGS += -O2 -std=gnu99
# zstd appears to be seriously targeted at -O3; see 26 Jul 2016 entry at
# cbloom.com/rants.html
ZCFLAGS = ${CFLAGS}
ifndef ZSTD_O2
  ZCFLAGS += -O3
endif
# this actually needs to be named "CXXFLAGS"
CXXFLAGS += -O2

############################
# PLINK2 Linux build update:

# Old BLASFLAGS=-llapack -lblas -lcblas -latlas fails on Ubuntu 22.04/24.04 (lcblas/Atlas gone).

# Fixed: BLASFLAGS=-llapacke -llapack -lopenblas

# Install: libopenblas-dev liblapack-dev liblapacke-dev zlib1g-dev

# macOS build unaffected (still uses Accelerate)

# Works cleanly in Docker / GitHub Actions

## Old:
# BLASFLAGS=-llapack -lblas -lcblas -latlas

## Update:
BLASFLAGS =
BLASLIBS ?= -llapacke -llapack -lopenblas

###########################

ifdef STATIC_ZLIB
  BASEFLAGS += -DSTATIC_ZLIB
  LDFLAGS += -L.
  LDLIBS += ../../zlib-${ZLIB_VER}/libz.a
else
  LDLIBS += -lz
endif

SKIP_STATIC_ZSTD =
ifndef STATIC_ZSTD
  BASEFLAGS += -DIGNORE_BUNDLED_ZSTD
  ZCSRC2 =
  ZSSRC2 =
  SKIP_STATIC_ZSTD = echo
  OBJ = $(CSRC:.c=.o) $(CCSRC:.cc=.o)
  OBJL = $(notdir $(OBJ))
  LDLIBS += -lzstd
endif

LIBTOOL=ar
STATIC=rcs
UNAME := $(shell uname)
ifeq ($(UNAME), Darwin)
  ifdef FORCE_32BIT
    $(error 32-bit OS X builds are not supported)
  endif
  ifdef DYNAMIC_MKL
    $(error MKL is not currently supported on OS X)
  endif
  ifdef STATIC_AOCL
    $(error AOCL is not currently supported on OS X)
  endif
  BLASLIBS = -framework Accelerate
  CFLAGS += -I/usr/local/include
  CXXFLAGS += -I/usr/local/include -stdlib=libc++ ${MAC_NEW_LAPACK}
  # Search the SDK's library directory before /usr/local/lib, so -lz links
  # Apple's system zlib (about twice as fast at inflate) rather than a stock
  # zlib that may be installed in /usr/local/lib.
  MACOS_SDK := $(shell xcrun --show-sdk-path 2>/dev/null)
  ifneq ($(MACOS_SDK),)
    LDFLAGS += -L$(MACOS_SDK)/usr/lib
  endif
  LDFLAGS += -L/usr/local/lib
  LIBTOOL=libtool
  STATIC=-static
else
  ifdef DYNAMIC_MKL
    ifdef NO_LAPACK
      $(error DYNAMIC_MKL and NO_LAPACK conflict)
    endif
    ifdef FORCE_32BIT
      $(error DYNAMIC_MKL + FORCE_32BIT not supported)
    endif
    ifdef STATIC_AOCL
      $(error DYNAMIC_MKL + STATIC_AOCL does not make sense)
    endif
    BASEFLAGS += -DDYNAMIC_MKL -DLAPACK_ILP64 -I${MKLROOT}/include
    BLASFLAGS = -L${MKLROOT}/lib/intel64 -L${MKL_IOMP5_DIR} -Wl,--no-as-needed
    BLASLIBS = -lmkl_intel_ilp64 -lmkl_intel_thread -lmkl_core -liomp5 -ldl
  endif
  ifdef STATIC_AOCL
    ifdef NO_LAPACK
      $(error STATIC_AOCL and NO_LAPACK conflict)
    endif
    ifdef FORCE_32BIT
      $(error STATIC_AOCL + FORCE_32BIT not supported)
    endif
    BASEFLAGS += -DUSE_AOCL -DLAPACK_ILP64 -I${AOCLROOT}/include
    BLASFLAGS = -L.
    BLASLIBS += ${AOCLROOT}/lib/libflame.a ${AOCLROOT}/lib/libblis.a ${AOCLROOT}/lib/libau_cpuid.a -lgomp -ldl
  endif
endif

ifdef CBLAS_LAPACKE
  ifdef NO_LAPACK
    $(error CBLAS_LAPACKE and NO_LAPACK conflict)
  endif
  ifdef DYNAMIC_MKL
    $(error CBLAS_LAPACKE and DYNAMIC_MKL conflict)
  endif
  ifdef STATIC_AOCL
    $(error CBLAS_LAPACKE and STATIC_AOCL conflict)
  endif
  BASEFLAGS += -DUSE_CBLAS_LAPACKE
  BLASLIBS = -lcblas -llapacke -llapack -lblas
  # The BLAS thread-count setters are weak references resolved at load time.
  ifeq ($(UNAME), Darwin)
    BLASFLAGS = -Wl,-U,_openblas_set_num_threads -Wl,-U,_MKL_Set_Num_Threads -Wl,-U,_bli_thread_set_num_threads -Wl,-U,_BLASSetThreading
  else
    BASEFLAGS += -fPIE
    CPUCHECK_FLAGS += -fPIE
    BLASFLAGS = -pie
  endif
endif

# OpenBLAS is multithreaded by default.  Without USE_OPENBLAS, plink2 can't turn
# that off, and OpenBLAS's multithreaded LAPACK functions need more stack space
# than plink2's worker threads have.
ifneq ($(UNAME), Darwin)
  ifeq ($(NO_LAPACK)$(DYNAMIC_MKL)$(STATIC_AOCL)$(CBLAS_LAPACKE),)
    # -lopenblas..., or a path to libopenblas...
    ifneq ($(filter -lopenblas% -l:libopenblas%,$(BLASLIBS))$(filter libopenblas%,$(notdir $(filter-out -%,$(BLASLIBS)))),)
      BASEFLAGS += -DUSE_OPENBLAS
    endif
  endif
endif

ifdef NO_LAPACK
  BASEFLAGS += -DNOLAPACK
  BLASFLAGS =
  BLASLIBS =
endif
LDFLAGS += ${BLASFLAGS}
LDLIBS += ${BLASLIBS}

ifdef USE_S3
  BASEFLAGS += -DUSE_S3 -DS3STREAM_ENABLE
  LDLIBS += -lcurl
endif

CFLAGS += ${BASEFLAGS} ${CWARN2} ${CINCLUDE2}
ZCFLAGS += ${BASEFLAGS} ${CWARN2} ${ZSTD_INCLUDE2}
CXXFLAGS += ${BASEFLAGS} ${CXXWARN2} ${CXXINCLUDE2}

ifdef FORCE_32BIT
  CXXFLAGS += -Wno-sign-compare
endif

SFX ?= ""

all: plink2$(SFX) pgen_compress$(SFX)

plink2$(SFX): $(CSRC2) $(ZCSRC2) $(ZSSRC2) $(CCSRC2) ../plink2_cpu.cc
	$(CC) $(CFLAGS) $(CSRC2) -c
	$(SKIP_STATIC_ZSTD) $(CC) $(ZCFLAGS) $(ZCSRC2) $(ZSSRC2) -c
	$(CXX) $(CXXFLAGS) $(CCSRC2) -c
	$(CXX) $(CPUCHECK_FLAGS) ../plink2_cpu.cc -c
	$(CXX) $(LDFLAGS) $(OBJL) plink2_cpu.o $(ARCH32) -o $@ $(LDLIBS)

pgen_compress$(SFX): $(PGCSRC2)
	$(CXX) $(CXXFLAGS) $(PGCSRC2) -o $@ $(LDLIBS)

pgenlib.a: $(PGENLIB_CCSRC2)
	$(CXX) $(CXXFLAGS) $(PGENLIB_CCSRC2) -c
	$(LIBTOOL) $(STATIC) -o $@ $(PGENLIB_OBJL)

plink2lib.a: $(CSRC2) $(ZCSRC2) $(ZSSRC2) $(PLINK2LIB_CCSRC2)
	$(CC) $(CFLAGS) $(CSRC2) -c
	$(CC) $(ZCFLAGS) $(ZCSRC2) $(ZSSRC2) -c
	$(CXX) $(CXXFLAGS) $(PLINK2LIB_CCSRC2) -c
	$(LIBTOOL) $(STATIC) -o $@ $(PLINK2LIB_OBJL)

static_pgenlib_test: pgenlib.a ../pgen_compress.cc
	$(CXX) $(CXXFLAGS) -o $@ ../pgen_compress.cc -L. pgenlib.a $(LDLIBS)

static_plink2lib_test: plink2lib.a ../pgen_compress.cc
	$(CXX) $(CXXFLAGS) -o $@ ../pgen_compress.cc -L. plink2lib.a $(LDLIBS)

.PHONY: clean
clean:
	rm -f *.o
	rm -f plink2.s
	rm -f plink2
	rm -f pgen_compress
	rm -f pgenlib.a
	rm -f plink2lib.a
	rm -f static_pgenlib_test
	rm -f static_plink2lib_test
