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
#   32-bit binary (also sets STATIC_ZLIB and ZSTD_O2):
#     FORCE_32BIT (warning: you may need to add a zconf.h symlink to make that
#     work)
#   Debug symbols: change DEBUG to -g (still incompatible with -flto?)
#   Compile the aligned-access code paths instead of the unaligned ones, and
#     let the alignment sanitizer check them: NO_UNALIGNED
#     (this is a second configuration, not a replacement for the default one:
#     the #ifndef NO_UNALIGNED code is what production binaries run, so it
#     still needs its own sanitizer coverage)
NO_UNALIGNED =
NO_AVX2 = 1
NO_SSE42 = 1
CPU_CHECK = 1
NO_LAPACK =
ZSTD_O2 = 1
STATIC_ZLIB =
STATIC_ZSTD = 1
DYNAMIC_MKL =
MKLROOT = /opt/intel/oneapi/mkl/2025.1
MKL_IOMP5_DIR = /opt/intel/oneapi/compiler/2025.1/lib
STATIC_AOCL =
AOCLROOT = /home/admin/aocl/5.1.0/gcc
FORCE_32BIT =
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

LINKFLAGS=-lm -lpthread ${DEBUG}
ZLIB=
ARCH32=
CPUCHECK_FLAGS = ${DEBUG}

ifdef FORCE_32BIT
  # this should work on Debian 10 with the right packages installed.
  STATIC_ZLIB = 1
  ZSTD_O2 = 1
  BASEFLAGS += -msse -mfpmath=sse
  ARCH32 = -m32 -march=i686
  CXXFLAGS = -std=c++17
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
  # LINKFLAGS.
  CXXFLAGS = -std=c++17
endif
BASEFLAGS += ${ARCH32}
SANFLAGS = -fsanitize=address,undefined
ifdef NO_UNALIGNED
  BASEFLAGS += -DNO_UNALIGNED
else
  # The default configuration reads and writes vectors at unaligned addresses
  # on purpose, so the alignment check has to be off for it.
  SANFLAGS += -fno-sanitize=alignment
endif
BASEFLAGS += ${SANFLAGS} -fno-omit-frame-pointer -g
LINKFLAGS += ${SANFLAGS}

CFLAGS=-O1 -std=gnu99
# zstd appears to be seriously targeted at -O3; see 26 Jul 2016 entry at
# cbloom.com/rants.html
ifdef ZSTD_O2
  ZCFLAGS=-O1 -std=gnu99
else
  ZCFLAGS=-O3 -std=gnu99
endif
# this actually needs to be named "CXXFLAGS"
CXXFLAGS += -O1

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
BLASFLAGS=-llapacke -llapack -lopenblas

###########################

ifdef STATIC_ZLIB
  BASEFLAGS += -DSTATIC_ZLIB
  LINKFLAGS += -L. ../../zlib-${ZLIB_VER}/libz.a
else
  LINKFLAGS += -lz
endif

ifndef STATIC_ZSTD
  BASEFLAGS += -DIGNORE_BUNDLED_ZSTD
  ZCSRC2 =
  ZSSRC2 =
  OBJ = $(CSRC:.c=.o) $(CCSRC:.cc=.o)
  OBJL = $(notdir $(OBJ))
  LINKFLAGS += -lzstd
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
  BLASFLAGS=-framework Accelerate
  CFLAGS += -I/usr/local/include
  CXXFLAGS += -I/usr/local/include -stdlib=libc++ -DACCELERATE_NEW_LAPACK
  # Search the SDK's library directory before /usr/local/lib, so -lz links
  # Apple's system zlib (about twice as fast at inflate) rather than a stock
  # zlib that may be installed in /usr/local/lib.
  MACOS_SDK := $(shell xcrun --show-sdk-path 2>/dev/null)
  ifneq ($(MACOS_SDK),)
    LINKFLAGS += -L$(MACOS_SDK)/usr/lib
  endif
  LINKFLAGS += -L/usr/local/lib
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
    BLASFLAGS = -L${MKLROOT}/lib/intel64 -L${MKL_IOMP5_DIR} -Wl,--no-as-needed -lmkl_intel_ilp64 -lmkl_intel_thread -lmkl_core -liomp5
    LINKFLAGS += -ldl
  endif
  ifdef STATIC_AOCL
    ifdef NO_LAPACK
      $(error STATIC_AOCL and NO_LAPACK conflict)
    endif
    ifdef FORCE_32BIT
      $(error STATIC_AOCL + FORCE_32BIT not supported)
    endif
    BASEFLAGS += -DUSE_AOCL -DLAPACK_ILP64 -I${AOCLROOT}/include
    BLASFLAGS = -L. ${AOCLROOT}/lib/libflame.a -L. ${AOCLROOT}/lib/libblis.a -L. ${AOCLROOT}/lib/libau_cpuid.a -lgomp
    LINKFLAGS += -ldl
  endif
endif

# OpenBLAS is multithreaded by default.  Without USE_OPENBLAS, plink2 can't turn
# that off, and OpenBLAS's multithreaded LAPACK functions need more stack space
# than plink2's worker threads have.
ifneq ($(UNAME), Darwin)
  ifeq ($(NO_LAPACK)$(DYNAMIC_MKL)$(STATIC_AOCL),)
    # -lopenblas..., or a path to libopenblas...
    ifneq ($(filter -lopenblas% -l:libopenblas%,$(BLASFLAGS))$(filter libopenblas%,$(notdir $(filter-out -%,$(BLASFLAGS)))),)
      BASEFLAGS += -DUSE_OPENBLAS
    endif
  endif
endif

ifdef NO_LAPACK
  BASEFLAGS += -DNOLAPACK
  BLASFLAGS=
endif

CFLAGS += ${BASEFLAGS} ${CWARN2} ${CINCLUDE2}
ZCFLAGS += ${BASEFLAGS} ${CWARN2} ${ZSTD_INCLUDE2}
CXXFLAGS += ${BASEFLAGS} ${CXXWARN2} ${CXXINCLUDE2}

ifdef FORCE_32BIT
  CXXFLAGS += -Wno-sign-compare
endif

SFX ?= ""

all: plink2$(SFX) pgen_compress$(SFX)

# Each source file gets its own compiler invocation, so "make -j" can run them
# in parallel.
vpath %.c $(sort $(dir $(CSRC2) $(ZCSRC2)))
vpath %.S $(sort $(dir $(ZSSRC2)))
vpath %.cc $(sort $(dir $(CCSRC2)))

COBJL = $(notdir $(CSRC:.c=.o))
ZCOBJL = $(notdir $(ZCSRC:.c=.o))
ZSOBJL = $(notdir $(ZSSRC:.S=.o))
CCOBJL = $(notdir $(CCSRC:.cc=.o))
ALLOBJL = $(COBJL) $(ZCOBJL) $(ZSOBJL) $(CCOBJL) plink2_cpu.o pgen_compress.o

# The compiler flags are recorded in .build_config, and every object depends on
# it, so a change of configuration (e.g. NO_UNALIGNED=1 after a default build)
# recompiles everything instead of relinking objects built for the other one.
# Whether the recorded flags still match is decided while the Makefile is
# read, but the file is only written by its rule: "make -n" and "make -q" then
# report a rebuild without recording anything, and "make clean all" works,
# since the rule recreates the file after clean has removed it.  The quoting
# is git's (see GIT-CFLAGS in its Makefile), so that flags containing quotes
# or backslashes are recorded as they are.
BUILD_CONFIG = $(CC) $(CFLAGS) | $(ZCFLAGS) | $(CXX) $(CXXFLAGS) | $(CPUCHECK_FLAGS)

BUILD_CONFIG_STALE :=
ifneq ($(BUILD_CONFIG),$(shell cat .build_config 2>/dev/null))
  BUILD_CONFIG_STALE = FORCE
endif
# In "make -j clean all", make may look at the objects before clean deletes
# them, and then rebuilds them only because .build_config is remade after
# clean (see the order-only prerequisite below), so remake it then too.
ifeq ($(firstword $(MAKECMDGOALS)),clean)
  BUILD_CONFIG_STALE = FORCE
endif

.build_config: $(BUILD_CONFIG_STALE)
	@printf '%s\n' '$(subst ','\'',$(BUILD_CONFIG))' > $@

.PHONY: FORCE
FORCE:

# Header dependencies are coarse: a change to any plink2, libdeflate or zstd
# header rebuilds every object.
HEADERS = $(wildcard ../*.h ../include/*.h ../libdeflate/*.h ../libdeflate/lib/*.h ../libdeflate/lib/*/*.h ../zstd/lib/*.h ../zstd/lib/*/*.h)

$(ALLOBJL): .build_config $(HEADERS)

# In "make -j clean all", build nothing until clean has finished.  Only when
# clean is the first goal, so "make all clean" still ends with a clean tree.
.build_config $(ALLOBJL): | $(filter clean,$(firstword $(MAKECMDGOALS)))

$(COBJL): %.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

$(ZCOBJL): %.o: %.c
	$(CC) $(ZCFLAGS) -c $< -o $@

$(ZSOBJL): %.o: %.S
	$(CC) $(ZCFLAGS) -c $< -o $@

$(CCOBJL) pgen_compress.o: %.o: %.cc
	$(CXX) $(CXXFLAGS) -c $< -o $@

plink2_cpu.o: ../plink2_cpu.cc
	$(CXX) $(CPUCHECK_FLAGS) -c $< -o $@

plink2$(SFX): $(OBJL) plink2_cpu.o
	$(CXX) $(OBJL) plink2_cpu.o $(ARCH32) -o $@ $(BLASFLAGS) $(LINKFLAGS)

# pgen_compress shares the pgenlib objects with plink2, so a repeat make only
# relinks it.
pgen_compress$(SFX): $(PGENLIB_OBJL) pgen_compress.o
	$(CXX) $(CXXFLAGS) $(PGENLIB_OBJL) pgen_compress.o -o $@

# These compile into the same object files as plink2, so they record their
# flags in .build_config too; otherwise "make pgenlib.a NO_UNALIGNED=1" and
# then "make" would link plink2 from a mix of both configurations.
pgenlib.a: $(PGENLIB_CCSRC2) .build_config
	$(CXX) $(CXXFLAGS) $(PGENLIB_CCSRC2) -c
	$(LIBTOOL) $(STATIC) -o $@ $(PGENLIB_OBJL)

plink2lib.a: $(CSRC2) $(ZCSRC2) $(ZSSRC2) $(PLINK2LIB_CCSRC2) .build_config
	$(CC) $(CFLAGS) $(CSRC2) -c
	$(CC) $(ZCFLAGS) $(ZCSRC2) $(ZSSRC2) -c
	$(CXX) $(CXXFLAGS) $(PLINK2LIB_CCSRC2) -c
	$(LIBTOOL) $(STATIC) -o $@ $(PLINK2LIB_OBJL)

static_pgenlib_test: pgenlib.a ../pgen_compress.cc
	$(CXX) $(CXXFLAGS) -o $@ ../pgen_compress.cc -L. pgenlib.a

static_plink2lib_test: plink2lib.a ../pgen_compress.cc
	$(CXX) $(CXXFLAGS) -o $@ ../pgen_compress.cc -L. plink2lib.a

.PHONY: clean
clean:
	rm -f *.o .build_config
	rm -f plink2
	rm -f pgen_compress
	rm -f pgenlib.a
	rm -f plink2lib.a
	rm -f static_pgenlib_test
	rm -f static_plink2lib_test
