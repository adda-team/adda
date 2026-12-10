# Main Makefile for ADDA
# Requires GNU make (at least 3.81) to execute. 
# Actual compiling goes in folders 'seq', 'mpi', and 'ocl' for sequential, parallel (MPI), and OpenCL (GPU accelerated)
# version respectively
#
# Copyright (C) ADDA contributors
# This file is part of ADDA.
#
# ADDA is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as
# published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
#
# ADDA is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with ADDA. If not, see
# <http://www.gnu.org/licenses/>.

#=======================================================================================================================
# !!! This Makefile accepts (can be controlled by) the following environmental variables. First, standared ones: 
# CFLAGS, FFLAGS, CXXFLAGS are passed to C, Fortran, and C++ compiler, respectively,
# LDFLAGS and LDLIBS are passed to the linker. The given values (if any) are further supplemented below. The setting of
# environment variables can be done together with the invocation of make, e.g.:
# > CFLAGS=... make ...
# Alternatively, they can also be given in the command line to make (i.e., make CFLAGS=... ...), but it will override
# all values specified (added) in this Makefile. This is especially critical for CFLAGS which should be overridden only
# with much care, including all relevant flags in the new value.
# Such override can be used for any other variables inside this Makefile (assuming you know what you are doing).
#
# CPPFLAGS (C preprocessor flags) from the environment (command line) are passed to all compiler invocations
# without any updates in the Makefiles (so no issues with overriding).
#
# CC, CXX, and FC define the actual compiler executables. If not, the values given below are used (see COMPILER below),
# MPICC defines the MPI wrapper for C compiler (see mpi/Makefile).
#
# FFTW3_INC_PATH and FFTW3_LIB_PATH define paths to headers and libraries of FFTW3 (can also be set below)
#
# ADDA-specific variables (explaned and can be set below):
# FORT_LIB_PATH - path to Fortran libraries 
# EXTRA_FLAGS is passed to all compilers and the linker
# OPTIONS define the compilation mode and features
# COMPILER defines the compiler profile
#=======================================================================================================================

# Test version and features of GNU make
ifeq ($(.FEATURES),)
  $(error GNU make version 3.81 or higher is required)
endif
ifeq ($(filter else-if,$(.FEATURES)),)
  $(error make does not support else-if)
endif

# Parallelization options. The number can be adjusted according to the number of cores. Alternatively, it can be turned
# off (overridden) by adding -j1 to the make invocation
MAKEFLAGS += -j8
ifneq ($(filter output-sync,$(.FEATURES)),)
# this compromises clearness of the output with interactivity. --output-sync=recurse is the most robust, but the
# ouput will appear only at the end (for such scenarios, one can use -s instead)
  MAKEFLAGS += --output-sync=target --no-print-directory
endif

#=======================================================================================================================
# Fixed definitions for non-compilation targets
#=======================================================================================================================

# Note on cpp vs. cxx. We follow the standard historic naming conventions, which are inconsistent to each other. 
# All variables inside makefiles are named with CXX prefix, according to the standard for CXX and CXXFLAGS. 
# However, we use NO_CPP flag in agreement with .cpp file extension and src/cpp folder in ADDA tree.

SHELL      := /bin/sh
# Separate directories to store Makefiles and .o and .d files for sequential and MPI executables
SEQ        := seq
MPI        := mpi
OCL        := ocl
# Names of executables
PROGSEQ    := adda
PROGMPI    := adda_mpi
PROGOCL    := adda_ocl
# Targets implying compilation (empty one is always included)
NONTRIVIAL := all seq mpi ocl
# Files to store last-used command lines for linker, C and Fortran compilers
LDOPTSFILE  := .ldopts
COPTSFILE   := .copts
CXXOPTSFILE := .cxxopts
FOPTSFILE   := .fopts
# this is to simplify cleaning commands
OPTSFILES   := $(LDOPTSFILE) $(COPTSFILE) $(FOPTSFILE) $(CXXOPTSFILE)
# Common makefile to be included from the child Makefiles
COMMONMK    := ../common.mk

#=======================================================================================================================
# !!! Start of control section. Flags and options here can be modified by user. However, the default set of options may
# work out-of-box on some systems.

# First section contains general variables used by non-compilation targets (clean, install, etc.)
#=======================================================================================================================

# nothing here yet

#=======================================================================================================================
# Below are flags and options specific for compilation. If compiling with MPI or OpenCL support please also look at
# control sections in files 'mpi/Makefile' and 'ocl/Makefile' respectively.

# Everything from here down to the main action part of this Makefile is skipped if targets specified in the command line
# do not imply compilation.
ifneq ($(if $(MAKECMDGOALS),$(if $(filter $(NONTRIVIAL),$(MAKECMDGOALS)),1,),1),)
#=======================================================================================================================

# ---Optional flags---
# Uncomment those that you find appropriate; additional information is in specified headers. One can also export
# environmental variable OPTIONS before executing make, or define its value in the command line of make. For instance,
# 'make OPTIONS=DEBUG ...' or 'make OPTIONS+=DEBUG ...'. If several options need to be given, they should be given as
# one argument in quotes with its parts separated by spaces, e.g. 'make OPTIONS="DEBUG FFT_TEMPERTON" ...'. OPTIONS that
# are uncommented below are appended to the list specified elsewhere. Full list of possible options is the following:
VALID_OPTS := DEBUG DEBUGFULL FFT_TEMPERTON PRECISE_TIMING NOT_USE_LOCK ONLY_LOCKFILE NO_FORTRAN NO_CPP \
              OVERRIDE_STDC_TEST OCL_READ_SOURCE_RUNTIME CLFFT_APPLE SPARSE USE_SSE3 OCL_BLAS NO_GITHASH HOMEBREW \

# Debug mode. By default, release configuration is used (no debug, no warnings, maximum optimization). DEBUG turns on
# producing debugging symbols (-g) and warnings and brings optimization down to O1. DEBUGFULL turns off optimization 
# completely and turns on additional diagnostic messages in the source code (debug.c/h).
#override OPTIONS += DEBUG
#override OPTIONS += DEBUGFULL

# Not clear if that is beneficial
#override OPTIONS += USE_SSE3

# Temperton FFT (fft.h).
#override OPTIONS += FFT_TEMPERTON

# Precise timing (prec_timing.h).
#override OPTIONS += PRECISE_TIMING

# Controls the mode of file locking, if any (io.h). Use at maximum one of the following options.
#override OPTIONS += NOT_USE_LOCK
#override OPTIONS += ONLY_LOCKFILE

# This should be uncommented, if compiling of Fortran sources cause problems. However, currently a number of ADDA
# (optional) features rely on Fortran sources, in particular: IGT, Temperton FFT. This features will not work if line
# below is uncommented.
#override OPTIONS += NO_FORTRAN

# This should be uncommented, if compiling of C++ sources cause problems. However, currently a number of ADDA (optional)
# features rely on C++ sources, in particular: OpenCL version. This features will not work if line below is uncommented.
#override OPTIONS += NO_CPP

# ADDA code relies on certain parts of C99 standard, therefore support of this standard is checked at compile time (and
# error is produced if the test fails). However, if you believe that your compiler supports all the required features
# (listed in const.h), but do not define itself conforming to C99, you may uncomment the following option to override
# the test. Do it at your own risk!
#override OPTIONS += OVERRIDE_STDC_TEST

# By default OpenCL version of ADDA reads CL kernel source from file(s) *.cl during compilation and stores them as
# static string, which is compiled into the GPU code at runtime. Alternative option is to read these files at runtime.
# This creates hassle of keeping .cl files together with the executable, but may be a bit more robust/portable than
# the default approach. Uncomment the following option to enable reading of kernel sources at runtime.
#override OPTIONS += OCL_READ_SOURCE_RUNTIME

# APPLE clFFT (fft.h)
#override OPTIONS += CLFFT_APPLE

# Uses clBLAS library for iterative solver (currently, only in BiCG, no effect on the other methods)
#override OPTIONS += OCL_BLAS

# By default, this Makefile invokes a Bash script that will determine the current git commit hash and pass it to
# ADDA source (so it is produced in the output of 'adda -V'. If this causes any problems (including significant delays),
# the functionality can be disabled by uncommenting the following line.
#override OPTIONS += NO_GITHASH

# Adds paths to libraries and headers of packages installed by Homebrew (if it is not done system-wide by Homebrew
# itself). Assumes that $(HOMEBREW_PREFIX) is provided by the system
#override OPTIONS += HOMEBREW

# ---Compilers---
# The COMPILER setting separates a compiler family/profile from the actual executable names (or versions). It selects
# the profile's compilation options, optimization levels, warnings, and libraries, while CC, CXX, and FC select the
# actual C, C++, and Fortran invocations. Default values of those are contained in each profile, but they are overriden
# by anything coming from the environment.
# For any modern compilers, e.g., clang or clang-based, it is recommended first to try the GNU profile with appropriate
# CC=..., etc., hoping that it will recognize GNU options reasonably well. If it does not work, create a new profile.
#
# We assume that all compilers support -isystem, which is used instead of -I to suppress warnings from external headers.
# Such warnings were noticed, e.g., in Microsoft MPI headers.
# 
# Choose one of the following
# gnu - tested for multiple versions starting from 3.2.3
# intel (Intel C++ and Fortran Compilers Classic) - tested for versions starting from 9.0, but recently only on 2021.1
# intelX (Intel oneAPI C++ Compiler, based on LLVM, and new Fortran compiler) - tested on version 2021.1
# other -
COMPILER := gnu

# Additional options for compiler. Flags specified below are appended to the ones specified in the environment or
# command line of make (see explanation above for OPTIONS). The same value is used for all programming languages to be
# compiled and for linker. In particular, "-m32" may be used to force 32 bit compilation in 64 bit environment. However,
# it also requires proper libraries (especially, external ones, like FFTW3 or MPI) to be supplied.
override EXTRA_FLAGS +=

# --FFTW3 paths--
# Specify path to headers and libraries of FFTW3. Some systems do not need them at all, some specify special global
# variables (first or second 2 lines), on some - FFTW3 is installed under user account (next 2 lines). Under Windows it
# may be required to specify paths manually (last 2 lines). Relative (to location of this Makefile) paths should be
# immediately transformed into absolute ones using "$(abspath ...)". This two variables (FFTW3_INC_PATH and
# FFTW3_LIB_PATH) can also be defined in the enviroment or in the command line of make (see explanation above for
# OPTIONS).
#FFTW3_INC_PATH := $(FFTW_INC)
#FFTW3_LIB_PATH := $(FFTW_LIB)
#FFTW3_INC_PATH := $(FFTWINCLUDE)
#FFTW3_LIB_PATH := $(FFTWLIB)
#FFTW3_INC_PATH := $(HOME)/include
#FFTW3_LIB_PATH := $(HOME)/lib
#FFTW3_INC_PATH := "$(abspath ./../lib)"
#FFTW3_LIB_PATH := "$(abspath ./../lib)"

# --Fortran library path--
# If your environment does not specify search path for Fortran libraries, you may get errors during linking of ADDA.
# For instance, this may happen on macOS. Then uncomment the following line and modify the path if needed. 
# This variable can also be defined in the enviroment or in the command line of make (see explanation above for OPTIONS) 
#FORT_LIB_PATH := /usr/local/gfortran/lib

#=======================================================================================================================
# !!! End of control section. Everything below is not designed to be modified by user. However, advanced users may wish
# to modify some compilers flags below, especially when using 'other' compiler.

# Unconditional variables
#=======================================================================================================================

# C files are located in source folder (src/), other files may be added below
CSOURCE := ADDAmain.c CalculateE.c calculator.c chebyshev.c cmplx.c comm.c crosssec.c GenerateB.c interaction.c io.c \
           iterative.c linalg.c make_particle.c memory.c  mt19937ar.c param.c Romberg.c sinint.c somnec.c \
           timing.c vars.c igt_so.c
# Fortran files are located in src/fort folder, other files may be added below
FSOURCE := d07hre.f d09hre.f d113re.f d132re.f dadhre.f dchhre.f dcuhre.f dfshre.f dinhre.f drlhre.f dtrhre.f \
           propaesplibreintadda.f
F90SOURCE := bessel.f90
# C++ files are located in src/cpp folder, other files may be added below
CXXSOURCE :=

# All object files and dependencies are defined in common.mk after the source lists are finalized

# Path to search for source files from the child Makefiles (in child folders) Those are used for vpath directives in
# child Makefiles
PARENT    := ..
FFOLDER   := fort
CXXFOLDER := cpp

LDLIBS    += -lm
DEPFLAG   := -MD
# Fortran sources generate a lot of warnings, we do not plan to investigate them
FWARN     := -w

#=======================================================================================================================
# Conditional variables that depend on the values of optional flags.
#=======================================================================================================================
#
# Process OPTIONS
# CDEFS used below is conceptually similar to CPPFLAGS, but only for C compiler (since it is the core code). Adding them
# to CPPFLAGS instead may work, since Fortran and C++ sources are not expected to be affected, but we never tested it
# and some other auxiliary code may be added with this languages in the future.

# Produce warnings if any of OPTIONS are not present in VALID_OPTS list
$(foreach var,$(filter-out $(VALID_OPTS),$(OPTIONS)),\
              $(warning The option '$(var)' is not recognized. Please check the spelling.))

$(info --- Compilation options: ---)
ifneq ($(filter DEBUGFULL,$(OPTIONS)),)
  $(info Full debug mode)
  DBGLVL := 2
  CDEFS  += -DDEBUGFULL
  CSOURCE += debug.c
  ifneq ($(filter DEBUG,$(OPTIONS)),)
    $(warning DEBUG has no effect when DEBUGFULL is enabled)
  endif
else ifneq ($(filter DEBUG,$(OPTIONS)),)
  $(info Debug mode)
  DBGLVL := 1
  CDEFS  += -DDEBUG
else
  $(info Release mode)
  DBGLVL := 0
endif
ifneq ($(filter SPARSE,$(OPTIONS)),)
  $(info Sparse (non-FFT) mode)
  ifneq ($(filter FFT_TEMPERTON,$(OPTIONS)),)
    $(error SPARSE turns off all FFT-related code, so it is incompatible with FFT_TEMPERTON)
  endif
  ifneq ($(filter CLFFT_APPLE,$(OPTIONS)),)
    $(error SPARSE turns off all FFT-related code, so it is incompatible with CLFFT_APPLE)
  endif
  ifneq ($(filter PRECISE_TIMING,$(OPTIONS)),)
    $(error SPARSE is currently incompatible with PRECISE_TIMING)
  endif
  
  CDEFS += -DSPARSE
else
  CSOURCE += fft.c
  ifneq ($(filter FFT_TEMPERTON,$(OPTIONS)),)
    $(info Temperton FFT)
    CDEFS += -DFFT_TEMPERTON
    ifeq ($(filter NO_FORTRAN,$(OPTIONS)),)
      FSOURCE += cfft99D.f
    else
      $(error Temperton FFT (FFT_TEMPERTON) is implemented in Fortran, hence incompatible with NO_FORTRAN)
    endif
  else
    $(info FFTW3)
    LDLIBS += -lfftw3
    ifdef FFTW3_INC_PATH
      CFLAGS += -isystem $(FFTW3_INC_PATH)
    endif
    ifdef FFTW3_LIB_PATH
      LDFLAGS += -L$(FFTW3_LIB_PATH)
    endif
  endif
  ifneq ($(filter CLFFT_APPLE,$(OPTIONS)),)
    # Here only the info is printed, the main logic is in ocl/Makefile
    $(info Apple clFFT routines)
  endif
endif
ifneq ($(filter PRECISE_TIMING,$(OPTIONS)),)
  $(info Precise timing)
  CDEFS += -DPRECISE_TIMING
  CSOURCE += prec_time.c
endif
ifneq ($(filter NOT_USE_LOCK,$(OPTIONS)),)
  $(info No locks at all)
  CDEFS += -DNOT_USE_LOCK
  ifneq ($(filter ONLY_LOCKFILE,$(OPTIONS)),)
    $(warning ONLY_LOCKFILE has no effect when NOT_USE_LOCK is enabled)
  endif
else ifneq ($(filter ONLY_LOCKFILE,$(OPTIONS)),)
  $(info Only lock files (without system locks))
  CDEFS += -DONLY_LOCKFILE
endif
ifneq ($(filter NO_FORTRAN,$(OPTIONS)),)
  $(info Without Fortran sources)
  CDEFS += -DNO_FORTRAN
  FSOURCE :=
  F90SOURCE :=
else
  ifdef FORT_LIB_PATH
    LDFLAGS += -L$(FORT_LIB_PATH)
  endif
endif
ifneq ($(filter NO_CPP,$(OPTIONS)),)
  $(info Without C++ sources)
  CDEFS += -DNO_CPP
  CXXSOURCE :=
endif
ifneq ($(filter OVERRIDE_STDC_TEST,$(OPTIONS)),)
  $(info Overriding test for C99 conformance)
  CDEFS += -DOVERRIDE_STDC_TEST
endif
ifneq ($(filter USE_SSE3,$(OPTIONS)),)
  CDEFS += -DUSE_SSE3
  CFLAGS += -msse3
  $(info Using SSE3 optimizations)
endif
ifneq ($(filter OCL_READ_SOURCE_RUNTIME,$(OPTIONS)),)
  # Here only the info is printed, the main logic is in ocl/Makefile
  $(info Read CL sources at runtime)
endif
ifneq ($(filter OCL_BLAS,$(OPTIONS)),)
  # Here only the info is printed, the main logic is in ocl/Makefile
  $(info Using clBLAS)
endif
ifneq ($(filter NO_GITHASH,$(OPTIONS)),)
  CDEFS += -DNO_GITHASH
  $(info Skipping git hash)
else
  # Get githash if possible
  HASH=$(shell sh updgithash.sh)
  ifneq ($(HASH),)
    $(info Git hash $(HASH))
  endif
endif
ifneq ($(filter HOMEBREW,$(OPTIONS)),)
  # Explicit paths for dependencies installed with Homebrew
  CFLAGS   += -isystem $(HOMEBREW_PREFIX)/include
  LDFLAGS  += -L$(HOMEBREW_PREFIX)/lib
endif
# Process EXTRA_FLAGS
ifneq ($(strip $(EXTRA_FLAGS)),)
  $(info Extra compiler options: '$(EXTRA_FLAGS)')
  CFLAGS   += $(EXTRA_FLAGS)
  FFLAGS   += $(EXTRA_FLAGS)
  CXXFLAGS += $(EXTRA_FLAGS)
  LDFLAGS  += $(EXTRA_FLAGS)
endif

# By default Fortran anc C++ optimization options are the same as C, but specific options can be used for some compilers
# below. This definition creates a permanent link, so further changes to COPT affect FOPT and CXXOPT as well.
FOPT   = $(COPT)
CXXOPT = $(COPT)
# This is for additional libraries that may be needed when using C linker on Fortran or C++ sources (using Fortran or
# C++ linker may also cause some problems, i.e. for MPI mode). Particular values are assigned for each compiler below.
FLIBS   +=
CXXLIBS +=
# Debugging flag is assumed the same for all compilers
DBGFLAG := -g
# Select the supplied default only when the variable came from GNU Make itself or is undefined
compiler_default = $(if $(filter default undefined,$(origin $(1))),$(2),$($(1)))
# Compiler-specific options
ifeq ($(COMPILER),gnu)
  CC  := $(call compiler_default,CC,gcc)
  # produces version string in format like 80203
  GCC_VERSION := $(shell $(CC) -dumpfullversion -dumpversion | sed -e 's/\.\([0-9][0-9]\)/\1/g' \
    -e 's/\.\([0-9]\)/0\1/g' -e 's/^[0-9]\{3,4\}$$/&00/')
  CSTD    := -std=c99
  # in version 4.8 gcc introduced convenient flag for optimizations that do not interfere with debugging
  ifeq "$(shell expr $(GCC_VERSION) \>= 40800)" "1"
    COPT1 := -Og
  else
    COPT1 := -O1
  endif
  COPT2   := -Ofast
  CWARN   := -Wall -Wextra -Wcast-qual -Wpointer-arith -Wwrite-strings -Wstrict-prototypes -Wformat=2 -Wnested-externs \
             -Wstrict-aliasing=1 -Wshadow -Wcast-align -Wcomment -Wno-overlength-strings -Wno-format-nonliteral
  # the following may be used to catch doublecomplex -> double implicit conversions (discarding imaginary parts),
  # but produces too many false positives. You can invoke it as 'make OPTIONS=DEBUG | grep imaginary'
  #CWARN += -Wconversion -Wno-sign-conversion -Wno-float-conversion
  # gcc versions prior to 4.7.2 are affected by bug http://gcc.gnu.org/bugzilla/show_bug.cgi?id=7263 , which causes
  # -pedantic flag to generates warnings on every occurence of I (complex i)
  ifeq "$(shell expr $(GCC_VERSION) \>= 40702)" "1"
    CWARN += -pedantic
  endif

  # On Windows (with MinGW) there is certain motivation to link Fortran libraries statically, since otherwise three
  # DLLs (total size about 1.5MB) need to be distributed together with executables. Static linking increases the size
  # of ADDA by about 0.4MB, but we distribute at least 5 executables (not counting misc/). Moreover, complete static
  # linking is inconvenient since FFTW3 static libraries are not easily available for Windows (need to be recompiled
  # manually). Selective static linking can be achived by surrounding '-l...' flags in '-Wl,-Bstatic' ...
  # '-Wl,-Bdynamic', but we do not do it here.
  #
  # Use gfortran if available (GCC 4 and later), otherwise try g77
  ifeq ($(shell which gfortran > /dev/null 2>&1 && echo 0),0)
    FC    := $(call compiler_default,FC,gfortran)
    FLIBS += -lgfortran
  else
    # This is not expected to work for f90 sources but we keep it for now
    $(warning Cannot locate gfortran - trying to continue with g77. If any issues arise, install gfortran)
    FC    := $(call compiler_default,FC,g77)
    FLIBS += -lg2c
  endif

  CXX     := $(call compiler_default,CXX,g++)
  CXXLIBS := -lstdc++
  # for now we do not want to investigate C++ warnings (since these sources are planned to be replaced by more advanced
  # routines), so we consider the following combination thorough enough
  CXXWARN := -Wall -Wextra
else ifeq ($(COMPILER),intel)
  CC    := $(call compiler_default,CC,icc)
  CSTD  := -std=c99
  COPT1 := -O1
  COPT2 := -Ofast
  # remove 2259 to diagnose silent conversion between doublecomplex and double, but it will cause false positives
  CWARN := -Wcheck -w3 -diag-disable 1418,1419,1572,2259,2282,11074,11076
  FC    := $(call compiler_default,FC,ifort)
  #FLIBS := -lifcore
  CXX   := $(call compiler_default,CXX,icpc)
  #CXXLIBS += -lstdc++
  CXXWARN := -Wcheck -w3 -diag-disable 279,1418,1419,11074,11076
else ifeq ($(COMPILER),intelX)
  CC    := $(call compiler_default,CC,icx)
  CSTD  := -std=c99
  COPT1 := -O1
  COPT2 := -Ofast
  CWARN := -Wall -Wno-implicit-const-int-float-conversion -Wno-misleading-indentation
  FC    := $(call compiler_default,FC,ifx)
  CXX   := $(call compiler_default,CXX,icpx)
  CXXWARN := -Wall
  # it seems that icpx relies on gcc stdc++ library anyway, but icc not always adds it during linking
  CXXLIBS += -lstdc++
else ifeq ($(COMPILER),other)
# add here definitions corresponding to 'other' compiler, if you want to use it.
else
  $(error Unknown compiler set '$(COMPILER)')
endif
$(info Compiler set '$(COMPILER)')

# if 'release' turn off warnings
ifeq ($(DBGLVL),0)
# the following two options (-w) are assumed universal across all compilers
  CWARN   := -w
  CXXWARN := -w
  LDFLAGS += -w
  COPT    := $(COPT2)
  DBGFLAG :=
else ifeq ($(DBGLVL),1)
  COPT := $(COPT1)
else ifeq ($(DBGLVL),2)
  COPT   :=
  FOPT   :=
  CXXOPT :=
endif
# Finalize option flags; these aggregates are used as a whole furher on
# LDFLAGS is finalized in common.mk
CFLAGS   += $(COPT) $(CWARN) $(DBGFLAG) $(CSTD) $(CDEFS)
FFLAGS   += $(FOPT) $(FWARN) $(DBGFLAG)
CXXFLAGS += $(CXXOPT) $(CXXWARN) $(DBGFLAG)

$(info ----------------------------)

#=======================================================================================================================
#end of check for targets implying compilation
endif
# Main action part
#=======================================================================================================================

.EXPORT_ALL_VARIABLES:
.PHONY: seq mpi ocl all cleanfull clean cleanruns cleanseq cleanmpi cleanocl cleanrunsseq cleanrunsmpi cleanrunsocl

all: seq mpi ocl

seq:
	@echo "Compiling sequential version of ADDA"
	$(MAKE) -C $(SEQ)

mpi:
	@echo "Compiling MPI version of ADDA"
	$(MAKE) -C $(MPI)

ocl:
	@echo "Compiling OpenCL version of ADDA"
	$(MAKE) -C $(OCL)

cleanfull: clean cleanruns

clean: cleanseq cleanmpi cleanocl

cleanruns: cleanrunsseq cleanrunsmpi cleanrunsocl

# 'clean' commands are executed here to keep them simple. Child Makefiles are used only for compilation and thus contain
# quite heavy processing.
cleanseq:
	@echo "Removing sequential compiled files"
	cd $(SEQ) && rm -f *.o *.d $(OPTSFILES) $(PROGSEQ) $(PROGSEQ).exe

cleanmpi:
	@echo "Removing MPI compiled files"
	cd $(MPI) && rm -f *.o *.d $(OPTSFILES) $(PROGMPI) $(PROGMPI).exe

cleanocl:
	@echo "Removing OpenCL compiled files"
	cd $(OCL) && rm -f *.o *.d $(OPTSFILES) $(PROGOCL) $(PROGOCL).exe *.clstr
	
cleanrunsseq: 
	@echo "Removing output of sequential version of ADDA"
	cd $(SEQ) && rm -f -r ExpCount run???_* test???_*

cleanrunsmpi: 
	@echo "Removing output of MPI version of ADDA"
	cd $(MPI) && rm -f -r ExpCount run???_* test???_*
	
cleanrunsocl: 
	@echo "Removing output of OpenCL version of ADDA"
	cd $(OCL) && rm -f -r ExpCount run???_* test???_*
