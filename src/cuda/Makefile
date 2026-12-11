# Makefile for cuda version of ADDA
# Most options are defined in Makefile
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
# !!! Start of control section. Flags and options here can be modified by user to choose particular options for
# compilation. All variables can also be overridden from the command line or environment (e.g. 'make cuda CUDA_ARCH=...').
#=======================================================================================================================

# Path to CUDA Toolkit installation (auto-detected from nvcc in PATH or /usr/local/cuda if not specified)
ifndef CUDA_PATH
  NVCC_BIN := $(shell which nvcc 2>/dev/null)
  ifneq ($(NVCC_BIN),)
    CUDA_PATH := $(abspath $(dir $(NVCC_BIN))/..)
  else
    CUDA_PATH := /usr/local/cuda
  endif
endif

# CUDA compiler
NVCC ?= $(CUDA_PATH)/bin/nvcc

# Target GPU architecture flags for nvcc. If not specified by user, detect installed GPU via nvidia-smi when available
# and compile native SASS + PTX; otherwise let nvcc use its default target architecture.
ifndef CUDA_ARCH
  DETECTED_CC := $(shell nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -n 1 | tr -d '.')
  ifneq ($(DETECTED_CC),)
    CUDA_ARCH := -gencode arch=compute_$(DETECTED_CC),code=sm_$(DETECTED_CC) \
                 -gencode arch=compute_$(DETECTED_CC),code=compute_$(DETECTED_CC)
  else
    CUDA_ARCH := -Wno-deprecated-gpu-targets
  endif
endif

ifneq ($(filter SPARSE,$(OPTIONS)),)
  $(error CUDA version of sparse mode is not yet available)
endif
ifneq ($(filter NO_CPP,$(OPTIONS)),)
  $(error CUDA version relies on CUDA C++ compiler (nvcc), hence is incompatible with NO_CPP)
endif

#=======================================================================================================================
# !!! End of control section. Everything below is not designed to be modified by user
#=======================================================================================================================

CFLAGS   += -DADDA_CUDA
CUOPT    := $(if $(filter 0,$(DBGLVL)),-O3,$(if $(filter 1,$(DBGLVL)),-O1,-O0))
CUWARN   := $(if $(filter 0,$(DBGLVL)),-w,-Xcompiler -Wall,-Wextra)
CUFLAGS  += $(CUOPT) $(CUWARN) $(DBGFLAG) $(CUDA_ARCH) -ccbin $(CCPP) -DADDA_CUDA $(CDEFS)

ifneq ($(wildcard $(CUDA_PATH)/lib64),)
  LDFLAGS += -L$(CUDA_PATH)/lib64
else ifneq ($(wildcard $(CUDA_PATH)/lib),)
  LDFLAGS += -L$(CUDA_PATH)/lib
endif

LDLIBS  += -lcufft -lcublas -lcudart $(CPPLIBS)

# Replace CPU linalg.c with GPU-aware cudalinalg.c, and add cudacore.c, cudamatvec.c, and cudakernels.cu
CSOURCE  := $(filter-out linalg.c,$(CSOURCE)) cudacore.c cudamatvec.c cudalinalg.c
CUSOURCE := cudakernels.cu

PROG   := $(PROGCUDA)
MYCC   := $(CC)
MYCF   := $(CF)
MYCCPP := $(CCPP)
MYNVCC := $(NVCC)

include $(COMMONMK)
