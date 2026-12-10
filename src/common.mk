# Common part of makefiles for different versions of ADDA
# All options are defined in the main and version-specific Makefiles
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

# !!! This file do not have any options designed to be changed by ADDA user
# Dependencies are generated during the compilation as proposed in http://make.paulandlesley.org/autodep.html

# define objects and dependencies
COBJECTS   := $(CSOURCE:.c=.o)
CDEPEND    := $(CSOURCE:.c=.d)
FOBJECTS   := $(FSOURCE:.f=.o)
F90OBJECTS := $(F90SOURCE:.f90=.o)
CXXOBJECTS := $(CXXSOURCE:.cpp=.o)

# if Fortran sources are used, Fortran libraries are added
ifneq ($(strip $(FSOURCE)),)
  LDLIBS += $(FLIBS)
endif
# if C++ sources are used, C++ libraries are added
ifneq ($(strip $(CXXSOURCE)),)
  LDLIBS += $(CXXLIBS)
endif
# finalize LDFLAGS, the rest was done in the main Makefile
LDFLAGS  += $(LDLIBS)

# We use variables MYCC, MYFC, and MYCXX to enable compiler selection depending on compilation modes.
# The construction is general, but so far it is used only for MPI version, where MPICC is sometimes used instead of CC.

# The following are used to track whether recompilation of corresponding parts is required
LDCMD  := $(MYCC) $(LDFLAGS)
CCMD   := $(MYCC) $(CFLAGS)
FCMD   := $(MYFC) $(FFLAGS)
CXXCMD := $(MYCXX) $(CXXFLAGS)

READ_FILE = $(shell if [ -f $(1) ]; then cat $(1); fi)

ifneq ($(call READ_FILE,$(LDOPTSFILE)),$(LDCMD))
  $(shell rm -f $(LDOPTSFILE))
endif
ifneq ($(call READ_FILE,$(COPTSFILE)),$(CCMD))
  $(shell rm -f $(COPTSFILE))
endif
ifneq ($(call READ_FILE,$(FOPTSFILE)),$(FCMD))
  $(shell rm -f $(FOPTSFILE))
endif
ifneq ($(call READ_FILE,$(CXXOPTSFILE)),$(CXXCMD))
  $(shell rm -f $(CXXOPTSFILE))
endif

vpath %.c $(PARENT)
vpath %.cpp $(PARENT)/$(CXXFOLDER)
vpath %.h $(PARENT)
vpath %.f $(PARENT)/$(FFOLDER)
vpath %.f90 $(PARENT)/$(FFOLDER)

#=======================================================================================================================
# Main action part
#=======================================================================================================================

.DELETE_ON_ERROR:

# C linker is used, while Fortran and C++ is handled by addition of libraries for linking
$(PROG): $(COBJECTS) $(FOBJECTS) $(F90OBJECTS) $(CXXOBJECTS) $(LDOPTSFILE)
	@echo "Building $@"
	$(MYCC) -o $@ $(COBJECTS) $(FOBJECTS) $(F90OBJECTS) $(CXXOBJECTS) $(LDFLAGS)

$(COBJECTS): %.o: %.c $(COPTSFILE)
	$(MYCC) -c $(CPPFLAGS) $(CFLAGS) $(DEPFLAG) $<

# Dependencies are only generated for C and C++ sources; we assume that each Fortran file is completely independent or
# all of the files from dependent set are compiled at once.
$(FOBJECTS): %.o: %.f $(FOPTSFILE)
	$(MYFC) -c $(CPPFLAGS) $(FFLAGS) $<
	
$(F90OBJECTS): %.o: %.f90 $(FOPTSFILE)
	$(MYFC) -c $(CPPFLAGS) $(FFLAGS) $<

$(CXXOBJECTS): %.o: %.cpp $(CXXOPTSFILE)
	$(MYCXX) -c $(CPPFLAGS) $(CXXFLAGS) $(DEPFLAG) $<

# Special rule for generation of stringified CL source. Used only for ocl. All relevant variables are defined in
# ocl/Makefile
$(addprefix $(CLSPREFIX),$(CLSTRING)): $(CLSPREFIX)%.clstr:%.cl
	$(CLSCOMMAND) $< > $@

$(LDOPTSFILE):
	@echo Linking needs to be redone
	echo -n "$(subst ",\",$(LDCMD))" > $@

$(COPTSFILE):
	@echo C sources need to be recompiled
	echo -n "$(subst ",\",$(CCMD))" > $@

$(FOPTSFILE):
	@echo Fortran sources need to be recompiled
	echo -n "$(subst ",\",$(FCMD))" > $@

$(CXXOPTSFILE):
	@echo C++ sources need to be recompiled
	echo -n "$(subst ",\",$(CXXCMD))" > $@

-include $(CDEPEND)
