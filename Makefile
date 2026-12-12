# makefile for OpTool
#

# The compiler and linker
FC	  = gfortran
LINKER	  = gfortran
FLAG_COMP = -DUSE_GFORTRAN

ifeq ($(ifort),true)
  FC	  = ifort
  LINKER  = ifort
  FLAG_COMP = -DUSE_IFORT
endif

# Multicore support
ifeq ($(multi),true)
    ifeq ($(ifort),true)
	MULTICORE = -qopenmp -fp-model strict
    else
	MULTICORE = -fopenmp
    endif
    FLAG_MULTI = -DUSE_MULTI
endif

# Debugging flags, including array checks
ifeq ($(debug),true)
  ifeq ($(ifort),true)
    DEBUGGING = -check all -traceback -check bounds -O0 -g -check -fpe1
  else	
    DEBUGGING = -Wall -Wextra -fcheck=all -fbacktrace -O0 -ffpe-trap=invalid,zero,overflow -finit-real=snan -finit-integer=-9999999
  endif
endif

ifeq ($(oldio),true)
  FLAG_IO = -DNO_F2003
endif

# Platform specific compilation options
ifeq ($(ifort),true)
  FLAG_ALL      = -O3 -g -extend-source -zero -prec-div $(DEBUGGING) $(MULTICORE)
  FLAG_LINUX    = -xHOST -fpp
  FLAG_OTHER    = -xHOST -fpp
  FLAG_MAC      = -xHOST -opt-prefetch -static-intel -fpp
else
  FLAG_ALL      = -O3 -g -fdefault-double-8 -fdefault-real-8 $(DEBUGGING) $(MULTICORE)
  FLAG_LINUX    = -cpp
  FLAG_OTHER    = -cpp
  FLAG_MAC      = -m64 -cpp
endif

# Combine the flags
# First some defaults for operating systems I know little about
# including WINDOWS.
FFLAGS  = $(FLAG_ALL) $(FLAG_OTHER) $(FLAG_IO) $(FLAG_MULTI) $(FLAG_COMP)
LDFLAGS = $(FLAG_ALL) $(FLAG_OTHER) $(FLAG_IO) $(FLAG_MULTI) $(FLAG_COMP)
# Now the well-tested settings for Linux and Mac
ifeq ($(shell uname),Linux)
  FFLAGS  = $(FLAG_ALL) $(FLAG_LINUX) $(FLAG_IO) $(FLAG_MULTI) $(FLAG_COMP)
  LDFLAGS = $(FLAG_ALL) $(FLAG_LINUX) $(FLAG_IO) $(FLAG_MULTI) $(FLAG_COMP)
endif
ifeq ($(shell uname),Darwin)
  FFLAGS  = $(FLAG_ALL) $(FLAG_MAC) $(FLAG_IO) $(FLAG_MULTI) $(FLAG_COMP)
  LDFLAGS = $(FLAG_ALL) $(FLAG_MAC) $(FLAG_IO) $(FLAG_MULTI) $(FLAG_COMP)
endif

# The T-matrix code (and the LAPACK routines it uses) keeps its data in
# COMMON blocks and in large local arrays, so it is not thread-safe.
# We compile it without OpenMP, which keeps these arrays off the stack,
# and optool calls it only inside a critical region.  The debugging
# flags are left out as well, and warnings are turned off: this is
# well-tested code in an old dialect, which we do not want to change.
FFLAGS_TMATRIX = $(filter-out $(MULTICORE) $(DEBUGGING),$(LDFLAGS)) -w

# Object files to link
OBJS	= optool.o optool_guts.o optool_manual.o optool_refind.o optool_fractal.o optool_geofractal.o optool_spheroid.o \
	  optool_tmatrix.o optool_lapack.o

# Program name and install location

# Operating system judgment
ifeq ($(OS),Windows_NT)
  EXE_EXT = .exe
else
  EXE_EXT =
endif

PROGRAM       = optool$(EXE_EXT)
bindir	      = ${HOME}/bin

# make actions 
all:		$(PROGRAM)
install:	$(PROGRAM)
		cp optool$(EXE_EXT) optool2tex optool-complete $(bindir)

full:;		make multi=true
multi:;		make multi=true
it:;		make clean
		make multi=true
		make clean1
it2:;		make clean
		make full
		make clean1
cleanoutput:;   rm -rf dustkap*.dat dustkap*.inp optool_mix.lnk optool_sd.dat optool_lam.dat optool_tmp_output_dir_*
cleanlatex:;	rm -rf *.tex *.aux *.log *.dvi *.blg *.bbl auto optool.pdf
cleanpython:;	rm -rf optool.dSYM tmp.py __pycache__
cclean:;	rm -f $(OBJS) $(PROGRAM)
clean:;		make clean1
		rm -rf $(PROGRAM) optool.egg-info
clean1:;	rm -f $(OBJS) *.mod *.i *.html
		make cleanoutput cleanlatex cleanpython
		rm -rf *~ \#*  selftest_optool

manual:;        /Applications/Emacs.app/Contents/MacOS/Emacs UserGuide.org \
		     --batch -f org-ascii-export-to-ascii --kill
		maint/bake_manual.pl > optool_manual.f90
		rm UserGuide.txt
pdf:;		/Applications/Emacs.app/Contents/MacOS/Emacs -l maint/bake_manual.el \
		     UserGuide.org --batch -f org-latex-export-to-pdf --kill
ingest:;	echo Compiling in datasets in lnk_data...
		./maint/ingestlnk.pl lnk_data/*.lnk > optool_refind.f90

release:;	make clean
		make pdf
		make manual
		make ingest
		make clean
		git add *
		git commit -m "Release $(version)"
		git tag release_$(version)
		git push
		git push origin release_$(version)

.SUFFIXES : .o .f .f90

.f.o:
	$(FC) $(LDFLAGS) -c $<

.f90.o:
	$(FC) $(LDFLAGS) -c $<

optool_tmatrix.o: optool_tmatrix.f optool_tmatrix.par
	$(FC) $(FFLAGS_TMATRIX) -c $<

optool_lapack.o: optool_lapack.f
	$(FC) $(FFLAGS_TMATRIX) -c $<

optool_spheroid.o: optool_spheroid.f90 optool_tmatrix.par

$(PROGRAM):     $(OBJS)
		$(LINKER) $(LDFLAGS) $(OBJS) $(LIBS) -o $(PROGRAM)


