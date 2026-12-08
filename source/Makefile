# This file is part of CALENDF2010 distribution on GitHub
#
# Mac ARM64 M3 Sonoma OsX 14.7.8 & Mac Intel i5 Ventura OsX 13.7.8
# GFortran 13.4.0 or & Flang 21 or Ifort 2021.7.1 or nagfor 7.2
# Xquartz 2.8.5
# 
# Prerequisites
#
# Xquartz https://www.xquartz.org
# MacPorts https://www.macports.org
# Gcc & Gfortran or Clang & Flang or OneApi Icc & Ifort
#
# comment, uncomment the FC and FFLAGS lines to suits your local environment
#
CWD = $(shell pwd)
PREFIX ?= $(CWD)/..
#
#FC = ifort
#FFLAGS = -O0 -align all -Wl,-stack_size,0x80000000 -diag-disable=remark
#
FC = gfortran
FFLAGS = -O0 
#
#FC = nagfor
#FFLAGS = -O0
#
#FC = flang-mp-21
#FFLAGS = -O0
#
fsub := $(shell echo *.f)

obj= $(fsub:.f=.o) 

BINDIR = $(PREFIX)/bin

.PHONY: all xcalendf install clean

all: $(BINDIR)/xcalendf clean

# link the executable directly into $(BINDIR) (default CALENDF2010/bin)
$(BINDIR)/xcalendf: $(obj)
	mkdir -p $(BINDIR)
	$(FC) $(FFLAGS) -o $@ $(obj)

xcalendf install: $(BINDIR)/xcalendf

clean:
	rm -f *.o *.mod
#
