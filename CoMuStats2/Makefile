# Makefile for CoMuStats
#
#   make                          # libsequence installed in $(HOME)/local
#   make LIBSEQ=/usr/local        # or somewhere else
#   make static                   # a static binary that runs on other Linux machines
#
# CoMuStats needs libsequence 1.8.x (not 1.9 or later): see install_libsequence.sh

LIBSEQ   ?= $(HOME)/local
CXX      ?= g++
CXXFLAGS ?= -std=c++11 -O2 -Wall
INCLUDE   = -I$(LIBSEQ)/include
LIBS      = -L$(LIBSEQ)/lib -lsequence -lz

CoMuStats: comustats.cc
	$(CXX) $(CXXFLAGS) $(INCLUDE) -o $@ $< $(LIBS) -Wl,-rpath,$(LIBSEQ)/lib

static: comustats.cc
	$(CXX) $(CXXFLAGS) $(INCLUDE) -o CoMuStats $< $(LIBS) -static

clean:
	rm -f CoMuStats

.PHONY: static clean
