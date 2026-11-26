# Builds mosekopt.mex against the MOSEK C library.
# MOSEK is located from $MOSEK_PLATFORM (the .../tools/platform/<platform> directory of a MOSEK
# installation), else from $MOSEK_HOME, else from the newest ~/mosek/<version>.
MKOCTFILE ?= mkoctfile
AWK ?= awk

MOSEK_PLATFORM ?= $(shell \
  for root in "$$MOSEK_HOME" "$$HOME/mosek"; do \
    [ -n "$$root" ] || continue; \
    d=$$(ls -d "$$root"/tools/platform/* "$$root"/*/tools/platform/* 2>/dev/null | sort -V | tail -1); \
    [ -n "$$d" ] && { echo "$$d"; break; }; \
  done)

ifeq ($(strip $(MOSEK_PLATFORM)),)
$(error MOSEK not found. Set MOSEK_PLATFORM=/path/to/mosek/<ver>/tools/platform/<platform>)
endif

all: mosekopt.mex

symbcon.h: gen_symbcon.awk $(MOSEK_PLATFORM)/h/mosek.h
	$(AWK) -f gen_symbcon.awk "$(MOSEK_PLATFORM)/h/mosek.h" > symbcon.h

mosekopt.mex: mosekopt.c symbcon.h
	$(MKOCTFILE) --mex -O2 -I. -I"$(MOSEK_PLATFORM)/h" mosekopt.c -o mosekopt.mex \
	  -L"$(MOSEK_PLATFORM)/bin" -lmosek64 -Wl,-rpath,"$(MOSEK_PLATFORM)/bin"

clean:
	$(RM) mosekopt.mex mosekopt.o symbcon.h

.PHONY: all clean
