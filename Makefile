# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

CC      ?= gcc
CFLAGS  ?= -O3 -Wall -Wextra -std=c11 -fPIC -fvisibility=hidden
# A fused multiply-add would round differently from LAMMPS
override CFLAGS += -ffp-contract=off
ifeq ($(NATIVE),1)
	override CFLAGS += -march=native
endif

PYTHON       ?= python3
PROFILE_SIZE ?= 1gb
PROFILE_LIB  ?= trajet-1
PROFILE_DUMP := benchmark/data/melt_$(PROFILE_SIZE).lammpstrj
PROFILE_DIR  := benchmark/profile
PROFILE_OUT  := /tmp/trajet_profile.npy

UNAME   := $(shell uname)

ifeq ($(UNAME),Darwin)
	LIB     := trajet/_trajet.dylib
	LDFLAGS := -dynamiclib -pthread
else ifneq ($(filter MINGW% MSYS% CYGWIN%,$(UNAME)),)
	LIB     := trajet/_trajet.dll
	LDFLAGS := -shared
else
	LIB     := trajet/_trajet.so
	LDFLAGS := -shared -pthread
endif

all: $(LIB)

$(LIB): src/trajet.c src/trajet.h src/parse.h src/platform.h src/pow5.h src/scan.h
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ src/trajet.c

# This CPU only; make -B goes back to portable
native:
	$(MAKE) -B NATIVE=1 $(LIB)

# Needs pip install build
dist:
	$(PYTHON) -m build

# scripts/check.sh builds and runs these, and the tests
tests/fuzz_parse: tests/fuzz_parse.c src/parse.h src/pow5.h
	$(CC) $(CFLAGS) -D_GNU_SOURCE -o $@ tests/fuzz_parse.c -lm

tests/fuzz_scan: tests/fuzz_scan.c src/scan.h
	$(CC) $(CFLAGS) -o $@ tests/fuzz_scan.c

benchmark: $(LIB)
	$(PYTHON) benchmark/benchmark.py

profile:
	@mkdir -p $(PROFILE_DIR)
	$(CC) $(CFLAGS) -g -fno-omit-frame-pointer $(LDFLAGS) -o $(LIB) src/trajet.c
	perf record -g -o $(PROFILE_DIR)/perf.data -- \
		$(PYTHON) benchmark/benchmark.py --worker $(PROFILE_LIB) $(PROFILE_DUMP) $(PROFILE_OUT)
	perf report -i $(PROFILE_DIR)/perf.data --no-children -g none --stdio --percent-limit 0.5 \
		> $(PROFILE_DIR)/profile.txt
	rm -f $(PROFILE_OUT)
	$(MAKE) -B $(LIB)
	cat $(PROFILE_DIR)/profile.txt
	@echo "wrote $(PROFILE_DIR)/profile.txt"

clean:
	rm -f trajet/_trajet.so trajet/_trajet.dylib trajet/_trajet.dll
	rm -f tests/fuzz_parse tests/fuzz_scan
	rm -rf build dist *.egg-info

.PHONY: all native dist benchmark profile clean
