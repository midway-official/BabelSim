# Standalone project: needs only public headers, libbabelsim.a and runtime libraries.
CXX := g++
MPI_CXX ?= mpic++
BABELSIM_SDK ?= sdk
PETSC_DIR ?= ../../petsc
PARTITION_LIBS ?=

# The SDK example carries the same host-tool wrapper as the main tree.  This
# keeps an inherited Xilinx/Vitis runtime out of compiler and linker recipes.
SDK_PROJECT_DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
ifneq ($(wildcard $(SDK_PROJECT_DIR)/babelsim-env),)
SHELL := $(SDK_PROJECT_DIR)/babelsim-env
endif

PETSC_LIBS = $(shell PKG_CONFIG_PATH="$(abspath $(PETSC_DIR))/lib/pkgconfig" pkg-config --libs PETSc)
SYSTEM_CXX_RUNTIME := $(realpath $(shell $(MPI_CXX) -print-file-name=libstdc++.so.6 2>/dev/null))
SYSTEM_CXX_LIBDIR := $(patsubst %/,%,$(dir $(SYSTEM_CXX_RUNTIME)))
CXXFLAGS := -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror
OBJECTS := external_heat.o external_main.o

.DEFAULT_GOAL := custom-heat
.PHONY: clean
custom-heat: $(OBJECTS) $(BABELSIM_SDK)/lib/libbabelsim.a
	$(MPI_CXX) $(OBJECTS) $(BABELSIM_SDK)/lib/libbabelsim.a $(PETSC_LIBS) \
		-Wl,-rpath,$(abspath $(PETSC_DIR))/lib \
		-Wl,--disable-new-dtags,-rpath,$(SYSTEM_CXX_LIBDIR) \
		$(PARTITION_LIBS) -o $@

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -I$(BABELSIM_SDK)/include -MMD -MP -c $< -o $@

clean:
	$(RM) $(OBJECTS) $(OBJECTS:.o=.d) custom-heat

-include $(OBJECTS:.o=.d)
