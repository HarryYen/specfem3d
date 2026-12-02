# includes default Makefile from previous configuration
include Makefile

# test target
default: test_gf_morton

## compilation directories
O := ./obj

OBJECTS = \
	$(EMPTY_MACRO)

# The test contains local copies of the Morton routines of
# src/specfem3D/green_function_morton.F90 (which has specfem module
# dependencies).
test_gf_morton:
	${FCCOMPILE_CHECK} ${FCFLAGS_f90} -o ./bin/test_gf_morton test_gf_morton.f90 $(LDFLAGS)
