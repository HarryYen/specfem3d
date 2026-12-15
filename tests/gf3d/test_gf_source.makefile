# includes default Makefile from previous configuration
include Makefile

# test target
default: test_gf_source

## compilation directories
O := ./obj

# Kernel objects only -- no HDF5 archive exists after
# 0.configure.default_make.sh.
#
# get_cmt.spec.o and get_force.spec.o are the point of this test: it
# compares the values route in gf_source against the solver's own readers,
# so both have to be here, with what they need: julian_day()
# (calendar.spec.o), the specfem_par module data get_cmt.f90's
# get_solutions_stf references (specfem3D_par.spec_module.o), and the
# read_external_stf() stub (gf_mpi_stubs.gf3d.o). They build through the
# pattern rules that `include Makefile` brings in (src/specfem3D/rules.mk);
# none uses MPI or HDF5. The list is $(gf3d_KERNEL_SOLVER_OBJECTS) of
# src/gf3d/rules.mk.
#
# gf_shared_params.gf3d.o installs the globals both readers depend on;
# gf_moment.gf3d.o maps the moment tensor to the mesh frame.
OBJECTS = \
	$O/gf_par.gf3d.o \
	$O/gf_shared_params.gf3d.o \
	$O/gf_source.gf3d.o \
	$O/gf_strain.gf3d.o \
	$O/gf_moment.gf3d.o \
	$O/gf_mpi_stubs.gf3d.o \
	$O/shared_par.shared_module.o \
	$(gf3d_KERNEL_SOLVER_OBJECTS) \
	$(EMPTY_MACRO)

# Serial link: ${FCCOMPILE_CHECK}, no $(MPILIBS), no $(LDFLAGS).
test_gf_source: $(OBJECTS)
	${FCCOMPILE_CHECK} ${FCFLAGS_f90} -o ./bin/test_gf_source \
		gf_manufactured.f90 test_gf_source.f90 -I./obj $(OBJECTS)
