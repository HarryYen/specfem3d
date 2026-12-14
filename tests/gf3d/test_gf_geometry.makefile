# includes default Makefile from previous configuration
include Makefile

# test target
default: test_gf_geometry

## compilation directories
O := ./obj

# Kernel objects only -- no HDF5 archive exists after
# 0.configure.default_make.sh. utm_geo.shared.o is what gf_source_xy calls
# and also the oracle of section 1; gf_shared_params.gf3d.o installs the
# projection settings it reads.
OBJECTS = \
	$O/gf_par.gf3d.o \
	$O/gf_shared_params.gf3d.o \
	$O/gf_shape3D.gf3d.o \
	$O/gf_interp.gf3d.o \
	$O/gf_geometry.gf3d.o \
	$O/gf_geo_chain.gf3d.o \
	$O/gll_library.shared.o \
	$O/lagrange_poly.shared.o \
	$O/hex_nodes.shared.o \
	$O/utm_geo.shared.o \
	$O/shared_par.shared_module.o \
	$(EMPTY_MACRO)

# Serial link: ${FCCOMPILE_CHECK}, no $(MPILIBS), no $(LDFLAGS).
test_gf_geometry: $(OBJECTS)
	${FCCOMPILE_CHECK} ${FCFLAGS_f90} -o ./bin/test_gf_geometry \
		gf_manufactured.f90 test_gf_geometry.f90 -I./obj $(OBJECTS)
