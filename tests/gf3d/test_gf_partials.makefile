# includes default Makefile from previous configuration
include Makefile

# test target
default: test_gf_partials

## compilation directories
O := ./obj

# Kernel objects only -- no HDF5 archive exists after
# 0.configure.default_make.sh, which is the point of keeping
# gf3d_KERNEL_OBJECTS separate in src/gf3d/rules.mk. Stage 8's sections
# drive the geometry, the source position Jacobian and the strain kernels
# directly, so those kernels and the shared routines behind them are linked
# as well: utm_geo for the projection, gf_shared_params to install it.
OBJECTS = \
	$O/gf_par.gf3d.o \
	$O/gf_shared_params.gf3d.o \
	$O/gf_shape3D.gf3d.o \
	$O/gf_geometry.gf3d.o \
	$O/gf_geo_chain.gf3d.o \
	$O/gf_interp.gf3d.o \
	$O/gf_strain.gf3d.o \
	$O/gf_moment.gf3d.o \
	$O/gf_stf.gf3d.o \
	$O/gf_partials.gf3d.o \
	$O/gf_weights.gf3d.o \
	$O/shared_par.shared_module.o \
	$O/gll_library.shared.o \
	$O/lagrange_poly.shared.o \
	$O/hex_nodes.shared.o \
	$O/utm_geo.shared.o \
	$(EMPTY_MACRO)

# Serial link: ${FCCOMPILE_CHECK}, no $(MPILIBS), no $(LDFLAGS).
test_gf_partials: $(OBJECTS)
	${FCCOMPILE_CHECK} ${FCFLAGS_f90} -o ./bin/test_gf_partials \
		gf_manufactured.f90 test_gf_partials.f90 -I./obj $(OBJECTS)
