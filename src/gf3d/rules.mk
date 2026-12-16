#=====================================================================
#
#                          S p e c f e m 3 D
#                          -----------------
#
#     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
#                              CNRS, France
#                       and Princeton University, USA
#                 (there are currently many more authors!)
#                           (c) October 2017
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
#
#=====================================================================

#######################################
##
## Green function extraction (gf3d), ported from specfem3d_globe src/gf3d.
##
## Builds lib/libgf3d.a, bin/xgf3d and include/gf3d.mod when configured
## --with-hdf5, and the HDF5-free kernels (shape functions, interpolation,
## strain, moment tensor, source time functions, source parsing, partial
## derivatives, weights) from any configuration.
##
## xgf3d is a *serial* link: plain ${FCCOMPILE_CHECK}, no $(MPILIBS), and an
## object list without parallel.sharedmpi.o. $(LDFLAGS) is referenced
## directly because the HDF5 libraries are appended to it (Makefile.in).
## -lhdf5 is named there explicitly: gf_hdf5_read calls H5Dread_chunk from
## the C API, and a link that names only the Fortran libraries fails with
## "DSO missing from command line".
##
#######################################

## the subset that is free of HDF5, MPI and specfem_par, and therefore
## builds and links from a plain ./configure. tests/gf3d/ builds exactly
## this list through the `gf3d_kernels` target below, so that the tests do
## not have to hard-code object file names.
##
## Keeping this list honest is a maintained contract, not a convention:
## every runner in tests/gf3d/ asserts `nm ./bin/<test> | grep ' U .*mpi_'`
## comes back empty.
gf3d_KERNEL_OBJECTS = \
	$O/gf_par.gf3d.o \
	$O/gf_shared_params.gf3d.o \
	$O/gf_mpi_stubs.gf3d.o \
	$O/gf_dirlist.gf3d_cc.o \
	$O/gf_shape3D.gf3d.o \
	$O/gf_geometry.gf3d.o \
	$O/gf_geo_chain.gf3d.o \
	$O/gf_interp.gf3d.o \
	$O/gf_strain.gf3d.o \
	$O/gf_moment.gf3d.o \
	$O/gf_stf.gf3d.o \
	$O/gf_source.gf3d.o \
	$O/gf_partials.gf3d.o \
	$O/gf_weights.gf3d.o \
	$(EMPTY_MACRO)

## Shared objects the kernels call, which are themselves free of HDF5 and
## MPI. They are listed separately so that the `gf3d_kernels` target can
## build them for tests/gf3d/, which links the manufactured-solution tests
## from a plain ./configure with no HDF5.
##
## recompute_jacobian.shared.o is present because test_gf_shape3D uses it as
## the oracle for the shape functions in gf_shape3D.F90; utm_geo.shared.o
## is the projection gf_geometry and gf_geo_chain go through.
gf3d_KERNEL_SHARED_OBJECTS = \
	$O/shared_par.shared_module.o \
	$O/gll_library.shared.o \
	$O/lagrange_poly.shared.o \
	$O/hex_nodes.shared.o \
	$O/recompute_jacobian.shared.o \
	$O/utm_geo.shared.o \
	$(EMPTY_MACRO)

## Solver objects linked so that gf_source reads source files with the
## solver's own get_cmt() and get_force(), and so cannot drift from them.
## specfem3D_par holds modules only (get_cmt.f90's get_solutions_stf uses
## specfem_par: isource_glob2loc), calendar holds julian_day() for the
## CMTSOLUTION header. All four are free of MPI and HDF5; the one other
## procedure they reference, read_external_stf(), is stubbed in
## gf_mpi_stubs.f90 (external source time functions are not supported at
## extraction).
gf3d_KERNEL_SOLVER_OBJECTS = \
	$O/specfem3D_par.spec_module.o \
	$O/get_cmt.spec.o \
	$O/get_force.spec.o \
	$O/calendar.spec.o \
	$(EMPTY_MACRO)

## the parts that read the database, and therefore need HDF5. gf3d.gf3d.o is
## the public Fortran module, a re-export facade, so that a program needs
## `use gf3d` and nothing else.
gf3d_HDF5_OBJECTS = \
	$O/gf_hdf5_read.gf3d.o \
	$O/gf_database.gf3d.o \
	$O/gf_element_io.gf3d.o \
	$O/gf_locate.gf3d.o \
	$O/gf_seismograms.gf3d.o \
	$O/gf3d.gf3d.o \
	$(EMPTY_MACRO)

## the driver, linked against the library rather than archived into it
gf3d_PROGRAM_OBJECTS = \
	$O/gf3d_main.gf3d.o \
	$(EMPTY_MACRO)

## what the library takes from src/shared. search_kdtree's calls to
## exit_MPI_without_rank and flush_IMAIN are satisfied by
## $O/gf_mpi_stubs.gf3d.o.
gf3d_SHARED_OBJECTS = \
	$(gf3d_KERNEL_SHARED_OBJECTS) \
	$O/heap_sort.shared.o \
	$O/search_kdtree.shared.o \
	$(EMPTY_MACRO)

## the public Fortran module, installed for downstream callers
gf3d_INCDIR = $B/include

gf3d_INCLUDES = \
	$(gf3d_INCDIR)/gf3d.$(FC_MODEXT) \
	$(EMPTY_MACRO)

## Overridable, for a compiler that spells it differently. The gf3d objects
## are compiled position-independent so that the shared library added later
## can reuse them; nothing outside src/gf3d/ links them.
FC_PICFLAG ?= -fPIC
CC_PICFLAG ?= -fPIC

## library contents of src/gf3d (everything except the program itself)
gf3d_OBJECTS = \
	$(gf3d_KERNEL_OBJECTS) \
	$(gf3d_HDF5_OBJECTS) \
	$(EMPTY_MACRO)

gf3d_MODULES = \
	$(FC_MODDIR)/gf_par.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_shared_params.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_shape3d.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_geometry.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_geo_chain.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_interp.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_strain.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_moment.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_stf.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_source.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_partials.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_weights.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_hdf5_read.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_database.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_element_io.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_locate.$(FC_MODEXT) \
	$(FC_MODDIR)/gf_seismograms.$(FC_MODEXT) \
	$(FC_MODDIR)/gf3d.$(FC_MODEXT) \
	$(gf3d_INCLUDES) \
	$(EMPTY_MACRO)

## The database format is HDF5-only, so the products are only built when
## the tree was configured --with-hdf5. This gates what is built by default,
## not what can be built: the pattern rules below are unconditional so that
## tests/gf3d/ can compile the kernels from a plain ./configure.
ifeq ($(HDF5), yes)

gf3d_TARGETS = \
	$L/libgf3d.a \
	$E/xgf3d \
	$(gf3d_INCLUDES) \
	$(EMPTY_MACRO)

else

gf3d_TARGETS = \
	$(EMPTY_MACRO)

## `make gf3d` would otherwise succeed silently with nothing to do
gf3d: gf3d_no_hdf5

gf3d_no_hdf5:
	@echo ""
	@echo "skipping gf3d: the Green function extraction library requires HDF5"
	@echo "  re-run configure with --with-hdf5 to build lib/libgf3d.a and bin/xgf3d"
	@echo ""

.PHONY: gf3d_no_hdf5

endif

## builds only the HDF5-free kernels, for the unit test suite in tests/gf3d/
gf3d_kernels: $(gf3d_KERNEL_OBJECTS) $(gf3d_KERNEL_SHARED_OBJECTS) $(gf3d_KERNEL_SOLVER_OBJECTS)

.PHONY: gf3d_kernels

#######################################

####
#### rules for the library, the executable and the public module
####

$L/libgf3d.a: $(gf3d_OBJECTS) $(gf3d_SHARED_OBJECTS) $(gf3d_KERNEL_SOLVER_OBJECTS)
	@-mkdir -p $L
	-rm -f $@
	$(AR) $(ARFLAGS) $@ $(gf3d_OBJECTS) $(gf3d_SHARED_OBJECTS) $(gf3d_KERNEL_SOLVER_OBJECTS)
	$(RANLIB) $@

$E/xgf3d: $(gf3d_PROGRAM_OBJECTS) $L/libgf3d.a
	@-mkdir -p $E
	${FCCOMPILE_CHECK} -o $@ $(gf3d_PROGRAM_OBJECTS) $L/libgf3d.a $(LDFLAGS)

$(gf3d_INCDIR)/gf3d.$(FC_MODEXT): $O/gf3d.gf3d.o
	@-mkdir -p $(gf3d_INCDIR)
	cp -f $(FC_MODDIR)/gf3d.$(FC_MODEXT) $@

#######################################

## compilation directories
S := ${S_TOP}/src/gf3d
$(gf3d_OBJECTS): S = ${S_TOP}/src/gf3d
$(gf3d_PROGRAM_OBJECTS): S = ${S_TOP}/src/gf3d

####
#### rule for each .o file below
####

## intra-directory dependencies
$O/gf_shared_params.gf3d.o: $O/gf_par.gf3d.o
$O/gf_shape3D.gf3d.o: $O/gf_par.gf3d.o
$O/gf_geometry.gf3d.o: $O/gf_par.gf3d.o $O/gf_shape3D.gf3d.o $O/gf_interp.gf3d.o
$O/gf_geo_chain.gf3d.o: $O/gf_par.gf3d.o $O/gf_geometry.gf3d.o
$O/gf_interp.gf3d.o: $O/gf_par.gf3d.o
$O/gf_strain.gf3d.o: $O/gf_par.gf3d.o
$O/gf_moment.gf3d.o: $O/gf_par.gf3d.o $O/gf_strain.gf3d.o
$O/gf_stf.gf3d.o: $O/gf_par.gf3d.o
$O/gf_source.gf3d.o: $O/gf_par.gf3d.o $O/gf_shared_params.gf3d.o
$O/gf_partials.gf3d.o: $O/gf_par.gf3d.o $O/gf_stf.gf3d.o
$O/gf_weights.gf3d.o: $O/gf_par.gf3d.o $O/gf_moment.gf3d.o
$O/gf_hdf5_read.gf3d.o: $O/gf_par.gf3d.o
$O/gf_database.gf3d.o: $O/gf_par.gf3d.o $O/gf_hdf5_read.gf3d.o $O/gf_shared_params.gf3d.o
$O/gf_element_io.gf3d.o: $O/gf_par.gf3d.o $O/gf_hdf5_read.gf3d.o $O/gf_database.gf3d.o
$O/gf_locate.gf3d.o: $O/gf_par.gf3d.o $O/gf_shared_params.gf3d.o $O/gf_element_io.gf3d.o \
                     $O/gf_geometry.gf3d.o $O/gf_shape3D.gf3d.o $O/search_kdtree.shared.o
$O/gf_seismograms.gf3d.o: $O/gf_par.gf3d.o $O/gf_database.gf3d.o $O/gf_shared_params.gf3d.o \
                          $O/gf_element_io.gf3d.o $O/gf_interp.gf3d.o $O/gf_source.gf3d.o \
                          $O/gf_strain.gf3d.o $O/gf_moment.gf3d.o $O/gf_stf.gf3d.o \
                          $O/gf_partials.gf3d.o $O/gf_weights.gf3d.o $O/gf_geo_chain.gf3d.o
$O/gf3d.gf3d.o: $O/gf_par.gf3d.o $O/gf_database.gf3d.o $O/gf_locate.gf3d.o \
                $O/gf_source.gf3d.o $O/gf_seismograms.gf3d.o $O/gf_partials.gf3d.o \
                $O/gf_stf.gf3d.o $O/gf_element_io.gf3d.o
$O/gf3d_main.gf3d.o: $O/gf3d.gf3d.o

## unique object suffix: every rules.mk writes into the same $O, so the
## pattern rules of different subdirectories must not collide
$O/%.gf3d.o: $S/%.f90 $O/shared_par.shared_module.o
	${FCCOMPILE_CHECK} ${FCFLAGS_f90} $(FC_PICFLAG) -c -o $@ $<

$O/%.gf3d.o: $S/%.F90 $O/shared_par.shared_module.o
	${FCCOMPILE_CHECK} ${FCFLAGS_f90} $(FC_PICFLAG) -c -o $@ $<

$O/%.gf3d_cc.o: $S/%.c ${SETUP}/config.h
	${CC} -c $(CPPFLAGS) $(CFLAGS) $(CC_PICFLAG) -o $@ $<
