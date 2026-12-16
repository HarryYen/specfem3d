#!/bin/bash
###################################################
#
# The partial derivatives on a database: the seismograms beside the
# partials are the kind 0 ones, the weights reproduce gf_seis's traces,
# the moment-tensor partials
# reproduce the seismogram by linearity with the CMTSOLUTION's own numbers,
# and the analytic centroid partials agree with Richardson-extrapolated
# relocation differences through the public routines -- finite differences
# as the validation of the analytic derivative, not as a product.
#
# Runs on the fixture database, or on $GF3D_TEST_GFDB (see gfdb_env.bash). On
# the fixture also with a surface that is not planar, with source files in
# mesh coordinates, and with sources given by z.
#
###################################################

testdir=`pwd`

# executable
var=test_gf_partials_db

#checks if ROOT valid
if [ -z "${ROOT}" ]; then export ROOT=../../ ; fi
cd $ROOT/
srcdir=`pwd`
cd $testdir/

# title
echo >> $testdir/results.log
echo "test: $var" >> $testdir/results.log
echo >> $testdir/results.log
echo "directory: `pwd`" >> $testdir/results.log

# needs the HDF5 build from 5.configure.hdf5_make.sh
if [ ! -e ./lib/libgf3d.a ]; then
  echo "skipped: no HDF5 build of libgf3d (see 5.configure.hdf5_make.sh)" >> $testdir/results.log
  echo "skipped: no HDF5 build of libgf3d"
  exit 0
fi

# resolves a database and the source files: $GF3D_TEST_GFDB, or a fixture
. ./gfdb_env.bash
if [ $? -ne 0 ]; then
  echo "skipped: no database and no fixture could be built" >> $testdir/results.log
  echo "skipped: no database and no fixture could be built"
  exit 0
fi

# clean
mkdir -p bin
rm -f ./bin/$var

# single compilation
echo "compilation: $var" >> $testdir/results.log
make -f $var.makefile $var >> $testdir/results.log 2>&1
echo "" >> $testdir/results.log

# check
if [ ! -e ./bin/$var ]; then
  echo "compilation of $var failed, please check..." >> $testdir/results.log
  exit 1
fi

# a serial library must not have pulled MPI in
# version node stripped, see 6.test_gf_open.sh
echo "checking that $var links no MPI" >> $testdir/results.log
if nm ./bin/$var | sed 's/@.*//' | grep -i ' U .*mpi_' >> $testdir/results.log 2>&1; then
  echo "$var references MPI, please check..." >> $testdir/results.log
  exit 1
fi

variants=("$GFDB" "$CMT")
if [ -n "$FIXTURE_DIR" ]; then
  for option in bump xy "xy z"; do
    if ! gfdb_make_fixture $option; then
      echo "could not build the $option fixture" >> $testdir/results.log
      exit 1
    fi
    variants+=("$FIXTURE_MADE" "`dirname "$FIXTURE_MADE"`/CMTSOLUTION")
  done
fi

for (( i=0; i<${#variants[@]}; i+=2 )); do
  # runs test
  echo "run: `date`" >> $testdir/results.log
  ./bin/$var "${variants[$i]}" "${variants[$((i+1))]}" > $testdir/partials.log 2>$testdir/error.log
  status=$?
  cat $testdir/partials.log >> $testdir/results.log

  # checks exit code
  if [[ $status -ne 0 ]]; then
    echo "test failed"; echo "error log:"; cat $testdir/error.log; echo ""
    exit 1
  fi

  # checks error output (note: fortran stop returns with a zero-exit code)
  if [[ -s $testdir/error.log ]]; then
    echo "returned ERROR output:" >> $testdir/results.log
    cat $testdir/error.log >> $testdir/results.log
    exit 1
  fi
  rm -f $testdir/error.log

  # on the fixture every position partial must have been compared
  if [ -n "$FIXTURE_DIR" ] && ! grep -q ' 3 of 3 position parameters' $testdir/partials.log; then
    echo "not all three position partials were compared, please check..." >> $testdir/results.log
    exit 1
  fi
  rm -f $testdir/partials.log
done

#cleanup
rm -f bin/$var
rm -f *.mod ./obj/gf_manufactured.mod
# done
echo "successfully tested: `date`" >> $testdir/results.log
