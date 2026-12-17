#!/bin/bash
###################################################
#
# Runs test_gf_ascii: the files xgf3d --seis --partials 2 writes have the
# solver's names and layout, and hold the numbers of the Fortran API.
#
# On the fixture in geographic coordinates (channels N, E, Z) and in mesh
# coordinates (Y, X, Z), as the solver names them. MX: the stored sampling of
# the fixture is 0.8 s.
#
###################################################

testdir=`pwd`

# executable
var=test_gf_ascii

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

# needs the archive and the installed module
if [ ! -e ./lib/libgf3d.a ]; then
  echo "skipped: no HDF5 build of libgf3d (see 5.configure.hdf5_make.sh)" >> $testdir/results.log
  echo "skipped: no HDF5 build of libgf3d"
  exit 0
fi
if [ ! -e ./include/gf3d.mod ] && [ ! -e ./include/GF3D.mod ]; then
  echo "skipped: the public module is not installed in include/" >> $testdir/results.log
  echo "skipped: no include/gf3d.mod"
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

if [ -z "$FIXTURE_DIR" ]; then
  echo "not exercised: the channel names are known for the fixture only" >> $testdir/results.log
  rm -f ./bin/$var
  exit 0
fi

if ! gfdb_make_fixture xy; then
  echo "could not build the xy fixture" >> $testdir/results.log
  exit 1
fi

for run in "$GFDB|MXN MXE MXZ" "$FIXTURE_MADE|MXY MXX MXZ"; do
  db="${run%%|*}"
  cmt="`dirname "$db"`/CMTSOLUTION"
  out="`dirname "$db"`/ascii"
  mkdir -p "$out"

  # runs test
  echo "run: `date`" >> $testdir/results.log
  ./bin/xgf3d --seis "$db" "$cmt" "$out" --format ascii --partials 2 >> $testdir/results.log 2>$testdir/error.log \
    && ./bin/$var "$db" "$cmt" "$out" ${run##*|} >> $testdir/results.log 2>>$testdir/error.log

  # checks exit code
  if [[ $? -ne 0 ]]; then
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
done

#cleanup
rm -f ./bin/$var
rm -f *.mod
# done
echo "successfully tested: `date`" >> $testdir/results.log
