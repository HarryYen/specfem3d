#!/bin/bash
###################################################
#
# Runs test_gf_locate against the database of gfdb_env.bash and, when that is
# the synthetic fixture, against its other variants: a surface that is not
# planar, source files in mesh coordinates, and sources given by z.
#
# Where the source is comes from a reference file: the fixture writes one from
# its closed-form geometry and PROJ's UTM position, which share nothing with
# the library. For a real database $GF3D_TEST_REFERENCE names one. The
# comparison with the solver's own location is the validation's
# (EXAMPLES/applications/green_function_database).
#
###################################################

testdir=`pwd`

# executable
var=test_gf_locate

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

# the variants: a name for the log, then the database's directory
variants=("$GFDB" "$CMT" "$REFERENCE")
if [ -n "$FIXTURE_DIR" ]; then
  for option in bump xy z "xy z"; do
    if ! gfdb_make_fixture $option; then
      echo "could not build the $option fixture" >> $testdir/results.log
      exit 1
    fi
    d=`dirname "$FIXTURE_MADE"`
    variants+=("$FIXTURE_MADE" "$d/CMTSOLUTION" "$d/reference.txt")
  done
fi

for (( i=0; i<${#variants[@]}; i+=3 )); do
  db="${variants[$i]}"; cmt="${variants[$((i+1))]}"; ref="${variants[$((i+2))]}"

  LAT=`grep -E '^latorUTM:'  "$cmt" | head -1 | awk '{print $2}'`
  LON=`grep -E '^longorUTM:' "$cmt" | head -1 | awk '{print $2}'`
  DEP=`grep -E '^depth:'     "$cmt" | head -1 | awk '{print $2}'`
  if [ -z "$LAT" ] || [ -z "$LON" ] || [ -z "$DEP" ]; then
    echo "could not read the source position from $cmt" >> $testdir/results.log
    exit 1
  fi

  # runs test
  echo "run: `date`" >> $testdir/results.log
  ./bin/$var "$db" "$LAT" "$LON" "$DEP" $ref >> $testdir/results.log 2>$testdir/error.log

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

  # the tool is the form a user runs: it must give the library's numbers,
  # and they print theirs in the same format
  if [ -e ./bin/xgf3d ]; then
    ./bin/xgf3d --locate "$db" "$LAT" "$LON" "$DEP" > $testdir/loc.log 2>$testdir/error.log
    if [[ $? -ne 0 ]] || [[ -s $testdir/error.log ]]; then
      echo "xgf3d --locate failed:" >> $testdir/results.log
      cat $testdir/error.log >> $testdir/results.log
      exit 1
    fi
    rm -f $testdir/error.log
    lib=`grep -E '^  x,y,z +=' $testdir/results.log | tail -1 | sed 's/.*= *//' | awk '{print $1,$2,$3}'`
    tool=`awk '$1=="x"||$1=="y"||$1=="z" {if ($2=="=") printf "%s ",$3}' $testdir/loc.log | sed 's/ *$//'`
    if [ -z "$tool" ] || [ "$lib" != "$tool" ]; then
      echo "  MISMATCH: library '$lib', xgf3d --locate '$tool'" >> $testdir/results.log
      exit 1
    fi
    echo "  ok xgf3d --locate gives the same x, y, z" >> $testdir/results.log
    rm -f $testdir/loc.log
  fi
done

#cleanup
rm -f bin/$var
rm -f *.mod ./obj/gf_manufactured.mod
# done
echo "successfully tested: `date`" >> $testdir/results.log
