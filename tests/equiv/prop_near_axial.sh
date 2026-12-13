#!/bin/bash
# Copyright (C) ADDA contributors
# GNU General Public License version 3
#
# Tests continuity and polarization normalization for near-axial propagation vectors (-prop near +/-z)

# look inside this script for function and variable definitions
source ./common.sh

# uncomment the following for debugging (where exactly the difference appears)
#STOP_ON_EXIT=1

AWK=${AWK:-awk}
NUMDIFF="../2exec/diff_numeric.awk"

function check_near_axial {
  run2 $@
  diff $DIR1/CrossSec-Y $DIR2/CrossSec-Y | $AWK -f $NUMDIFF -v abs_tol=1e-10 -v rel_tol=1e-6 - >&2
  test_exit $?
  diff $DIR1/CrossSec-X $DIR2/CrossSec-X | $AWK -f $NUMDIFF -v abs_tol=1e-10 -v rel_tol=1e-6 - >&2
  test_exit $?
  $CLEAN2
}

function check_near_axial_full {
  local atol=$1
  local rtol=$2
  shift 2
  run2 $@
  for f in CrossSec-Y CrossSec-X mueller; do
    diff $DIR1/$f $DIR2/$f | $AWK -f $NUMDIFF -v abs_tol=$atol -v rel_tol=$rtol - >&2
    test_exit $?
  done
  $CLEAN2
}

# 1. Isotropic sphere: near +z and -z propagation (previously suffered catastrophic cancellation in sqrt(1 - pz^2)
# for |px,py| ~ 1e-15..1e-7, causing ~2.35% Cext error at 1e-7 and NaN/Inf at <= 1e-8)
COMMON="-shape sphere -m 1.5 0.2 -size 6 -grid 8 -eps 10 -sym no"

run1 -prop 0 0 1
check_near_axial -prop 1e-7 0 1
check_near_axial -prop 0 1e-7 1
check_near_axial -prop 1e-8 0 1
check_near_axial -prop 1e-9 0 1
check_near_axial -prop 1e-12 1e-12 1
$CLEAN

run1 -prop 0 0 -1
check_near_axial -prop 1e-7 0 -1
check_near_axial -prop 1e-8 0 -1
check_near_axial -prop 0 1e-9 -1
check_near_axial -prop 1e-12 0 -1
$CLEAN

# 2. Rotated asymmetric ellipsoid (exercises both VariablesInterconnect and InitRotation along phi = 0;
# physical difference vs exact +/-z scales linearly as O(|px|), vs ~2.35% bug at 1e-7 and NaN/Inf at <= 1e-8)
COMMON="-shape ellipsoid 0.7 1.3 -orient 15 30 45 -m 1.6 0.1 -size 6 -grid 8 -eps 10 -sym no"

run1 -prop 0 0 1
check_near_axial_full 1e-6 1e-5 -prop 1e-7 0 1
check_near_axial_full 1e-7 1e-6 -prop 1e-8 0 1
check_near_axial_full 1e-8 1e-7 -prop 1e-9 0 1
check_near_axial_full 1e-9 1e-8 -prop 1e-12 0 1
$CLEAN

run1 -prop 0 0 -1
check_near_axial_full 1e-6 1e-5 -prop 1e-7 0 -1
check_near_axial_full 1e-7 1e-6 -prop 1e-8 0 -1
check_near_axial_full 1e-8 1e-7 -prop 1e-9 0 -1
check_near_axial_full 1e-9 1e-8 -prop 1e-12 0 -1
$CLEAN

exit $status
