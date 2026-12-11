#!/bin/bash
# Copyright (C) ADDA contributors
# GNU General Public License version 3
#
# Tests continuity and polarization normalization for near-axial propagation vectors (-prop near +/-z)

source ./common.sh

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

COMMON="-shape sphere -m 1.5 0.2 -size 6 -grid 8 -eps 10 -sym no"

# Near +z propagation (previously suffered catastrophic cancellation in sqrt(1 - pz^2) for |px,py| ~ 1e-15..1e-7)
run1 -prop 0 0 1
check_near_axial -prop 1e-7 0 1
check_near_axial -prop 0 1e-7 1
check_near_axial -prop 1e-9 0 1
check_near_axial -prop 1e-12 1e-12 1
$CLEAN

# Near -z propagation
run1 -prop 0 0 -1
check_near_axial -prop 1e-7 0 -1
check_near_axial -prop 0 1e-9 -1
check_near_axial -prop 1e-12 0 -1
$CLEAN

exit $status
