#!/bin/bash
# Run the regression suite without stopping.
#
# Several test scripts end with plt.show(), which blocks until the window is
# closed. The runner forces the non-interactive Matplotlib backend, so
# plt.show() returns at once while plt.savefig() still writes the figures
# and the suite runs unattended. To look at the plots of one test, run its
# script directly from its directory instead.
#
#   usage: tests/run_tests.sh [results_file] [test_script ...]
#
# Default results file is tests/test_results.txt. Without test arguments
# the list below is run, one line per test as in the earlier result files
# (PASS/FAIL path, then DONE). Each test runs in its own directory with its
# log in run_<script>.log, limited to 4 OpenMP threads and cores 0-7.
cd "$(dirname "$0")" || exit 1
OUT=${1:-test_results.txt}
shift
TESTS=("$@")
if [ ${#TESTS[@]} -eq 0 ]; then
  TESTS=(
    t001_linear_vs_spline_lsgrid/case5.py
    t002_spline_momentum_conservation/momentum_conservation.py
    t003_stokes5th_validation/validate_stokes_implementation.py
    t004_dynamic_pressure/test004.py
    t005_focused_wave/validation_focused_wave.py
    t006_two_wave_transient_wave_groups/validate_transient_groups.py
    t007_sloping_water/plot_slope.py
    t008_3D_irregular_sea/case5.py
    t009_normal_irreg_vs_boost/case5.py
    t010_pistonwavemaker/test_piston_velocity_reader.py
    t010_input_reader/run_test.py
    t011_current_reader/run_test.py
    t012_uniform_current/run_test.py
    t013_swl_shift/run_test.py
  )
fi
export MPLBACKEND=Agg
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
: > "$OUT"
for path in "${TESTS[@]}"; do
  d=$(dirname "$path"); s=$(basename "$path")
  ( cd "$d" && taskset -c 0-7 timeout 1800 python3 "$s" > "run_$s.log" 2>&1 )
  rc=$?
  if [ $rc -eq 0 ]; then
    echo "PASS $path" | tee -a "$OUT"
  else
    echo "FAIL $path (exit $rc, see $d/run_$s.log)" | tee -a "$OUT"
  fi
done
echo DONE | tee -a "$OUT"
