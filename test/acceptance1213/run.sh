for d in "$@"; do SF_SCALAR_TRACE=1 SF_PLAN_TRACE=1 ../../build/sonicSolver steps 2 "$d" >"$d/run.log" 2>&1; echo "$d $?"; tail -4 "$d/run.log"; done
