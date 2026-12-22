for d in "$@"; do ../../build/sonicSolver explain "$d" >"$d/explain.log" 2>&1; echo "$d $?"; tail -2 "$d/explain.log"; done
