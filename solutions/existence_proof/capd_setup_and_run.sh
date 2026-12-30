#!/usr/bin/env bash
# Runs inside WSL Ubuntu, from this folder. Builds CAPD v6.0.0 from its official repository in the
# Linux home folder and repeats the Krawczyk test. First run on 2026-12-31, Ubuntu 26.04: outputs capd_*.txt.
#   capd_setup_and_run.sh deps    (as root)  Ubuntu packages named in the CAPD requirements
#   capd_setup_and_run.sh build              clone + build the library, compile capd_check
#   capd_setup_and_run.sh run                the test box and the shifted control box, in parallel
#   capd_setup_and_run.sh all     (as root)  the three steps above, one after the other
# First run: CAPD commit below, g++ 15.2.0, CMake 4.2.3, GMP 6.3.0, MPFR 4.2.2.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="$HOME/capd-check"
commit=693998cd6d73a0c4e1b141bfb79fcad1c40c3cbe  # CAPD v6.0.0
case "${1:-}" in
deps)
  apt-get update
  DEBIAN_FRONTEND=noninteractive apt-get install -y g++ make cmake git pkg-config autoconf libtool \
    libgmp-dev libmpfr-dev python3
  ;;
build)
  mkdir -p "$work"
  [ -d "$work/CAPD" ] || git clone --depth 1 --branch v6.0.0 https://github.com/CAPDGroup/CAPD "$work/CAPD"
  [ "$(git -C "$work/CAPD" rev-parse HEAD)" = "$commit" ] || { echo "CAPD is not at commit $commit"; exit 1; }
  cmake -S "$work/CAPD" -B "$work/build" -DCAPD_ENABLE_MULTIPRECISION=true
  cmake --build "$work/build" -j 6
  g++ -O2 "$here/capd_check.cpp" $("$work/build/bin/capd-config" --cflags --libs) -o "$work/capd_check"
  ;;
run)
  mapfile -t a < <(python3 - "$here/refined_point.json" <<'PY'
import json, sys
r = json.load(open(sys.argv[1]))
print(*r["x0"], *r["half_period"].split("/"), sep="\n")
PY
)
  "$work/capd_check" "${a[@]}" 1e-20 0 200 40 1e-35 > "$here/capd_r1e-20.txt" & p1=$!
  "$work/capd_check" "${a[@]}" 1e-20 10 200 40 1e-35 > "$here/capd_negative_shift10.txt" & p2=$!
  wait $p1 || true
  wait $p2 || true
  tail -n 7 "$here/capd_r1e-20.txt" "$here/capd_negative_shift10.txt"
  ;;
all)
  bash "$here/capd_setup_and_run.sh" deps
  bash "$here/capd_setup_and_run.sh" build
  bash "$here/capd_setup_and_run.sh" run
  ;;
*) echo "usage: $0 deps|build|run|all"; exit 2 ;;
esac
