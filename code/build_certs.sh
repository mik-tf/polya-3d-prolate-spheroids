#!/usr/bin/env bash
# Build every C99 certificate of this paper (3D prolate Polya) at -O0 and -O2 with the pinned
# floating point flags, check that no fused multiply add instruction was emitted, run the
# certificates at both levels and require bit-identical output.
#
# Usage:  code/build_certs.sh <out_dir> [--quick | --all]
#   <out_dir>  scratch directory for binaries and outputs (created; never inside code/).
#   --quick    (default) build all 7 sources; run Lemmas 3.5, 3.6 (with the explicit
#              m = 1..9 section), 3.7, the Langer defect bound (with m = 1), and the
#              --selftest modes of the oscillatory, total variation and compact certifiers.
#              Minutes.
#   --all      the --quick set plus the full oscillatory certificate (Prop 3.4 constants) and
#              the full compact middle grid; both regenerated JSONs are compared, after
#              parsing, with the pinned copies in results/ ("repro" lines). Hours with 8 threads.
# In both modes the stdout JSON of the four lemma certificates is compared byte for byte with
# results/<name>.json ("pinned" lines).
#
# Flags (zero-libm, MT-401): -std=c99 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -fno-builtin
# Exit 0 only if every build succeeds without -lm, readelf -d shows 0 libm.so.6,
# every vfmadd/vfmsub/vfnmadd count is 0, every run exits 0, every -O0 output equals
# its -O2 output byte for byte (sha256sum + cmp -s), and every pinned comparison matches.
#
# Signed-by: mik-tf <mik-tf@noreply.invalid>
set -euo pipefail
OUT="${1:?usage: build_certs.sh <out_dir> [--quick | --all]}"
MODE="${2:---quick}"
case "$MODE" in
  --quick) ;;
  --all|--heavy) MODE="--all" ;;
  *) echo "unknown mode $MODE (use --quick or --all)"; exit 2 ;;
esac
SRC="$(cd "$(dirname "$0")" && pwd)"
RES="$(cd "$SRC/../results" && pwd)"
mkdir -p "$OUT"
CC="${CC:-gcc}"
FLAGS="-std=c99 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -fno-builtin"
OMP_SRCS="polya_3d_prolate_osc_cert polya_3d_prolate_tv_cert polya_3d_prolate_certify"
ALL="polya_3d_prolate_lemma35_windows_cert polya_3d_prolate_lemma36_riccati_cert \
polya_3d_prolate_lemma37_angular_floor_cert polya_3d_prolate_defect_cert \
polya_3d_prolate_osc_cert polya_3d_prolate_tv_cert polya_3d_prolate_certify"
PINNED="polya_3d_prolate_lemma35_windows_cert polya_3d_prolate_lemma36_riccati_cert \
polya_3d_prolate_lemma37_angular_floor_cert polya_3d_prolate_defect_cert"
fail=0
"$CC" --version | head -1
for s in $ALL; do
  extra=""
  case " $OMP_SRCS " in *" $s "*) extra="-fopenmp";; esac
  for O in O0 O2; do
    "$CC" $FLAGS -$O $extra -I"$SRC" "$SRC/$s.c" -o "$OUT/$s.$O"
    n=$(objdump -d "$OUT/$s.$O" | grep -cE 'vf(n)?m(add|sub)' || true)
    lm=$(readelf -d "$OUT/$s.$O" | grep -c 'libm\.so' || true)
    echo "build $s -$O FMA=$n libm=$lm"
    [ "$n" = "0" ] || fail=1
    [ "$lm" = "0" ] || fail=1
  done
done
RUNS=(
  "polya_3d_prolate_lemma35_windows_cert|"
  "polya_3d_prolate_lemma36_riccati_cert|"
  "polya_3d_prolate_lemma37_angular_floor_cert|"
  "polya_3d_prolate_defect_cert|"
  "polya_3d_prolate_osc_cert|--selftest"
  "polya_3d_prolate_tv_cert|--selftest"
  "polya_3d_prolate_certify|--selftest"
)
if [ "$MODE" = "--all" ]; then
  RUNS+=("polya_3d_prolate_osc_cert|osc.json")
  RUNS+=("polya_3d_prolate_certify|compact.json")
fi
cd "$OUT"
for r in "${RUNS[@]}"; do
  s="${r%%|*}"; a="${r#*|}"; tag="$s$(echo " $a" | tr ' ./-' '____')"
  for O in O0 O2; do
    mkdir -p "run_$O"
    ( cd "run_$O" && OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}" "../$s.$O" $a > "$tag.out" 2> "$tag.err" ) \
      || { echo "run $tag -$O FAILED"; fail=1; }
  done
  h0=$(sha256sum "run_O0/$tag.out" | awk '{print $1}')
  h2=$(sha256sum "run_O2/$tag.out" | awk '{print $1}')
  if [ "$h0" = "$h2" ] && cmp -s "run_O0/$tag.out" "run_O2/$tag.out"; then
    echo "run $tag -O0 == -O2 stdout identical ($(wc -c < "run_O2/$tag.out") bytes, sha256=$h2)"
  else
    echo "run $tag stdout DIFFERS between O0 and O2"; fail=1
  fi
done
for f in run_O2/*.json; do
  [ -e "$f" ] || continue
  b=$(basename "$f")
  if cmp -s "run_O0/$b" "$f"; then echo "file $b O0==O2 identical"; else echo "file $b mismatch between optimization levels"; fail=1; fi
done
for s in $PINNED; do
  got="run_O2/${s}_.out"
  if [ -e "$RES/$s.json" ] && cmp -s "$got" "$RES/$s.json"; then
    echo "pinned $s stdout == results/$s.json"
  else
    echo "pinned $s stdout != results/$s.json"; fail=1
  fi
done
if [ "$MODE" = "--all" ]; then
  for pair in "osc.json|polya_3d_prolate_osc_iv_cert.json" "compact.json|polya_3d_prolate_compact_grid_cert.json"; do
    g="${pair%%|*}"; p="${pair#*|}"
    if python3 -I -c 'import json,sys; sys.exit(0 if json.load(open(sys.argv[1])) == json.load(open(sys.argv[2])) else 1)' \
         "run_O2/$g" "$RES/$p" 2>/dev/null; then
      echo "repro $g == results/$p (parsed JSON identical)"
    else
      echo "repro $g != results/$p DIFFERS"; fail=1
    fi
  done
fi
[ "$fail" = "0" ] && echo "BUILD_CERTS ($MODE): ALL PASS" || echo "BUILD_CERTS ($MODE): FAIL"
exit "$fail"
