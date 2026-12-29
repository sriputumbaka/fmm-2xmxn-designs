#!/bin/sh
# Re-checks every design and scheme in designs/ and runs one search from a random start.
# Needs a C++17 compiler and Python 3 (standard library only).  SKIP_LIVE=1 skips the last step.
set -u
cd "$(dirname "$0")" || exit 1
PY=${PYTHON:-python3}; CXX=${CXX:-c++}; mkdir -p build; fail=0
bad() { echo "FAIL: $1"; fail=1; }
for t in design2 design3 check2; do $CXX -O2 -std=c++17 -o build/$t src/$t.cpp || { echo "FAIL: compile $t"; exit 1; }; done

echo "== 1. every design in designs/: engine evaluation, exact rebuild, checker 1, checker 2"
grep -v '^#' designs/EXPECTED.txt | while read name shape rank engine; do
  d=designs/$name.txt; s=designs/$name.plain.txt; echo "-- $name (expected $shape rank $rank, found by $engine)"
  if [ "$engine" = design2 ]; then
    e=$(build/design2 eval $d); echo "$e"
    echo "$e" | grep -q "implied rank [0-9]" || echo "FAIL: engine evaluation of $name" 
    b=$($PY src/design_build.py $d build/$name.plain.txt)
  else
    b=$($PY src/design_build3.py $d build/$name.plain.txt)
  fi
  echo "$b"
  cmp -s build/$name.plain.txt $s && echo "rebuilt scheme identical to the shipped file" || echo "FAIL: rebuilt scheme of $name differs from the shipped file"
  c1=$($PY src/check1.py $s); echo "$c1"; c2=$(build/check2 $s); echo "$c2"
  echo "$c1" | grep -q "^checker1: $shape rank $rank .* => VALID$" || echo "FAIL: checker 1 on $name"
  echo "$c2" | grep -q "^checker2: $shape rank $rank .* => VALID$" || echo "FAIL: checker 2 on $name"
done > build/step1.txt 2>&1
cat build/step1.txt; grep -q '^FAIL' build/step1.txt && fail=1
n=$(grep -c '=> VALID$' build/step1.txt); want=$(( 2 * $(grep -vc '^#' designs/EXPECTED.txt) ))
[ "$n" = "$want" ] && echo "VALID lines: $n of $want" || bad "VALID lines: $n of $want"

echo "== 2. negative control: a scheme with one coefficient changed must be rejected by both checkers"
$PY - <<'PYEOF'
L = open('designs/p2x5x5_40c_s1.plain.txt').read().split('\n'); t = L[1].split(); i = next(i for i, x in enumerate(t) if x != '0')
t[i] = str(int(t[i]) + 1) if '/' not in t[i] else '0'; L[1] = ' '.join(t); open('build/corrupt.plain.txt', 'w').write('\n'.join(L))
PYEOF
$PY src/check1.py build/corrupt.plain.txt; r1=$?
build/check2 build/corrupt.plain.txt; r2=$?
[ $r1 -eq 3 ] && [ $r2 -eq 3 ] && echo "control passed (both INVALID)" || bad "negative control"

if [ "${SKIP_LIVE:-0}" = 1 ]; then echo "== 3. live search SKIPPED"; else
  echo "== 3. live search from a random start: 2x5x5 with 5+5+5 points, seed 1 (a few seconds)"
  build/design2 anneal 5 5 5 5 5 1 20000000 1.0 build/live_2x5x5.txt | tail -1
  $PY src/design_build.py build/live_2x5x5.txt build/live_2x5x5.plain.txt || bad "live build"
  l1=$($PY src/check1.py build/live_2x5x5.plain.txt); echo "$l1"; l2=$(build/check2 build/live_2x5x5.plain.txt); echo "$l2"
  echo "$l1" | grep -q "^checker1: 2x5x5 rank 40 .* => VALID$" || bad "live checker 1"
  echo "$l2" | grep -q "^checker2: 2x5x5 rank 40 .* => VALID$" || bad "live checker 2"
fi
echo "== 4. smallest case: 2x2x2 with one point of each colour (Strassen's rank 7 as one bridge and three points)"
build/design2 anneal 2 2 1 1 1 1 1000000 1.0 build/s222.txt | tail -1
grep -q '^2 2 1 1 1 1$' build/s222.txt || bad "2x2x2 design is not three points and one bridge"
$PY src/design_build.py build/s222.txt build/s222.plain.txt || bad "2x2x2 build"
s2=$(build/check2 build/s222.plain.txt); echo "$s2"; echo "$s2" | grep -q "^checker2: 2x2x2 rank 7 .* => VALID$" || bad "2x2x2 checker 2"
[ $fail -eq 0 ] && { echo "RESULT: ALL CHECKS PASSED"; exit 0; } || { echo "RESULT: FAILED"; exit 1; }
