#!/usr/bin/env bash
# Invariance and error-handling checks. Build first, then run from anywhere:
#   g++ -std=c++17 -O2 -Wall -Wextra -o score src/*.cpp && ./tests/run_tests.sh
set -u

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
score="$root/score"
pdb="$root/data/1ubq.pdb"
terms="contact_count,radius_of_gyration,sasa"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

fail=0
ok()  { printf "  PASS  %s\n" "$1"; }
bad() { printf "  FAIL  %s\n" "$1"; fail=1; }

[ -x "$score" ] || { echo "build first: g++ -std=c++17 -O2 -Wall -Wextra -o score src/*.cpp"; exit 2; }
[ -f "$pdb" ]   || { echo "missing $pdb -- see README"; exit 2; }

# Per-term tolerance, as a relative difference.
#
# contact_count and radius_of_gyration are exact functions of interatomic distances,
# so a rigid motion must leave them bit-for-bit identical: tolerance 0.
#
# sasa is a quadrature estimate. The sample points are generated in the lab frame and
# then placed around each atom, so a rotation changes which points fall inside a
# neighbour and the sum shifts by the quadrature error -- measured at ~0.6% for 100
# points, ~0.26% at 400, ~0.11% at 1600, i.e. shrinking roughly as 1/sqrt(N). That is
# a property of the method, not a defect in this code, so the test asserts the size of
# the error rather than pretending it is zero.
tolerance_for() {
    case "$1" in
        sasa) echo 0.02 ;;
        *)    echo 0 ;;
    esac
}

# compare <reference-output> <candidate-output> -- per-term, each to its own tolerance.
compare() {
    local ref="$1" got="$2" name ref_val got_val tol
    local bad_lines=0
    while read -r name ref_val; do
        got_val="$(echo "$got" | awk -v n="$name" '$1 == n { print $2 }')"
        if [ -z "$got_val" ]; then
            printf "        %s: missing from output\n" "$name"; bad_lines=1; continue
        fi
        tol="$(tolerance_for "$name")"
        if ! awk -v a="$ref_val" -v b="$got_val" -v tol="$tol" 'BEGIN {
                d = a - b; if (d < 0) d = -d
                scale = (a < 0 ? -a : a); if (scale == 0) scale = 1
                exit !(d <= tol * scale)
             }'; then
            printf "        %s: %s -> %s (tolerance %s relative)\n" "$name" "$ref_val" "$got_val" "$tol"
            bad_lines=1
        fi
    done <<< "$ref"
    return "$bad_lines"
}

echo "reference scores"
reference="$("$score" "$pdb" --terms "$terms")" || { echo "scorer failed on the reference structure"; exit 1; }
echo "$reference" | sed 's/^/  /'

# 1. Translation invariance. Shifting the structure 100 A along x changes no
#    interatomic distance, and the SASA sample points are placed relative to each atom
#    centre, so even the quadrature is unaffected: this one is exact for all three.
echo
echo "test 1: translation invariance (+100 A in x)"
awk -v mode=translate -v dx=100 -f "$root/tests/transform_pdb.awk" "$pdb" > "$tmp/translated.pdb"
got="$("$score" "$tmp/translated.pdb" --terms "$terms")"
if compare "$reference" "$got"; then ok "all terms within tolerance"; else bad "translation changed a score"; fi

# 2. Rotation invariance. 90 degrees about z only permutes and negates coordinates, so
#    it is exact in floating point -- any change in a score is the method, not rounding.
echo
echo "test 2: rotation invariance (90 deg about z)"
awk -v mode=rotz90 -f "$root/tests/transform_pdb.awk" "$pdb" > "$tmp/rotated.pdb"
got="$("$score" "$tmp/rotated.pdb" --terms "$terms")"
if compare "$reference" "$got"; then ok "all terms within tolerance"; else bad "rotation changed a score beyond tolerance"; fi

# 3. An unregistered name must be a clean error, not a crash or a silent zero.
echo
echo "test 3: unknown term name"
if out="$("$score" "$pdb" --terms nonsense 2>&1)"; then
    bad "exit status 0 for an unknown term"
elif echo "$out" | grep -q 'no scoring term named "nonsense"'; then
    ok "clear error, non-zero exit"
else
    bad "non-zero exit but no clear message"; echo "$out" | sed 's/^/        /'
fi

# 4. A missing file must be an error too, not an empty structure quietly scoring 0.
echo
echo "test 4: missing input file"
if "$score" "$tmp/does_not_exist.pdb" --terms contact_count >/dev/null 2>&1; then
    bad "exit status 0 for a missing file"
else
    ok "non-zero exit"
fi

# 5. Whitespace-splitting a PDB instead of reading fixed columns is the classic bug in
#    this program. 1UBQ has a chain ID; this copy blanks column 22 so that a
#    >>-splitting parser silently shifts residue name into residue number and every
#    coordinate one field left. A fixed-column reader is unmoved.
echo
echo "test 5: fixed-column parsing (chain ID removed)"
awk '/^ATOM  / { print substr($0,1,21) " " substr($0,23) ; next } { print }' "$pdb" > "$tmp/nochain.pdb"
got="$("$score" "$tmp/nochain.pdb" --terms "$terms")"
if compare "$reference" "$got"; then ok "scores unchanged without a chain ID"; else bad "parser depends on the chain ID column"; fi

echo
if [ "$fail" -eq 0 ]; then echo "all checks passed"; else echo "some checks FAILED"; fi
exit "$fail"
