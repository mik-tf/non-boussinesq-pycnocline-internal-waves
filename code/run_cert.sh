#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="${1:-$HERE/../results}"
mkdir -p "$OUT_DIR"
WORK_DIR="$OUT_DIR/.c99_build"
mkdir -p "$WORK_DIR"
trap 'rm -rf "$WORK_DIR"' EXIT

CFLAGS_BASE="-std=c99 -Wall -Wextra -Werror -frounding-math -ffp-contract=off -mno-fma -fno-builtin"

gcc $CFLAGS_BASE -O0 "$HERE/pycnocline_cert.c" -lm -o "$WORK_DIR/cert_o0"
gcc $CFLAGS_BASE -O2 "$HERE/pycnocline_cert.c" -lm -o "$WORK_DIR/cert_o2"
gcc $CFLAGS_BASE -O1 -fsanitize=undefined -fno-sanitize-recover=all "$HERE/pycnocline_cert.c" -lm -o "$WORK_DIR/cert_ubsan"

# Verify zero hardware FMA and zero libm transcendental/sqrt calls
fma_o0="$(objdump -d "$WORK_DIR/cert_o0" | grep -ciE '\bv?fn?m(add|sub)' || true)"
fma_o2="$(objdump -d "$WORK_DIR/cert_o2" | grep -ciE '\bv?fn?m(add|sub)' || true)"
if [ "$fma_o0" -ne 0 ] || [ "$fma_o2" -ne 0 ]; then
    echo "FAIL: FMA instruction detected (O0=$fma_o0, O2=$fma_o2)" >&2
    exit 1
fi
bad_sym="$(nm -u "$WORK_DIR/cert_o2" | grep -E '\b(sqrt|pow|exp|log|sin|cos|tan|tanh|cosh|sinh|fma)\b' || true)"
if [ -n "$bad_sym" ]; then
    echo "FAIL: forbidden libm math function imported: $bad_sym" >&2
    exit 1
fi

"$WORK_DIR/cert_o0" > "$WORK_DIR/out_o0.txt"
"$WORK_DIR/cert_o2" > "$WORK_DIR/out_o2.txt"
"$WORK_DIR/cert_ubsan" > "$WORK_DIR/out_ubsan.txt"

h_o0="$(sha256sum "$WORK_DIR/out_o0.txt" | awk '{print $1}')"
h_o2="$(sha256sum "$WORK_DIR/out_o2.txt" | awk '{print $1}')"
h_ub="$(sha256sum "$WORK_DIR/out_ubsan.txt" | awk '{print $1}')"

if [ "$h_o0" != "$h_o2" ] || [ "$h_o0" != "$h_ub" ]; then
    echo "FAIL: O0 vs O2 or UBSan output mismatch ($h_o0 vs $h_o2 vs $h_ub)" >&2
    exit 1
fi

"$WORK_DIR/cert_o0" --selftest > "$WORK_DIR/selftest_o0.txt"
"$WORK_DIR/cert_o2" --selftest > "$WORK_DIR/selftest_o2.txt"
"$WORK_DIR/cert_ubsan" --selftest > "$WORK_DIR/selftest_ubsan.txt"

hs_o0="$(sha256sum "$WORK_DIR/selftest_o0.txt" | awk '{print $1}')"
hs_o2="$(sha256sum "$WORK_DIR/selftest_o2.txt" | awk '{print $1}')"
hs_ub="$(sha256sum "$WORK_DIR/selftest_ubsan.txt" | awk '{print $1}')"
if [ "$hs_o0" != "$hs_o2" ] || [ "$hs_o0" != "$hs_ub" ]; then
    echo "FAIL: selftest O0 vs O2 or UBSan ($hs_o0 vs $hs_o2 vs $hs_ub)" >&2
    exit 1
fi

{
    cat "$WORK_DIR/out_o2.txt"
    echo "---"
    cat "$WORK_DIR/selftest_o2.txt"
    echo "---"
    echo "compiler: $(gcc --version | head -n 1)"
    echo "FMA=0 (O0=0, O2=0)"
    echo "libm_transcendental_sqrt=0 (fesetround only)"
    echo "-O0 == -O2 == UBSan (sha256: $h_o0)"
    echo "selftest -O0 == -O2 == UBSan (sha256: $hs_o0)"
} > "$OUT_DIR/c99_cert.txt"

cat "$OUT_DIR/c99_cert.txt"
