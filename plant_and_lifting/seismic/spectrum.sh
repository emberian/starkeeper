#!/usr/bin/env bash
# GYRE_DIR is the GYRE installation, including data/ and bin/gyre.
set -euo pipefail
: "${GYRE_DIR:?set GYRE_DIR}"
input=$(cd "$(dirname "$0")" && pwd)/gyre.in
cd "${1:?supply an evolved model directory}"
test -s final.data.GYRE
test ! -e summary.h5
echo $$ > gyre.pid
exec "$GYRE_DIR/bin/gyre" "$input" > gyre.log 2>&1
