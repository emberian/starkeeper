#!/usr/bin/env bash
# Build only in the private destination. Reuse MESA's release-matched GYRE and ForUM.
set -euo pipefail
: "${MESA_DIR:?set MESA_DIR and initialize the matching MESA SDK}"
dest=${1:?supply a new GYRE build directory}
mkdir "$dest"
# MESA builds generated preprocessor manifests with a relative path to its
# ForUM headers. Make can use the existing library objects without these
# location-dependent manifests and regenerate them for new sources.
rsync -a --exclude='*.dpp' "$MESA_DIR/gyre/gyre/" "$dest/"
make -C "$dest" -j1 FRONTENDS=yes TOOLS=no IFACES=no FORUM=no SHARED=no \
    FORUM_INC_DIR="$MESA_DIR/include" FORUM_LIB_DIR="$MESA_DIR/lib"
