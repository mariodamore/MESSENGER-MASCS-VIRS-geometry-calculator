#!/usr/bin/env bash
# Regenerate the project icons and favicon from the GIMP source.
#
# Usage: scripts/create_logos.sh
#
# Requires ImageMagick with XCF support (built against libgimp).
# Inputs:  scripts/MESSENGER-MASCS-VIRS-geometry-calculator-icon.xcf
# Outputs: images/square_master.png, images/icon-{256,128,64}.png,
#          images/favicon.ico
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
xcf="$repo_root/scripts/MESSENGER-MASCS-VIRS-geometry-calculator-icon.xcf"
images="$repo_root/images"

test -f "$xcf" || { echo "missing $xcf" >&2; exit 1; }
mkdir -p "$images"

# 1. Flatten the XCF to the square master.
magick "$xcf" -background none -layers merge -trim +repage "$images/square_master.png"
# 2. Generate web/README thumbnails.
magick "$images/square_master.png" -resize 256x256 "$images/icon-256.png"
magick "$images/square_master.png" -resize 128x128 "$images/icon-128.png"
magick "$images/square_master.png" -resize 64x64   "$images/icon-64.png"

# 3. Generate a multi-resolution favicon.ico (16, 32, 48 px) directly.
magick "$images/square_master.png" -define icon:auto-resize=48,32,16 "$images/favicon.ico"

echo "wrote icons in $images"
