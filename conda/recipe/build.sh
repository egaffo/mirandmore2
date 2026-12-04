#!/bin/bash
## Install the miR&moRe2 scripts in $PREFIX/share/mirandmore2 and link the
## launcher in $PREFIX/bin. The launcher finds the rest of the tree through
## the link (readlink -f), and puts src/utils on the PATH itself.
set -euo pipefail

target="$PREFIX/share/$PKG_NAME"
mkdir -p "$target" "$PREFIX/bin"
cp -R mirandmore VERSION LICENSE NEWS.md README.md lib src tests "$target/"
## part of the deprecated install_mnm2, not used by the pipeline
rm -f "$target/src/sconstructs/install.py"
ln -s "../share/$PKG_NAME/mirandmore" "$PREFIX/bin/mirandmore"
