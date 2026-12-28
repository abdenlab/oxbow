#!/usr/bin/env sh
# Check that each crate depends on the other oxbow crates only as the
# crate plan's graph allows. Cargo enforces imports between crates, so the
# manifests are what is left to check:
#
#   oxbow-kernels  no oxbow crate
#   oxbow-core     no oxbow crate
#   oxbow-formats  oxbow-core, oxbow-kernels
#   oxbow          oxbow-core, oxbow-formats, oxbow-kernels (the facade)
#   oxbow-io       oxbow-core
#
# Prints every forbidden dependency and exits 1 if there is one.
#   scripts/check-layers.sh
set -eu
cd "$(dirname "$0")/../crates"

bad=0
check() { # crate, allowed oxbow dependencies (space-separated)
  deps=$(sed -n '/^\[dependencies\]/,/^\[/p' "$1/Cargo.toml" | grep -oE '^oxbow[a-z-]*' || true)
  for d in $deps; do
    case " $2 " in
      *" $d "*) ;;
      *) echo "forbidden: $1 depends on $d"; bad=1 ;;
    esac
  done
}

check oxbow-kernels ""
check oxbow-core ""
check oxbow-formats "oxbow-core oxbow-kernels"
check oxbow "oxbow-core oxbow-formats oxbow-kernels"
check oxbow-io "oxbow-core"

[ "$bad" = 0 ] && echo "layers: ok"
exit "$bad"
