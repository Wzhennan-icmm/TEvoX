#!/bin/sh
# Build and install TEvoX for the current Mac without requiring sudo.
set -eu

usage() {
    cat <<'EOF'
Usage: sh scripts/install-macos.sh [--universal] [--prefix DIRECTORY]

Build and test TEvoX with Apple's tools, then install it into DIRECTORY/bin.
The default installation prefix is $HOME/.local. --universal includes both
Intel and Apple Silicon architectures. No shell profile is modified.
EOF
}

universal=no
prefix=${HOME:?HOME must be set}/.local
while [ "$#" -gt 0 ]; do
    case "$1" in
        --universal) universal=yes; shift ;;
        --prefix)
            if [ "$#" -lt 2 ] || [ -z "$2" ]; then
                printf '%s\n' 'Error: --prefix requires a directory.' >&2
                exit 2
            fi
            prefix=$2
            shift 2
            ;;
        --help|-h) usage; exit 0 ;;
        *) printf 'Error: Unknown option: %s\n' "$1" >&2; usage >&2; exit 2 ;;
    esac
done

if [ "$(uname -s)" != Darwin ]; then
    printf '%s\n' 'Error: This installer requires macOS. Use make install on Linux.' >&2
    exit 1
fi
case "$prefix" in
    /*) ;;
    *) prefix="$(pwd)/$prefix" ;;
esac
repo=$(CDPATH= cd "$(dirname "$0")/.." && pwd)
if [ "$universal" = yes ]; then
    sh "$repo/scripts/build-macos.sh" --universal
    flavor=universal
else
    sh "$repo/scripts/build-macos.sh"
    flavor=$(uname -m)
fi

binary=$repo/build/macos/$flavor/tevox
# Prepare a new executable before replacing an existing installation.
if [ -d "$prefix/bin/tevox" ]; then
    printf 'Error: Installation destination is a directory: %s/bin/tevox\n' "$prefix" >&2
    exit 1
fi
mkdir -p "$prefix/bin"
staged=$(mktemp "$prefix/bin/.tevox-install.XXXXXX")
trap 'rm -f "$staged"' 0
trap 'exit 1' 1 2 15
install -m 755 "$binary" "$staged"
"$staged" --help > /dev/null
mv -f "$staged" "$prefix/bin/tevox"
install -m 644 "$repo/scripts/tevox_nj.py" "$prefix/bin/tevox_nj.py"
install -m 644 "$repo/scripts/tevox_quartets.py" "$prefix/bin/tevox_quartets.py"
install -m 644 "$repo/scripts/tevox_compatibility.py" "$prefix/bin/tevox_compatibility.py"
install -m 644 "$repo/scripts/tevox_orthology.py" "$prefix/bin/tevox_orthology.py"
install -m 644 "$repo/scripts/tevox_chains.py" "$prefix/bin/tevox_chains.py"
install -m 644 "$repo/scripts/tevox_anchors.py" "$prefix/bin/tevox_anchors.py"
install -m 644 "$repo/scripts/tevox_junctions.py" "$prefix/bin/tevox_junctions.py"
install -m 644 "$repo/scripts/tevox_direct.py" "$prefix/bin/tevox_direct.py"
install -m 644 "$repo/scripts/tevox_locate.py" "$prefix/bin/tevox_locate.py"
install -m 644 "$repo/scripts/tevox_reciprocal.py" "$prefix/bin/tevox_reciprocal.py"
install -m 644 "$repo/scripts/tevox_windows.py" "$prefix/bin/tevox_windows.py"
install -m 644 "$repo/scripts/tevox_bridge.py" "$prefix/bin/tevox_bridge.py"
install -m 644 "$repo/scripts/tevox_bridge_check.py" "$prefix/bin/tevox_bridge_check.py"
install -m 644 "$repo/scripts/tevox_remap.py" "$prefix/bin/tevox_remap.py"
install -m 644 "$repo/scripts/tevox_multihop.py" "$prefix/bin/tevox_multihop.py"
install -m 644 "$repo/scripts/tevox_relic.py" "$prefix/bin/tevox_relic.py"
install -m 644 "$repo/scripts/tevox_relay.py" "$prefix/bin/tevox_relay.py"
install -m 644 "$repo/scripts/tevox_mosaic.py" "$prefix/bin/tevox_mosaic.py"
install -m 644 "$repo/scripts/tevox_structural.py" "$prefix/bin/tevox_structural.py"
install -m 644 "$repo/scripts/tevox_reads.py" "$prefix/bin/tevox_reads.py"
install -m 644 "$repo/scripts/tevox_transcripts.py" "$prefix/bin/tevox_transcripts.py"
install -m 644 "$repo/scripts/tevox_ultrashort.py" "$prefix/bin/tevox_ultrashort.py"
for helper in phylo tree distant orthology fragments refine verify remap ancient locate bridge bridge_check multihop relay copy relic ancestor denovo alias concordance mosaic ultrashort origin discover families breakpoint host period continuity replicate structural purify graph nonauto reads mixture reciprocal joint score_audit benchmark export_training split_audit; do
    command_name=$(printf '%s' "$helper" | tr '_' '-')
    install -m 755 "$repo/scripts/tevox_$helper.py" "$prefix/bin/tevox-$command_name"
done
printf 'Installed: %s/bin/tevox\n'  "$prefix"
printf 'Add %s/bin to PATH if needed.\n' "$prefix"
printf 'Optional ancient-fragment scanner build command\n  c++ -std=c++17 -O3 "%s/scripts/tevox_ancient_scan.cpp" -o "%s/bin/tevox-ancient-scan"\n' "$repo" "$prefix"
printf 'Optional ancestral flank aligner build command\n  c++ -std=c++17 -O3 "%s/scripts/tevox_ancestor_scan.cpp" -o "%s/bin/tevox-ancestor-scan"\n' "$repo" "$prefix"
printf 'Optional ultrashort scanner build command\n  c++ -std=c++17 -O3 "%s/scripts/tevox_ultrashort_scan.cpp" -o "%s/bin/tevox-ultrashort-scan"\n' "$repo" "$prefix"
printf 'Optional discover scanner build command\n  c++ -std=c++17 -O3 "%s/scripts/tevox_discover_scan.cpp" -o "%s/bin/tevox-discover-scan"\n' "$repo" "$prefix"
printf 'Optional host scanner build command\n  c++ -std=c++17 -O3 "%s/scripts/tevox_host_scan.cpp" -o "%s/bin/tevox-host-scan"\n' "$repo" "$prefix"
printf 'Optional continuity scanner build command\n  c++ -std=c++17 -O3 "%s/scripts/tevox_continuity_scan.cpp" -o "%s/bin/tevox-continuity-scan"\n' "$repo" "$prefix"
printf 'Optional period scanner build command\n  c++ -std=c++17 -O3 "%s/scripts/tevox_period_scan.cpp" -o "%s/bin/tevox-period-scan"\n' "$repo" "$prefix"
