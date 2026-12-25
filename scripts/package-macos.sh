#!/bin/sh
# Build, test, and package a locally ad-hoc signed macOS command-line tool.
set -eu

usage() {
    cat <<'EOF'
Usage: sh scripts/package-macos.sh [--universal] [--revision LABEL] [--output-dir DIR]

Build and test a native or universal macOS 11.0+ executable, then create a tar.gz
archive and SHA256 file. Default directory: build/macos/packages.
Default label: source commit plus -dirty when needed, or source without Git.
Labels may contain 1-64 letters, digits, dots, underscores, or hyphens.
The package is ad-hoc signed locally, not Developer ID signed or notarized.
EOF
}

fail() { printf 'Error: %s\n' "$*" >&2; exit 1; }
repo=$(CDPATH= cd "$(dirname "$0")/.." && pwd)
universal=no
revision=
output_dir=$repo/build/macos/packages
while [ "$#" -gt 0 ]; do
    case "$1" in
        --universal) universal=yes; shift ;;
        --revision)
            [ "$#" -ge 2 ] || fail '--revision requires a label.'
            revision=$2
            [ -n "$revision" ] || fail '--revision cannot be empty.'
            shift 2
            ;;
        --output-dir)
            [ "$#" -ge 2 ] || fail '--output-dir requires a directory.'
            output_dir=$2
            [ -n "$output_dir" ] || fail '--output-dir cannot be empty.'
            shift 2
            ;;
        --help|-h) usage; exit 0 ;;
        *) usage >&2; exit 2 ;;
    esac
done
if [ -n "$revision" ]; then
    case "$revision" in *[!A-Za-z0-9._-]*) fail 'Invalid revision label.' ;; esac
    [ "${#revision}" -le 64 ] || fail 'Revision label must be at most 64 characters.'
fi

if [ "$universal" = yes ]; then
    sh "$repo/scripts/build-macos.sh" --universal
    build_kind=universal
else
    sh "$repo/scripts/build-macos.sh"
    build_kind=$(uname -m)
fi
build_dir=$repo/build/macos/$build_kind
if [ -z "$revision" ]; then
    revision=$(sed -n 's/^Source revision: //p' "$build_dir/build-info.txt")
fi
case "$revision" in ''|*[!A-Za-z0-9._-]*) fail 'Invalid source revision in build metadata.' ;; esac
[ "${#revision}" -le 64 ] || fail 'Revision label must be at most 64 characters.'
package_name=tevox-$revision-macos-$build_kind
archive_name=$package_name.tar.gz
mkdir -p "$output_dir"
output_dir=$(CDPATH= cd "$output_dir" && pwd)
for target in "$output_dir/$archive_name" "$output_dir/$archive_name.sha256"; do
    if command -v git >/dev/null 2>&1 && git -C "$repo" ls-files --error-unmatch -- "$target" >/dev/null 2>&1; then
        fail "Refusing to overwrite a tracked file: $target"
    fi
    [ ! -L "$target" ] || fail "Refusing to overwrite a symbolic link: $target"
    [ ! -e "$target" ] || [ -f "$target" ] || fail "Output path is not a regular file: $target"
done
work=$(mktemp -d "$output_dir/.package.XXXXXX")
trap 'rm -rf "$work"' 0
trap 'exit 1' 1 2 15
payload=$work/$package_name
mkdir -p "$payload/bin" "$payload/docs" "$payload/examples"
cp "$build_dir/tevox" "$payload/bin/tevox"
chmod 755 "$payload/bin/tevox"
cp "$build_dir/build-info.txt" "$payload/docs/build-info.txt"
cp "$repo/README.md" "$payload/docs/README.md"
cp "$repo/README.md" "$payload/README.md"
for document in "$repo"/docs/*.md; do
    [ ! -f "$document" ] || cp "$document" "$payload/docs/"
done
cp -R "$repo/tests/data/pair" "$payload/examples/pair"
cp -R "$repo/docs/figures" "$payload/docs/figures"
mkdir -p "$payload/tests/data/multi"
cp "$repo/tests/data/multi/tree_demo.tsv.gz" "$payload/tests/data/multi/"
cp "$repo/LICENSE" "$payload/LICENSE"
cp "$repo/scripts/tevox_ancient_scan.cpp" "$payload/tevox_ancient_scan.cpp"
cp "$repo/scripts/tevox_ancestor_scan.cpp" "$payload/tevox_ancestor_scan.cpp"
cp "$repo/scripts/tevox_ultrashort_scan.cpp" "$payload/tevox_ultrashort_scan.cpp"
cp "$repo/scripts/tevox_discover_scan.cpp" "$payload/tevox_discover_scan.cpp"
cp "$repo/scripts/tevox_host_scan.cpp" "$payload/tevox_host_scan.cpp"
cp "$repo/scripts/tevox_continuity_scan.cpp" "$payload/tevox_continuity_scan.cpp"
cp "$repo/scripts/tevox_period_scan.cpp" "$payload/tevox_period_scan.cpp"
install -m 644 "$repo/scripts/tevox_nj.py" "$payload/bin/tevox_nj.py"
install -m 644 "$repo/scripts/tevox_quartets.py" "$payload/bin/tevox_quartets.py"
install -m 644 "$repo/scripts/tevox_compatibility.py" "$payload/bin/tevox_compatibility.py"
install -m 644 "$repo/scripts/tevox_orthology.py" "$payload/bin/tevox_orthology.py"
install -m 644 "$repo/scripts/tevox_chains.py" "$payload/bin/tevox_chains.py"
install -m 644 "$repo/scripts/tevox_anchors.py" "$payload/bin/tevox_anchors.py"
install -m 644 "$repo/scripts/tevox_junctions.py" "$payload/bin/tevox_junctions.py"
install -m 644 "$repo/scripts/tevox_direct.py" "$payload/bin/tevox_direct.py"
install -m 644 "$repo/scripts/tevox_locate.py" "$payload/bin/tevox_locate.py"
install -m 644 "$repo/scripts/tevox_reciprocal.py" "$payload/bin/tevox_reciprocal.py"
install -m 644 "$repo/scripts/tevox_windows.py" "$payload/bin/tevox_windows.py"
install -m 644 "$repo/scripts/tevox_bridge.py" "$payload/bin/tevox_bridge.py"
install -m 644 "$repo/scripts/tevox_bridge_check.py" "$payload/bin/tevox_bridge_check.py"
install -m 644 "$repo/scripts/tevox_remap.py" "$payload/bin/tevox_remap.py"
install -m 644 "$repo/scripts/tevox_multihop.py" "$payload/bin/tevox_multihop.py"
install -m 644 "$repo/scripts/tevox_relic.py" "$payload/bin/tevox_relic.py"
install -m 644 "$repo/scripts/tevox_relay.py" "$payload/bin/tevox_relay.py"
install -m 644 "$repo/scripts/tevox_mosaic.py" "$payload/bin/tevox_mosaic.py"
install -m 644 "$repo/scripts/tevox_structural.py" "$payload/bin/tevox_structural.py"
install -m 644 "$repo/scripts/tevox_reads.py" "$payload/bin/tevox_reads.py"
install -m 644 "$repo/scripts/tevox_transcripts.py" "$payload/bin/tevox_transcripts.py"
install -m 644 "$repo/scripts/tevox_ultrashort.py" "$payload/bin/tevox_ultrashort.py"
for helper in phylo tree distant orthology fragments refine verify remap ancient locate bridge bridge_check multihop relay copy relic ancestor denovo alias concordance mosaic ultrashort origin discover families breakpoint host period continuity replicate structural purify graph nonauto reads mixture reciprocal joint score_audit benchmark export_training split_audit; do
    command_name=$(printf '%s' "$helper" | tr '_' '-')
    install -m 755 "$repo/scripts/tevox_$helper.py" "$payload/bin/tevox-$command_name"
done
cat > "$payload/INSTALL.md" <<'EOF'
# TEvoX for macOS

Requires Python 3.8+ on PATH, macOS 11.0 or newer and an architecture listed in docs/build-info.txt.
Run from this extracted directory:

    ./bin/tevox --help
    ./bin/tevox pair --genome-a A --fasta-a examples/pair/A.fa --te-a examples/pair/A.gff3 \
        --genome-b B --fasta-b examples/pair/B.fa --te-b examples/pair/B.gff3 \
        --paf examples/pair/A_B.paf --flank 20 --candidate-window 10 --output example

Build the optional fragment and ancestral-flank helpers with Apple Clang.

    c++ -O3 -std=c++17 tevox_ancient_scan.cpp -o bin/tevox-ancient-scan
    c++ -O3 -std=c++17 tevox_ancestor_scan.cpp -o bin/tevox-ancestor-scan
    c++ -O3 -std=c++17 tevox_ultrashort_scan.cpp -o bin/tevox-ultrashort-scan
    c++ -O3 -std=c++17 tevox_discover_scan.cpp -o bin/tevox-discover-scan
    c++ -O3 -std=c++17 tevox_host_scan.cpp -o bin/tevox-host-scan
    c++ -O3 -std=c++17 tevox_continuity_scan.cpp -o bin/tevox-continuity-scan
    c++ -O3 -std=c++17 tevox_period_scan.cpp -o bin/tevox-period-scan

Generate a shared-insertion tree from the eight-tip simulation.

    ./bin/tevox-tree --states tests/data/multi/tree_demo.tsv.gz --outgroup S6 --output results/demo

Install for the current user without administrator privileges:

    mkdir -p "$HOME/.local/bin"
    install -m 644 bin/tevox_nj.py "$HOME/.local/bin/"
    install -m 644 bin/tevox_quartets.py "$HOME/.local/bin/"
    install -m 644 bin/tevox_compatibility.py "$HOME/.local/bin/"
    install -m 644 bin/tevox_orthology.py "$HOME/.local/bin/"
    install -m 644 bin/tevox_chains.py "$HOME/.local/bin/"
    install -m 644 bin/tevox_anchors.py "$HOME/.local/bin/"
    install -m 644 bin/tevox_junctions.py "$HOME/.local/bin/"
    install -m 644 bin/tevox_direct.py bin/tevox_multihop.py bin/tevox_relic.py bin/tevox_relay.py bin/tevox_mosaic.py bin/tevox_ultrashort.py bin/tevox_transcripts.py bin/tevox_reads.py bin/tevox_structural.py bin/tevox_remap.py bin/tevox_bridge.py bin/tevox_bridge_check.py bin/tevox_locate.py bin/tevox_reciprocal.py bin/tevox_windows.py "$HOME/.local/bin/"
    install -m 755 bin/tevox bin/tevox-* "$HOME/.local/bin/"
    "$HOME/.local/bin/tevox" --help
    "$HOME/.local/bin/tevox-tree" --help
    "$HOME/.local/bin/tevox-distant" --version
    "$HOME/.local/bin/tevox-orthology" --version
    "$HOME/.local/bin/tevox-fragments" --version
    "$HOME/.local/bin/tevox-refine" --version
    "$HOME/.local/bin/tevox-verify" --version
    "$HOME/.local/bin/tevox-remap" --version
    "$HOME/.local/bin/tevox-ancient" --version
    "$HOME/.local/bin/tevox-locate" --version
    "$HOME/.local/bin/tevox-bridge" --version
    "$HOME/.local/bin/tevox-bridge-check" --version
    "$HOME/.local/bin/tevox-reciprocal" --version
    "$HOME/.local/bin/tevox-multihop" --version
    "$HOME/.local/bin/tevox-relay" --version
    "$HOME/.local/bin/tevox-ancestor" --version
    "$HOME/.local/bin/tevox-denovo" --version
    "$HOME/.local/bin/tevox-alias" --version
    "$HOME/.local/bin/tevox-concordance" --version
    "$HOME/.local/bin/tevox-mosaic" --version
    "$HOME/.local/bin/tevox-ultrashort" --version
    "$HOME/.local/bin/tevox-origin" --version
    "$HOME/.local/bin/tevox-discover" --version
    "$HOME/.local/bin/tevox-breakpoint" --version
    "$HOME/.local/bin/tevox-host" --version
    "$HOME/.local/bin/tevox-continuity" --version
    "$HOME/.local/bin/tevox-replicate" --version
    "$HOME/.local/bin/tevox-structural" --version
    "$HOME/.local/bin/tevox-purify" --version
    "$HOME/.local/bin/tevox-graph" --version
    "$HOME/.local/bin/tevox-nonauto" --version
    "$HOME/.local/bin/tevox-reads" --version
    "$HOME/.local/bin/tevox-mixture" --version
    "$HOME/.local/bin/tevox-period" --version
    "$HOME/.local/bin/tevox-families" --version
    "$HOME/.local/bin/tevox-copy" --version
    "$HOME/.local/bin/tevox-relic" --version
    "$HOME/.local/bin/tevox-joint" --version

For optional distant comparisons, install minimap2 separately and add it
to PATH or pass `--minimap2 /path/to/minimap2` to `tevox-distant`.

Add "$HOME/.local/bin" to PATH if desired.

This executable has an ad-hoc local signature. It is not Developer ID signed
or notarized by Apple; downloading it may trigger Gatekeeper policy. The SHA256
file checks archive integrity, not publisher identity. For distribution that
requires Gatekeeper acceptance, arrange Developer ID signing and notarization.
EOF
COPYFILE_DISABLE=1 tar -czf "$work/$archive_name" -C "$work" "$package_name"
mkdir "$work/extracted"
tar -xzf "$work/$archive_name" -C "$work/extracted"
codesign=$(xcrun --sdk macosx --find codesign)
"$codesign" --verify --strict "$work/extracted/$package_name/bin/tevox"
TEVOX_BIN=$work/extracted/$package_name/bin/tevox bash "$repo/tests/run_tests.sh"
(
    cd "$work"
    shasum -a 256 "$archive_name" > "$archive_name.sha256"
    shasum -a 256 -c "$archive_name.sha256"
)
mv -f "$work/$archive_name" "$output_dir/$archive_name"
mv -f "$work/$archive_name.sha256" "$output_dir/$archive_name.sha256"
printf 'Package: %s\nSHA256: %s\n' "$output_dir/$archive_name" "$output_dir/$archive_name.sha256"
