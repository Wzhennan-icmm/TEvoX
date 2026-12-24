#!/bin/bash
# Download only RefSeq translated CDS files with joined genomic coordinates.
set -eu
s=$(dirname "$0")
mkdir -p "$1"
while read -r species assembly; do
    [[ "$species" != species ]] || continue
    [[ "$assembly" =~ ^GCF_[0-9]{9}\.[0-9]+_[A-Za-z0-9_.-]+$ && "$species" =~ ^[a-z]+$ ]] || exit 1
    base="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/${assembly:4:3}/${assembly:7:3}/${assembly:10:3}/$assembly"
    filename="${assembly}_translated_cds.faa.gz"
    dst="$1/$filename"
    echo "$species $assembly"
    if ! [[ -s "$1/$species.md5" ]]; then
        curl -fLsS --max-time 30 --retry 1 "$base/md5checksums.txt" -o "$1/$species.md5" || continue
    fi
    digest=$(awk -v f="./$filename" '$2 == f {print $1}' "$1/$species.md5")
    [[ "$digest" =~ ^[0-9a-f]{32}$ ]] || continue
    if ! [[ -f "$dst" ]]; then
        curl -fLsS --max-time 70 --retry 1 "$base/$filename" -o "$dst.part" || continue
        echo "$digest  $dst.part" | md5sum -c -
        mv "$dst.part" "$dst"
    fi
    echo "$digest  $dst" | md5sum -c -
done < "$s/models.tsv"
# Missing downloads and changed annotation snapshots must fail the run.
manifest=$(cd "$s" && pwd)/models.sha256
(cd "$1" && sha256sum --check "$manifest")
