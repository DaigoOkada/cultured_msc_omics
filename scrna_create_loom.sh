#!/usr/bin/env bash
# Generate one velocyto loom file per DP1 passage from P6 to P21.
set -euo pipefail

work="."
out="$work/scrna_create_loom"
data="$work/shizui_data_win/DP1_keidai16_RH260418898"
src="$data/BAM"
manifest="./pixi_projects/velocyte/pixi.toml"

mkdir -p "$out"
# Rename chrM to MT in the GTF for velocyto (see https://github.com/velocyto-team/velocyto.py/issues/318).
sed 's/^chrM\t/MT\t/' "$data/genes.gtf" > "$out/genes_MT.gtf"

for p in {6..21}; do
    sample="DP1_P$p"
    pool="OCM$((2 + (p - 6) / 4))_merged"
    [[ -e "$out/$sample.loom" ]] && continue

    pixi run --manifest-path "$manifest" --frozen --no-install \
        velocyto run -e "$sample" -o "$out" \
        -b "$data/Count_matrix/$sample/filtered_feature_bc_matrix/barcodes.tsv.gz" \
        "$src/$pool/$sample.bam" "$out/genes_MT.gtf"
done
