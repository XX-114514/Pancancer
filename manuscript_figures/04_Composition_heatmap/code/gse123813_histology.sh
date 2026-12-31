#!/bin/sh
# Library-level histology table read by compute_wide.py. Columns: library object, sample unit, cells, T-cell-sorted cells.
# usage: gse123813_histology.sh cell_ici_atlas_v2_L4_v1_private.tsv.gz > gse123813_histology_private.tsv
zcat "$1" | awk -F'\t' '$2=="GSE123813"{split($1,a,"::");k=a[2]"\t"$7; n[k]++; if($1~/\.tcell_/)t[k]++} END{for(k in n)print k"\t"n[k]"\t"t[k]+0}' | sort
