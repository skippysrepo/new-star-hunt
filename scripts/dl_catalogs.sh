#!/bin/bash
# Bulk download positional variable-star catalogs from the CfA VizieR mirror (CDS was degraded on 2026-12-05).
cd "$(dirname "$0")/../raw"
B="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-out.max=unlimited&-oc.form=dec"
get(){ curl -s --max-time 3600 "$B&-source=$1&-out=$2" -o "cat_$3.tsv"; echo "$3 $(grep -vc '^#' cat_$3.tsv)"; }
get B/vsx/vsx "RAJ2000,DEJ2000,Name,Type,Period" vsx &
get I/358/vclassre "RA_ICRS,DE_ICRS,Source,Class" gaiavar &
get J/ApJS/249/18/table2 "RAJ2000,DEJ2000,ID,Per,Type" chen2020 &
get II/366/catv2021 "RAJ2000,DEJ2000,ID,Type,Per" asassn &
get J/AJ/156/241/table4 "RAJ2000,DEJ2000,ATOID" atlas &
wait
