#!/bin/bash
# Usage: ztf_scan_fields.sh <workdir> <python> <scanner> <workers> dir:field [dir:field ...]
# Downloads ZTF DR23 r-band quadrant parquet files for each field, scans for eclipses, deletes the files.
# The next field downloads while the current one is scanned (download is the bottleneck) when the disk
# has room (MIN_FREE_GB, default 150); files already present are kept, so a restarted run does not fetch
# them again; missing files are retried, and no file download starts below MIN_DISK_GB free. A field
# with files still missing is scanned as out/fFFFFFF_part.csv (quadrants are independent) and its
# missing files are listed in missing_FFFFFF.txt. Workers are capped by memory (~1.5 GB each with the
# streamed scanner) and a crashed scan is retried with half the workers.
W=$1; PY=$2; SC=$3; NW=$4; shift 4
mkdir -p $W/parq $W/out; U=https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr23
NDL=${NDL:-10}; MIN_FREE_GB=${MIN_FREE_GB:-150}; MIN_DISK_GB=${MIN_DISK_GB:-40}

done_() { [ -f $W/out/f$1.csv ] || [ -f $W/out/f$1_part.csv ]; }
free_gb() { df -BG --output=avail $W | tail -1 | tr -dc 0-9; }

fetch() {  # fetch dir:field into $W/parq/F (skips existing non-empty files, 3 rounds)
  local dir=${1%%:*} fld=${1##*:} F round
  F=$(printf "%06d" $fld)
  done_ $F && return
  [ -s $W/list_$F.txt ] || curl -s -m 120 "$U/$dir/field$F/" | grep -o "ztf_${F}_zr_c[0-9]*_q[0-9]_dr23.parquet" | sort -u > $W/list_$F.txt
  mkdir -p $W/parq/$F
  for round in 1 2 3; do
    xargs -P $NDL -I{} sh -c "[ -s $W/parq/$F/{} ] || [ \$(df -BG --output=avail $W | tail -1 | tr -dc 0-9) -lt $MIN_DISK_GB ] || { curl -sf -m 3600 -o $W/parq/$F/{}.part $U/$dir/field$F/{} && mv -f $W/parq/$F/{}.part $W/parq/$F/{}; }" < $W/list_$F.txt
    [ $(ls $W/parq/$F/*.parquet 2>/dev/null | wc -l) -ge $(wc -l < $W/list_$F.txt) ] && break
  done
  rm -f $W/parq/$F/*.part
  echo "$(date +%T) field $F downloaded $(ls $W/parq/$F/*.parquet 2>/dev/null | wc -l)/$(wc -l < $W/list_$F.txt) files $(du -sh $W/parq/$F | cut -f1)" >> $W/log.txt
}

scan() {  # scan field F with memory-capped workers; retry with half on crash
  local F=$1 mem nw try o=$W/out/f$1.csv
  if ! ls $W/parq/$F/*.parquet > /dev/null 2>&1; then
    echo "$(date +%T) field $F: no files, skipped" >> $W/log.txt
    return 1
  fi
  if [ $(ls $W/parq/$F/*.parquet | wc -l) -lt $(wc -l < $W/list_$F.txt) ]; then
    o=$W/out/f${F}_part.csv
    comm -23 $W/list_$F.txt <(ls $W/parq/$F/ | grep 'parquet$' | sort) > $W/missing_$F.txt
  fi
  mem=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)
  nw=$(awk -v n=$NW -v m=$mem 'BEGIN {k=int(0.75*m/1.5); if (k<1) k=1; print (k<n?k:n)}')
  for try in 1 2 3; do
    $PY $SC $W/parq/$F/*.parquet --out $o.tmp --workers $nw > $W/scan_$F.log 2>&1 && mv $o.tmp $o
    echo "$(date +%T) field $F scanned (workers $nw) -> $(basename $o): $(tail -1 $W/scan_$F.log)" >> $W/log.txt
    [ -f $o ] && return 0
    nw=$(( nw > 1 ? nw / 2 : 1 ))
  done
  return 1
}

specs=("$@"); n=${#specs[@]}
[ $n -gt 0 ] && fetch "${specs[0]}"
for ((i = 0; i < n; i++)); do
  spec=${specs[$i]}; F=$(printf "%06d" ${spec##*:})
  pf=""
  if [ $((i + 1)) -lt $n ] && [ $(free_gb) -ge $MIN_FREE_GB ]; then fetch "${specs[$((i + 1))]}" & pf=$!; fi
  done_ $F || { fetch "$spec"; scan $F; }
  done_ $F && rm -rf $W/parq/$F
  [ -n "$pf" ] && wait $pf
done
echo "$(date +%T) ALL DONE" >> $W/log.txt
