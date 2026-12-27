#!/bin/bash
# Download ESO phase-3 files listed in a CSV (columns star,...,dp_id,...,instrument_name) to DEST/<instrument>/<star>/.
# Restartable: skips files that exist; each file is written as .part and renamed. Gentle: one at a time, 1 s apart.
# usage: eso_download.sh LIST.csv DEST
LIST=$1; DEST=$2; mkdir -p "$DEST"
python3 -I -c "
import csv,sys
r=csv.DictReader(open(sys.argv[1]))
for x in r: print(x['star'], x['instrument_name'], x['dp_id'])" "$LIST" | while read star inst id; do
  d="$DEST/$inst/$star"; f="$d/$id.fits"; mkdir -p "$d"
  [ -s "$f" ] && continue
  if curl -s -f -L --retry 3 --retry-delay 20 --max-time 1800 -o "$f.part" "https://dataportal.eso.org/dataPortal/file/$id"; then
    mv "$f.part" "$f"; echo "ok $inst $star $id $(stat -c %s "$f")"
  else
    rm -f "$f.part"; echo "FAIL $inst $star $id"
  fi
  sleep 1
done
echo "finished $(date)"
