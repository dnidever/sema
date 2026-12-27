#!/bin/bash
# Download "SUBDIR URL [FILENAME]" lines to DEST/SUBDIR/ (FILENAME defaults to the URL basename).
# Restartable: skips existing files; writes .part then renames; one at a time, 2 s apart.
# usage: url_download.sh LIST.txt DEST
LIST=$1; DEST=$2
while read sub url name; do
  [ -z "$url" ] && continue
  [ -z "$name" ] && name=$(basename "$url")
  d="$DEST/$sub"; f="$d/$name"; mkdir -p "$d"
  [ -s "$f" ] && continue
  if curl -s -f -L --retry 3 --retry-delay 20 --max-time 3600 -A "Mozilla/5.0" -o "$f.part" "$url"; then
    mv "$f.part" "$f"; echo "ok $sub $name $(stat -c %s "$f")"
  else rm -f "$f.part"; echo "FAIL $sub $url"; fi
  sleep 2
done < "$LIST"
echo "finished $(date)"
