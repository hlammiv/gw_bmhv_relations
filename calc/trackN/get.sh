#!/bin/bash
# usage: get.sh id [id ...] ; downloads arXiv e-print source into dl/<id_with_slash_replaced>/ and unpacks as data
base=/home/hlamm/Desktop/Ideas/contin_gw/calc/trackN/dl
for id in "$@"; do
  d="$base/${id//\//-}"
  if [ -d "$d" ]; then echo "have $id"; continue; fi
  mkdir -p "$d"
  curl -sL -A "litsweep/1.0" -o "$d/src.bin" "https://export.arxiv.org/e-print/$id"
  t=$(file -b "$d/src.bin")
  case "$t" in
    gzip*) if gzip -dc "$d/src.bin" | tar -tf - >/dev/null 2>&1; then mkdir "$d/src"; gzip -dc "$d/src.bin" | tar -xf - -C "$d/src" --no-same-owner --no-same-permissions 2>/dev/null; else gzip -dc "$d/src.bin" > "$d/main.tex"; fi;;
    PDF*) mv "$d/src.bin" "$d/paper.pdf";;
    *tar*) mkdir "$d/src"; tar -xf "$d/src.bin" -C "$d/src" --no-same-owner;;
    *) cp "$d/src.bin" "$d/main.tex";;
  esac
  echo "$id: $t -> $(ls $d | tr '\n' ' ')"
  sleep 3
done
