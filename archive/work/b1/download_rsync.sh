#!/bin/zsh
set -eu
name="$1"
requested="$2"
expected="$3"
src="rsync://ftp.ebi.ac.uk/${requested#https://ftp.ebi.ac.uk/}"
folder=work/b1/rsync
dest=work/b1/inputs/$name
rsync --partial --contimeout=12 --timeout=95 --progress "$src" "$folder/$name"
actual="$(md5 -q "$folder/$name")"
test "$expected" = "$actual"
mv "$folder/$name" "$dest"
printf '%s\t%s\t%s\t%s\t%s\n' "$name" "$(TZ=Asia/Shanghai date +%F)" "$src" "$actual" "$(stat -f %z "$dest")" > "work/b1/logs/$name.download.tsv"
printf '%s MD5 verified\n' "$name"
