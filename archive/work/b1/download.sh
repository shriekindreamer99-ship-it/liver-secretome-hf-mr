#!/bin/zsh
set -eu
name="$1"
url="$2"
expected="$3"
target="work/b1/inputs/$name"
if test ! -f "$target"; then
  curl --fail --location --silent --show-error --retry 3 --retry-delay 2 --connect-timeout 20 --max-time 1800 -C - "$url" -o "$target.part"
  actual="$(md5 -q "$target.part")"
  if test "$expected" != "-" && test "$actual" != "$expected"; then
    printf 'MD5 mismatch %s actual=%s expected=%s\n' "$name" "$actual" "$expected" >&2
    exit 5
  fi
  mv "$target.part" "$target"
fi
actual="$(md5 -q "$target")"
if test "$expected" != "-" && test "$actual" != "$expected"; then exit 5; fi
printf '%s\t%s\t%s\t%s\t%s\n' "$name" "$(TZ=Asia/Shanghai date +%F)" "$url" "$actual" "$(stat -f %z "$target")"
