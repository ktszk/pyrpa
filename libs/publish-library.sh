#!/bin/sh
# Publish a completed build without exposing a partially copied library to Python.
set -eu
cmp -s "$1" "$2" && exit 0
tmp=$(mktemp "$2.XXXXXX")
trap 'rm -f "$tmp"' EXIT
cp -p "$1" "$tmp"
mv -f "$tmp" "$2"
