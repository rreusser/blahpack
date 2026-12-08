#!/bin/bash
# usage: cmp.sh rounds "variants" n uplo trans layout
R=$1; V=$2; shift 2
for v in $V; do a=(); for r in $(seq $R); do a+=($(node bench1.mjs $v "$@")); done; echo "$* $v med=$(printf "%s\n" "${a[@]}" | sort -g | sed -n "$(( (R+1)/2 ))p") all=$(printf "%s\n" "${a[@]}" | sort -g | tr '\n' ' ')"; done
