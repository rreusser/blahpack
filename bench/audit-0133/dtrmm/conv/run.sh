# run.sh n combo alpha layout reps
S=/private/tmp/claude-501/s/791664313767/scratchpad/dtrmm
NEW=/Users/rreusser/gh/rreusser/blahpack/lib/blas/dtrmm/lib/base.js
o=(); w=()
for r in $(seq $5); do o+=($(node $S/bench.mjs $S/old-base.js $1 $2 $3 $4)); w+=($(node $S/bench.mjs $NEW $1 $2 $3 $4)); done
mo=$(printf "%s\n" "${o[@]}" | sort -g | sed -n "$(( ($5+1)/2 ))p"); mn=$(printf "%s\n" "${w[@]}" | sort -g | sed -n "$(( ($5+1)/2 ))p")
echo "n=$1 $2 a=$3 $4 old=$mo new=$mn ratio=$(echo "scale=3; $mn/$mo" | bc)"
