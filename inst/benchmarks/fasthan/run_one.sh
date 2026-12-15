#!/bin/bash
# usage: run_one.sh dataset_prefix out_dir tool threads timeout_s [tcsR_limit]
# tool: tcsR | original_tcs | modified_tcs ; appends to out_dir/timings.csv
HERE=$(cd "$(dirname "$0")" && pwd)
FASTHAN=${FASTHAN:-fastHapNetwork}   # path to the fastHaN binary
d=$1; o=$2; tool=$3; th=$4; to=$5; lim=${6:-auto}
name=$(basename $d)
mkdir -p $o
if [ "$tool" = tcsR ]; then
  tag=${name}_tcsR
  cmd="Rscript $HERE/run_tcsr.R $d.fasta $o/$tag fifth $lim"
else
  tag=${name}_${tool}_t$th
  cmd="$FASTHAN $tool -i $d.phy -t $th -o $o/$tag"
fi
/usr/bin/time -f "%e %M" -o $o/$tag.time timeout $to $cmd > $o/$tag.log 2>&1
st=$?
read wall rss < <(tail -1 $o/$tag.time)
echo "$name,$tool,$th,$wall,$rss,$st" >> $o/timings.csv
echo "$name $tool t$th: ${wall}s ${rss}KB status $st"
