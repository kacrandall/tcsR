#!/bin/bash
# Full benchmark queue; runs serially so timings do not compete for cores.
# usage: FASTHAN=/path/to/fastHapNetwork queue.sh data_dir out_dir
R=$(cd "$(dirname "$0")" && pwd)/run_one.sh
D=$1; O=$2
FH="200 300 400 600 800 1000 2000 3000 4000 5000"
NS="200 500 1000 2000 5000 10000"
series() {  # dir outdir tool threads cap limit sizes...; stops after a timeout
  local dir=$1 out=$2 tool=$3 th=$4 cap=$5 lim=$6; shift 6
  for n in "$@"; do
    $R $dir$n $out $tool $th $cap $lim
    [ "$(tail -1 $out/timings.csv | cut -d, -f6)" = 0 ] || break
  done
}
# A1: PopART-style TCS on fastHaN's own data (masked, no connection limit)
series $D/fhm/T $O/A1 tcsR 1 7200 100000 $FH
series $D/fhm/T $O/A1 modified_tcs 4 3600 x $FH
series $D/fhm/T $O/A1 modified_tcs 1 3600 x $FH
# A2/B: original TCS (gaps as 5th state, fixed TCS 1.21 limit)
series $D/fh/T $O/A2 tcsR 1 7200 73 $FH
series $D/ns/N $O/B tcsR 1 7200 74 $NS
series $D/fh/T $O/A2 original_tcs 4 3600 x 200 400
series $D/ns/N $O/B original_tcs 4 3600 x 200 500
series $D/ns/N $O/B modified_tcs 4 3600 x 1000
echo QUEUE DONE > $O/queue.done
