#!/bin/sh
# VarOryx: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
#
# bgzf.py inflates the BGZF blocks of the BAM and streams the raw BAM bytes to
# the caller, which does everything else.
set -e
DIR=$(cd "$(dirname "$0")" && pwd)
BAM=$1
REF=$2
OUT=$3
THREADS=$4

case "$THREADS" in
  '' | *[!0-9]*) THREADS=8 ;;
esac
if [ "$THREADS" -lt 1 ]; then
  THREADS=8
fi

# threads for the zlib inflate pool; the caller gets the rest
if [ "$THREADS" -gt 4 ]; then
  DT=3
elif [ "$THREADS" -gt 2 ]; then
  DT=2
else
  DT=1
fi

if [ ! -x "$DIR/bin/varoryx" ]; then
  sh "$DIR/build.sh"
fi

python3 -I "$DIR/bgzf.py" "$BAM" "$DT" | "$DIR/bin/varoryx" "$REF" "$OUT" "$THREADS"
