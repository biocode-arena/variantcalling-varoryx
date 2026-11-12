#!/bin/sh
# Build VarOryx.  Runs inside the copied variantcaller/ directory.
set -e
DIR=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$DIR/bin"
FLAGS="-O3 -std=c++17 -pthread -fno-math-errno"
if [ -n "$CXX" ] && "$CXX" $FLAGS -o "$DIR/bin/varoryx" "$DIR/src/vo.cpp" 2>/dev/null; then
  :
else
  g++ $FLAGS -o "$DIR/bin/varoryx" "$DIR/src/vo.cpp"
fi
echo "varoryx built" >&2
