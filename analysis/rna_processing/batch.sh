# batch.sh list jobs : one maprun.py command line per row
cd "$(dirname "$0")"; xargs -P $2 -L 1 sh -c 'timeout 1500 python maprun.py "$@" 2>>../.cache/err.log || echo "FAIL $*"' _ < $1
