#!/bin/bash

for pid in $(pidof "$1"); do
    out="gdb_bt_${1}_pid${pid}_$(hostname).txt"
    echo "Writing $out"
    {
        echo "host=$(hostname) pid=$pid time=$(date)"
        gdb -q -batch \
            -ex "attach $pid" \
            -ex "set pagination off" \
            -ex "thread apply all bt" \
            -ex "detach" \
            -ex "quit"
            # -ex "quit" > gdb.log 2>&1
        echo
    } > "$out" 2>&1
done


# for pid in `pidof $1`
# do
#     echo host = `hostname`, pid = $pid
#     pstack $pid
# done