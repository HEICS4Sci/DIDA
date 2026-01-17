#!/bin/bash

for pid in `pidof $1`
do
    echo host = `hostname`, pid = $pid
    pstack $pid
done