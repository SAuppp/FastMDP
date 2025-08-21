#!/bin/bash

for instance in `(ls -1v dataset/GKD-a)`
do
    filename=$(basename "$instance")
    n=$(echo "$filename" | grep -oP '_n\K\d+')
    m=$(echo "$filename" | grep -oP '_m\K\d+')
    p=$(awk "BEGIN {printf \"%.2f\", 100*$m/$n}")

    # check=$(awk "BEGIN {printf \"%.2f\", $n * 0.01 * $p}")
    # echo "n * 0.01 * p = $check ; m = $m ; match = $(awk "BEGIN{if($check==$m) print \"YES\"; else print \"NO\"}")"

    ./bin/ct GKD-a "$filename" GKD-a-ct.txt "$p" 3600
done

for instance in `(ls -1v dataset/GKD-b)`
do
    filename=$(basename "$instance")
    n=$(echo "$filename" | grep -oP '_n\K\d+')
    m=$(echo "$filename" | grep -oP '_m\K\d+')
    p=$(awk "BEGIN {printf \"%.2f\", 100*$m/$n}")

    # check=$(awk "BEGIN {printf \"%.2f\", $n * 0.01 * $p}")
    # echo "n * 0.01 * p = $check ; m = $m ; match = $(awk "BEGIN{if($check==$m) print \"YES\"; else print \"NO\"}")"

    ./bin/ct GKD-b "$filename" GKD-b-ct.txt "$p" 3600
done

for instance in `(ls -1v dataset/GKD-c)`
do
    filename=$(basename "$instance")
    n=$(echo "$filename" | grep -oP '_n\K\d+')
    m=$(echo "$filename" | grep -oP '_m\K\d+')
    p=$(awk "BEGIN {printf \"%.2f\", 100*$m/$n}")

    # check=$(awk "BEGIN {printf \"%.2f\", $n * 0.01 * $p}")
    # echo "n * 0.01 * p = $check ; m = $m ; match = $(awk "BEGIN{if($check==$m) print \"YES\"; else print \"NO\"}")"

    ./bin/ct GKD-c "$filename" GKD-c-ct.txt "$p" 3600
done

for instance in `(ls -1v dataset/SOM-a)`
do
    filename=$(basename "$instance")
    n=$(echo "$filename" | grep -oP '_n\K\d+')
    m=$(echo "$filename" | grep -oP '_m\K\d+')
    p=$(awk "BEGIN {printf \"%.2f\", 100*$m/$n}")

    # check=$(awk "BEGIN {printf \"%.2f\", $n * 0.01 * $p}")
    # echo "n * 0.01 * p = $check ; m = $m ; match = $(awk "BEGIN{if($check==$m) print \"YES\"; else print \"NO\"}")"

    ./bin/ct SOM-a "$filename" SOM-a-ct.txt "$p" 3600
done
