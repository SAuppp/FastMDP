for instance in `(ls -1v dataset/GKD-a)`
do
    filename=$(basename "$instance")
    n=$(echo "$filename" | grep -oP '_n\K\d+')
    m=$(echo "$filename" | grep -oP '_m\K\d+')
    p=$(awk "BEGIN {printf \"%.2f\", 100*$m/$n}")

    # check=$(awk "BEGIN {printf \"%.2f\", $n * 0.01 * $p}")
    # echo "n * 0.01 * p = $check ; m = $m ; match = $(awk "BEGIN{if($check==$m) print \"YES\"; else print \"NO\"}")"

    ./bin/obma GKD-a "$filename" GKD-a-obma.txt "$p" 600
done

for instance in `(ls -1v dataset/GKD-b)`
do
    filename=$(basename "$instance")
    n=$(echo "$filename" | grep -oP '_n\K\d+')
    m=$(echo "$filename" | grep -oP '_m\K\d+')
    p=$(awk "BEGIN {printf \"%.2f\", 100*$m/$n}")

    # check=$(awk "BEGIN {printf \"%.2f\", $n * 0.01 * $p}")
    # echo "n * 0.01 * p = $check ; m = $m ; match = $(awk "BEGIN{if($check==$m) print \"YES\"; else print \"NO\"}")"

    ./bin/obma GKD-b "$filename" GKD-b-obma.txt "$p" 600
done

for instance in `(ls -1v dataset/GKD-b_noise)`
do
    filename=$(basename "$instance")
    n=$(echo "$filename" | grep -oP '_n\K\d+')
    m=$(echo "$filename" | grep -oP '_m\K\d+')
    p=$(awk "BEGIN {printf \"%.2f\", 100*$m/$n}")
    
    # check=$(awk "BEGIN {printf \"%.2f\", $n * 0.01 * $p}")
    # echo "n * 0.01 * p = $check ; m = $m ; match = $(awk "BEGIN{if($check==$m) print \"YES\"; else print \"NO\"}")"

    ./bin/obma GKD-b_noise "$filename" GKD-b_noise-obma.txt "$p" 600
done

for instance in `(ls -1v dataset/SOM-a)`
do
    filename=$(basename "$instance")
    n=$(echo "$filename" | grep -oP '_n\K\d+')
    m=$(echo "$filename" | grep -oP '_m\K\d+')
    p=$(awk "BEGIN {printf \"%.2f\", 100*$m/$n}")

    # check=$(awk "BEGIN {printf \"%.2f\", $n * 0.01 * $p}")
    # echo "n * 0.01 * p = $check ; m = $m ; match = $(awk "BEGIN{if($check==$m) print \"YES\"; else print \"NO\"}")"

    ./bin/obma SOM-a "$filename" SOM-a-obma.txt "$p" 600
done