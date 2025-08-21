#!/bin/bash

for file in ./dataset/GKD-b/*.txt; do
    echo $file
    python ./scripts/check_Euclidean.py "$file"    
done
for file in ./dataset/GKD-b_noise/*.txt; do
    echo $file
    python ./scripts/check_Euclidean.py "$file"    
done

