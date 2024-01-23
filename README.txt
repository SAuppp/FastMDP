Fast Exact Algorithms for the Maximum Diversity Problem

This directory includes:
1. FastMDP.cpp: our algorithm FastMDP
2. FastSDR.cpp our algorithm FastSDR
3. BBmax.cpp: our implementation of the BBmax algorithm -- Marti, Rafael, Micael Gallego, and Abraham Duarte. "An exact method for the maximum diversity problem." European Journal of Operational Research 200.1 (2010): 36-44.
4. RMR.cpp: our implementation of the RMR algorithm -- Aringhieri, Roberto, Bruglieri Maurizio, and Cordone Roberto. "Optimal results and tight bounds for the maximum diversity problem." Foundations of Computing and Decision Science 34 (2009): 73-85.
5. lib/libsdp.a: the static library of CSDP6.2.0 -- https://github.com/coin-or/Csdp/releases/tag/releases%2F6.2.0
6. dataset: Due to the size limitation of the supplementary material, we only include part of the dataset. The full dataset is the standard benchmark MDPLIB, which is public and can be downloaded at https://www.uv.es/rmarti/paper/mdp.html


To compile FastMDP, simply type
> make FastMDP

To compile BBmax, simple type
> make BBmax

To compile FastSDR and RMR, first install Intel MKL
>

Aftering installing Intel MKL, to compile FastSDR, type
> make FastSDR
and to compile RMR, type
> make RMR

All the algorithms take the same arguments as follows:
> ./$algorithm$ <instance> [timelimit (seconds)]

For example, try:
> ./FastMDP dataset/GKD-b/GKD-b_21_n100_m10.txt
