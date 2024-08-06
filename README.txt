Fast Exact Algorithms for the Maximum Diversity Problem

This directory includes:
1. FastSDR.cpp our algorithm FastSDR
2. FastMDP.cpp: our algorithm FastMDP
3. FastMDP_order.cpp: FastMDP without the dynamic ordering strategy
4. FastMDP_upper.cpp FastMDP without the two-layer upper bounding strategy
5. FastMDP_fast.cpp FastMDP without the fast bound computing strategy
6. BBmax.cpp: our implementation of the BBmax algorithm -- Marti, Rafael, Micael Gallego, and Abraham Duarte. "An exact method for the maximum diversity problem." European Journal of Operational Research 200.1 (2010): 36-44.
7. RMR.cpp: our implementation of the RMR algorithm -- Aringhieri, Roberto, Bruglieri Maurizio, and Cordone Roberto. "Optimal results and tight bounds for the maximum diversity problem." Foundations of Computing and Decision Science 34 (2009): 73-85.
8. lib/libsdp.a: the static library of CSDP6.2.0 -- https://github.com/coin-or/Csdp/releases/tag/releases%2F6.2.0
9. include: header files of CSDP6.2.0
10. dataset: Due to the size limitation of the supplementary material, we only include the GKD-a, GKD-b, and SOM-a instances. The full dataset is the standard benchmark MDPLIB, which is public and can be downloaded at https://www.uv.es/rmarti/paper/mdp.html
11. Makefile

To compile FastMDP, FastMDP_order, FastMDP_upper, and BBmax, simply type
> make $algorithm

For example, try
> make FastMDP

To compile FastSDR and RMR, first install Intel MKL
> sudo apt update
> sudo apt -y install intel-mkl-full

Please visit https://installati.one/install-intel-mkl-full-ubuntu-22-04/ for instructions on installing Intel MKL.

Aftering installing Intel MKL, type
> make $algorithm
to compile the corresponding algorithm, for example, try
> make FastSDR

All the algorithms take the same arguments as follows:
> ./$algorithm <instance> [timelimit (seconds)]

For example, try:
> ./FastMDP dataset/GKD-b/GKD-b_21_n100_m10.txt

Note that the CSDP solver will automatically use all CPUs available. We found that CSDP is faster in single-threading mode than in multi-threading mode, which is possibly due to the cost of synchronization. We recommend testing the algorithms FastSDR and RMR in a Docker container so that we can limit the programs to use only one CPU.
