FastMDP: FastMDP.cpp
	g++ -O3 -o FastMDP FastMDP.cpp

RMR: RMR.cpp
	g++ -O3 -fopenmp -I./include RMR.cpp -o RMR -L./lib -lsdp -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl

BBmax: BBmax.cpp
	g++ -O3 -o BBmax BBmax.cpp

FastSDR: FastSDR.cpp
	g++ -O3 -fopenmp -I./include FastSDR.cpp -o FastSDR -L./lib -lsdp -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl

# ilp: ilp.cpp
# 	g++ -O3 -o ilp ilp.cpp -I/opt/gurobi951/linux64/include/ -L/opt/gurobi951/linux64/lib/ -lgurobi_c++ -lgurobi95

# solver1: solver1.cpp
# 	g++ -O3 -o solver1 solver1.cpp

# solver2: solver2.cpp
# 	g++ -O3 -o solver2 solver2.cpp

# FastMDP_order: FastMDP_order.cpp
# 	g++ -O3 -o FastMDP_order FastMDP_order.cpp

# FastMDP_upper: FastMDP_upper.cpp
# 	g++ -O3 -o FastMDP_upper FastMDP_upper.cpp

# test_bound: test_bound.cpp
# 	g++ -O3 -o test_bound test_bound.cpp

# heuristic: heuristic.cpp
# 	g++ -O3 -o heuristic heuristic.cpp

# solver4: solver4.cpp
# 	g++ -O3 -fopenmp -I./include solver4.cpp -o solver4 -L./lib -lsdp -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl
