FastMDP: FastMDP.cpp
	g++ -O3 -o bin/FastMDP FastMDP.cpp

RMR: RMR.cpp
	g++ -O3 -fopenmp -I./include RMR.cpp -o bin/sdp -L./lib -lsdp -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl

BBmax: BBmax.cpp
	g++ -O3 -o bin/BBmax BBmax.cpp

FastSDR: FastSDR.cpp
	g++ -O3 -fopenmp -I./include FastSDR.cpp -o bin/sdp1 -L./lib -lsdp -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl

FastMDP_order: FastMDP_order.cpp
	g++ -O3 -o bin/FastMDP_order FastMDP_order.cpp

FastMDP_upper: FastMDP_upper.cpp
	g++ -O3 -o bin/FastMDP_upper FastMDP_upper.cpp

FastMDP_fast: FastMDP_fast.cpp
	g++ -O3 -o bin/FastMDP_fast FastMDP_fast.cpp
