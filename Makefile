ilp: ilp.cpp
	g++ -O3 -o ilp ilp.cpp -I/opt/gurobi951/linux64/include/ -L/opt/gurobi951/linux64/lib/ -lgurobi_c++ -lgurobi95

bbmax: bbmax.cpp
	g++ -O3 -o bbmax bbmax.cpp

solver1: solver1.cpp
	g++ -O3 -o solver1 solver1.cpp

solver2: solver2.cpp
	g++ -O3 -o solver2 solver2.cpp

solver3: solver3.cpp
	g++ -O3 -o solver3 solver3.cpp

solver4: solver4.cpp
	g++ -O3 -o solver4 solver4.cpp

solver5: solver5.cpp
	g++ -O3 -o solver5 solver5.cpp

solver6: solver6.cpp
	g++ -O3 -o solver6 solver6.cpp
	
solver7: solver7.cpp
	g++ -O3 -o solver7 solver7.cpp

test_bound: test_bound.cpp
	g++ -O3 -o test_bound test_bound.cpp

sdp: sdp.cpp
	g++ -m64 -march=native -mtune=native -Ofast -fopenmp -DBIT64 -DUSEOPENMP -DSETNUMTHREADS -DUSESIGTERM -DUSEGETTIME -I/home/afkbrb/csdp/Csdp-releases-6.2.0/include sdp.cpp -o sdp -L/home/afkbrb/csdp/Csdp-releases-6.2.0/lib -lsdp -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl

sdp1: sdp1.cpp
	g++ -m64 -march=native -mtune=native -Ofast -fopenmp -DBIT64 -DUSEOPENMP -DSETNUMTHREADS -DUSESIGTERM -DUSEGETTIME -I/home/afkbrb/csdp/Csdp-releases-6.2.0/include sdp1.cpp -o sdp1 -L/home/afkbrb/csdp/Csdp-releases-6.2.0/lib -lsdp -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl

sdp2: sdp2.cpp
	g++ -m64 -march=native -mtune=native -Ofast -fopenmp -DBIT64 -DUSEOPENMP -DSETNUMTHREADS -DUSESIGTERM -DUSEGETTIME -I/home/afkbrb/csdp/Csdp-releases-6.2.0/include sdp2.cpp -o sdp2 -L/home/afkbrb/csdp/Csdp-releases-6.2.0/lib -lsdp -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl

