ilp: ilp.cpp
	g++ -O3 -o ilp ilp.cpp -I/opt/gurobi951/linux64/include/ -L/opt/gurobi951/linux64/lib/ -lgurobi_c++ -lgurobi95

rma: rma.cpp
	g++ -O3 -o rma rma.cpp
