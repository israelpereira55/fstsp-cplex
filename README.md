# fstsp-cplex
FSTSP (Flying Sidekick Traveling Salesman Problem) -- Murray &amp; Chu (2015)  * MILP solved with CPLEX C API from C++

./run.sh

## Compile: 
build-fstsp fstsp.cpp fstsp       # compiles with the right -I/-L/-l flags
./fstsp ./my_instance             # runs the solver

or
g++ -std=c++17 -O2 fstsp.cpp -o fstsp \
    -I"$CPLEX_HOME/cplex/include" \
    -L"$CPLEX_HOME/cplex/lib/x86-64_linux/static_pic" \
    -lcplex -lm -lpthread -ldl

## Compile: 
Possible configurations:
static const double S_L     = 1.0;     // launch service time
static const double S_R     = 1.0;     // retrieval service time
static const double EPSILON = 40.0;    // drone endurance
static const double BIG_M   = 1.0e4;

## Compile: 
Usage examples:
build-fstsp fstsp.cpp fstsp
./fstsp instances/inst_01 --sL 0.5 --sR 1.0 --endurance 30
./fstsp instances/inst_01 --endurance 20 --tilim 600
./fstsp instances/inst_01                           # all defaults