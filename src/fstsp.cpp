/*
 * FSTSP (Flying Sidekick Traveling Salesman Problem) -- Murray & Chu (2015)
 * MILP solved with CPLEX C API from C++.
 *
 * Compile (Linux example):
 *   g++ -std=c++17 -O2 fstsp.cpp -o fstsp \
 *       -I"$CPLEX_HOME/cplex/include" \
 *       -L"$CPLEX_HOME/cplex/lib/x86-64_linux/static_pic" \
 *       -lcplex -lm -lpthread -ldl
 *
 * Usage:
 *   ./fstsp <instance_folder> [options]
 *
 * Options (all optional, override the defaults below):
 *   --sL <val>         drone launch service time        (default 1.0)
 *   --sR <val>         drone retrieval service time     (default 1.0)
 *   --endurance <val>  drone endurance                  (default 40.0)
 *   --bigM <val>       big-M constant                   (default 1e4)
 *   --tilim <val>      CPLEX time limit in seconds      (default: none)
 *
 * Example:
 *   ./fstsp instances/inst_01 --sL 0.5 --sR 0.5 --endurance 30 --tilim 600
 *
 * Expected files inside <instance_folder>:
 *   nodes.csv      -> "id,x,y,flag"   (flag: 0 = drone-eligible, 1 = truck only)
 *                     node id 0       : start depot
 *                     node id (c+1)   : return depot (last id)
 *   tau.csv        -> (c+2) x (c+2) truck travel-time matrix (comma separated)
 *   tauprime.csv   -> (c+2) x (c+2) drone travel-time matrix (comma separated)
 */

#include <ilcplex/cplex.h>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

using std::cerr;
using std::cout;
using std::endl;
using std::get;
using std::map;
using std::pair;
using std::string;
using std::tie;
using std::tuple;
using std::vector;

// ======================================================================
// Default problem parameters (overridable on the command line, see main())
// ======================================================================
static double S_L     = 1.0;     // drone launch service time
static double S_R     = 1.0;     // drone retrieval service time
static double EPSILON = 20.0;    // drone endurance (same units as tauprime)
static double BIG_M   = 1.0e4;   // big-M used throughout the formulation
static double TILIM   = -1.0;    // CPLEX time limit (seconds), <0 = unlimited

// ======================================================================
// Helpers
// ======================================================================
static void die(const string& msg, int st = 0) {
    cerr << "ERROR: " << msg;
    if (st) cerr << " (CPLEX status " << st << ")";
    cerr << endl;
    std::exit(1);
}

static void parseRow(const string& line, vector<double>& out) {
    out.clear();
    std::stringstream ss(line);
    string cell;
    while (std::getline(ss, cell, ',')) {
        while (!cell.empty() &&
               (cell.back() == '\r' || cell.back() == ' ' || cell.back() == '\t'))
            cell.pop_back();
        while (!cell.empty() && (cell.front() == ' ' || cell.front() == '\t'))
            cell.erase(cell.begin());
        if (cell.empty()) continue;
        out.push_back(std::stod(cell));
    }
}

// ======================================================================
// main
// ======================================================================
int main(int argc, char* argv[]) {
    if (argc < 2) {
        cerr << "Usage: " << argv[0]
             << " <instance_folder> [--sL v] [--sR v] [--endurance v] [--bigM v] [--tilim v]"
             << endl;
        return 1;
    }
    const string folder = argv[1];

    // --- parse optional flags (any order) --------------------------
    for (int a = 2; a < argc; ++a) {
        string flag = argv[a];
        if (a + 1 >= argc) die("Missing value for " + flag);
        double v = std::stod(argv[++a]);
        if      (flag == "--sL")        S_L     = v;
        else if (flag == "--sR")        S_R     = v;
        else if (flag == "--endurance") EPSILON = v;
        else if (flag == "--bigM")      BIG_M   = v;
        else if (flag == "--tilim")     TILIM   = v;
        else die("Unknown flag: " + flag);
    }
    cout << "Parameters: s_L=" << S_L
         << "  s_R=" << S_R
         << "  endurance=" << EPSILON
         << "  M=" << BIG_M;
    if (TILIM > 0) cout << "  tilim=" << TILIM;
    cout << endl;

    // -----------------------------------------------------------------
    // 1. READ DATA
    // -----------------------------------------------------------------
    struct Node { int id; double x, y; int flag; };
    vector<Node> nodes;
    {
        std::ifstream fin(folder + "/nodes.csv");
        if (!fin) die("Cannot open " + folder + "/nodes.csv");
        string line;
        while (std::getline(fin, line)) {
            if (line.empty()) continue;
            vector<double> row;
            parseRow(line, row);
            if (row.size() < 4) continue;
            Node n;
            n.id   = static_cast<int>(row[0]);
            n.x    = row[1];
            n.y    = row[2];
            n.flag = static_cast<int>(row[3]);
            nodes.push_back(n);
        }
    }

    const int numNodes = static_cast<int>(nodes.size());   // c + 2
    const int c        = numNodes - 2;                     // # customers
    const int cp1      = c + 1;                            // return depot index

    auto readMatrix = [&](const string& path) {
        vector<vector<double>> M(numNodes, vector<double>(numNodes, 0.0));
        std::ifstream fin(path);
        if (!fin) die("Cannot open " + path);
        string line;
        int i = 0;
        while (std::getline(fin, line) && i < numNodes) {
            if (line.empty()) continue;
            vector<double> row;
            parseRow(line, row);
            for (int j = 0; j < numNodes && j < static_cast<int>(row.size()); ++j)
                M[i][j] = row[j];
            ++i;
        }
        return M;
    };
    const vector<vector<double>> tau  = readMatrix(folder + "/tau.csv");
    const vector<vector<double>> tauP = readMatrix(folder + "/tauprime.csv");

    // Index sets: N = N_+ ∪ {0},  N_0 = N \ {c+1},  N_+ = N \ {0},  C = customers,  C' = C ∪ {c+1}
    vector<int> Nset, Cset, N0set, Npset, Cpset;
    for (int i = 0; i <= cp1; ++i) Nset.push_back(i);
    for (int i = 1; i <= c;   ++i) Cset.push_back(i);
    for (int i = 0; i <= c;   ++i) N0set.push_back(i);
    for (int i = 1; i <= cp1; ++i) Npset.push_back(i);
    Cpset = Cset;
    Cpset.push_back(cp1);

    // -----------------------------------------------------------------
    // 2. BUILD P (set of feasible drone sorties)
    //    (i,j,k): i in N_0, j in C (drone-eligible), k in N_+,
    //             i != j, j != k, i != k,
    //             tau'_ij + tau'_jk <= endurance
    // -----------------------------------------------------------------
    vector<tuple<int,int,int>> P;
    for (int i : N0set) {
        for (int j : Cset) {
            if (j == i) continue;
            if (nodes[j].flag != 0) continue;            // drone cannot serve this customer
            for (int k : Npset) {
                if (k == i || k == j) continue;
                if (tauP[i][j] + tauP[j][k] <= EPSILON + 1e-9)
                    P.emplace_back(i, j, k);
            }
        }
    }
    cout << "Instance: " << numNodes << " nodes (c=" << c
         << "), |P| = " << P.size() << endl;

    // -----------------------------------------------------------------
    // 3. CREATE CPLEX ENV AND LP
    // -----------------------------------------------------------------
    int status = 0;
    CPXENVptr env = CPXopenCPLEX(&status);
    if (!env) die("Could not open CPLEX environment", status);
    CPXsetintparam(env, CPX_PARAM_SCRIND, CPX_ON);

    CPXLPptr lp = CPXcreateprob(env, &status, "FSTSP");
    if (!lp) die("Could not create problem", status);
    CPXchgobjsen(env, lp, CPX_MIN);

    // -----------------------------------------------------------------
    // 4. DECLARE VARIABLES
    // -----------------------------------------------------------------
    map<pair<int,int>, int>      xIdx;   // x_{ij}
    map<tuple<int,int,int>, int> yIdx;   // y_{ijk}
    vector<int>                  tIdx (numNodes, -1);   // t_i
    vector<int>                  tpIdx(numNodes, -1);   // t'_i
    vector<int>                  uIdx (numNodes, -1);   // u_i (only defined for i in N_+)
    map<pair<int,int>, int>      pIdx;   // p_{ij}

    int varCount = 0;
    auto newCol = [&](double obj, double lb, double ub, char ctype,
                      const string& name) {
        char* nm = const_cast<char*>(name.c_str());
        int st = CPXnewcols(env, lp, 1, &obj, &lb, &ub, &ctype, &nm);
        if (st) die("CPXnewcols failed for " + name, st);
        return varCount++;
    };

    // x_{ij}: i in N_0, j in N_+, j != i
    for (int i : N0set)
        for (int j : Npset)
            if (j != i)
                xIdx[{i,j}] = newCol(0.0, 0.0, 1.0, CPX_BINARY,
                                     "x_" + std::to_string(i) + "_" + std::to_string(j));

    // y_{ijk}: (i,j,k) in P
    for (auto& t : P) {
        int i,j,k; tie(i,j,k) = t;
        yIdx[t] = newCol(0.0, 0.0, 1.0, CPX_BINARY,
                         "y_" + std::to_string(i) + "_" +
                         std::to_string(j) + "_" + std::to_string(k));
    }

    // t_i: objective coefficient is 1.0 only for t_{c+1} (makespan)
    for (int i : Nset) {
        const double obj = (i == cp1) ? 1.0 : 0.0;
        tIdx[i] = newCol(obj, 0.0, CPX_INFBOUND, CPX_CONTINUOUS,
                         "t_" + std::to_string(i));
    }

    // t'_i
    for (int i : Nset)
        tpIdx[i] = newCol(0.0, 0.0, CPX_INFBOUND, CPX_CONTINUOUS,
                          "tp_" + std::to_string(i));

    // u_i: only for N_+, 1 <= u_i <= c+2 (MTZ works with continuous u)
    for (int i : Npset)
        uIdx[i] = newCol(0.0, 1.0, static_cast<double>(c + 2),
                         CPX_CONTINUOUS, "u_" + std::to_string(i));

    // p_{ij}: i in N_0, j in C, j != i
    for (int i : N0set)
        for (int j : Cset)
            if (j != i)
                pIdx[{i,j}] = newCol(0.0, 0.0, 1.0, CPX_BINARY,
                                     "p_" + std::to_string(i) + "_" + std::to_string(j));

    // -----------------------------------------------------------------
    // 5. FIX t_0 = 0, t'_0 = 0, p_{0j} = 1 forall j in C
    // -----------------------------------------------------------------
    {
        int idx; char lu = 'B'; double bd;

        idx = tIdx[0];  bd = 0.0;
        CPXchgbds(env, lp, 1, &idx, &lu, &bd);
        idx = tpIdx[0]; bd = 0.0;
        CPXchgbds(env, lp, 1, &idx, &lu, &bd);

        for (int j : Cset) {
            idx = pIdx[{0,j}]; bd = 1.0;
            CPXchgbds(env, lp, 1, &idx, &lu, &bd);
        }
    }

    // -----------------------------------------------------------------
    // 6. ROW-BUILDER HELPER
    // -----------------------------------------------------------------
    auto addRow = [&](const vector<int>& ind, const vector<double>& val,
                      char sense, double rhs) {
        if (ind.empty()) return;
        int beg = 0;
        int nz  = static_cast<int>(ind.size());
        int st = CPXaddrows(env, lp, 0, 1, nz, &rhs, &sense, &beg,
                            ind.data(), val.data(), NULL, NULL);
        if (st) die("CPXaddrows failed", st);
    };

    // =================================================================
    // 7. CONSTRAINTS
    // =================================================================

    // (2) each customer j in C is visited exactly once (truck or drone)
    for (int j : Cset) {
        vector<int> ind; vector<double> val;
        for (int i : N0set) if (i != j) {
            ind.push_back(xIdx[{i,j}]); val.push_back(1.0);
        }
        for (auto& t : P) if (get<1>(t) == j) {
            ind.push_back(yIdx[t]); val.push_back(1.0);
        }
        addRow(ind, val, 'E', 1.0);
    }

    // (3) truck leaves start depot exactly once
    {
        vector<int> ind; vector<double> val;
        for (int j : Npset) { ind.push_back(xIdx[{0,j}]); val.push_back(1.0); }
        addRow(ind, val, 'E', 1.0);
    }

    // (4) truck enters return depot exactly once
    {
        vector<int> ind; vector<double> val;
        for (int i : N0set) { ind.push_back(xIdx[{i,cp1}]); val.push_back(1.0); }
        addRow(ind, val, 'E', 1.0);
    }

    // (5) MTZ subtour elimination for truck
    //     u_i - u_j + 1 <= (c+2)(1 - x_ij)
    //  => u_i - u_j + (c+2) x_ij <= c+1
    for (int i : Cset)
        for (int j : Npset) {
            if (j == i) continue;
            vector<int> ind; vector<double> val;
            ind.push_back(uIdx[i]);       val.push_back( 1.0);
            ind.push_back(uIdx[j]);       val.push_back(-1.0);
            ind.push_back(xIdx[{i,j}]);   val.push_back( static_cast<double>(c + 2));
            addRow(ind, val, 'L', static_cast<double>(c + 1));
        }

    // (6) flow conservation at each customer
    for (int j : Cset) {
        vector<int> ind; vector<double> val;
        for (int i : N0set) if (i != j) {
            ind.push_back(xIdx[{i,j}]); val.push_back( 1.0);
        }
        for (int k : Npset) if (k != j) {
            ind.push_back(xIdx[{j,k}]); val.push_back(-1.0);
        }
        addRow(ind, val, 'E', 0.0);
    }

    // (7) each node launches at most one sortie
    for (int i : N0set) {
        vector<int> ind; vector<double> val;
        for (auto& t : P) if (get<0>(t) == i) {
            ind.push_back(yIdx[t]); val.push_back(1.0);
        }
        if (!ind.empty()) addRow(ind, val, 'L', 1.0);
    }

    // (8) each node receives at most one retrieval
    for (int k : Npset) {
        vector<int> ind; vector<double> val;
        for (auto& t : P) if (get<2>(t) == k) {
            ind.push_back(yIdx[t]); val.push_back(1.0);
        }
        if (!ind.empty()) addRow(ind, val, 'L', 1.0);
    }

    // (9) truck must visit launch and retrieval nodes when sortie selected
    //     2 y_ijk - sum_h x_hi - sum_l x_lk <= 0   (i in C only)
    for (auto& t : P) {
        int i = get<0>(t), k = get<2>(t);
        if (i == 0) continue;                  // only for i in C
        vector<int> ind; vector<double> val;
        ind.push_back(yIdx[t]); val.push_back(2.0);
        for (int h : N0set) if (h != i) {
            ind.push_back(xIdx[{h,i}]); val.push_back(-1.0);
        }
        for (int l : Cset) if (l != k) {
            ind.push_back(xIdx[{l,k}]); val.push_back(-1.0);
        }
        addRow(ind, val, 'L', 0.0);
    }

    // (10) sortie from depot: y_0jk - sum_{h != k} x_hk <= 0
    for (auto& t : P) {
        int i = get<0>(t), k = get<2>(t);
        if (i != 0) continue;
        vector<int> ind; vector<double> val;
        ind.push_back(yIdx[t]); val.push_back(1.0);
        for (int h : N0set) if (h != k) {
            ind.push_back(xIdx[{h,k}]); val.push_back(-1.0);
        }
        addRow(ind, val, 'L', 0.0);
    }

    // (11) drone-sortie ordering:
    //      u_k - u_i >= 1 - (c+2)(1 - sum_j y_ijk)
    //   => u_k - u_i - (c+2) sum_j y_ijk >= -(c+1)
    for (int i : Cset)
        for (int k : Npset) {
            if (k == i) continue;
            vector<tuple<int,int,int>> rel;
            for (auto& t : P)
                if (get<0>(t) == i && get<2>(t) == k) rel.push_back(t);
            if (rel.empty()) continue;
            vector<int> ind; vector<double> val;
            ind.push_back(uIdx[k]); val.push_back( 1.0);
            ind.push_back(uIdx[i]); val.push_back(-1.0);
            for (auto& t : rel) {
                ind.push_back(yIdx[t]);
                val.push_back(-static_cast<double>(c + 2));
            }
            addRow(ind, val, 'G', -static_cast<double>(c + 1));
        }

    // (12)-(13) link t'_i and t_i at launch node i in C:
    //   t'_i - t_i - M * Y >= -M                (12)
    //   t'_i - t_i + M * Y <=  M                (13)
    for (int i : Cset) {
        vector<int> ind1, ind2;
        vector<double> val1, val2;
        ind1.push_back(tpIdx[i]); val1.push_back( 1.0);
        ind1.push_back(tIdx [i]); val1.push_back(-1.0);
        ind2.push_back(tpIdx[i]); val2.push_back( 1.0);
        ind2.push_back(tIdx [i]); val2.push_back(-1.0);
        bool any = false;
        for (auto& t : P) if (get<0>(t) == i) {
            ind1.push_back(yIdx[t]); val1.push_back(-BIG_M);
            ind2.push_back(yIdx[t]); val2.push_back( BIG_M);
            any = true;
        }
        if (any) {
            addRow(ind1, val1, 'G', -BIG_M);
            addRow(ind2, val2, 'L',  BIG_M);
        }
    }

    // (14)-(15) link t'_k and t_k at retrieval node k in N_+
    for (int k : Npset) {
        vector<int> ind1, ind2;
        vector<double> val1, val2;
        ind1.push_back(tpIdx[k]); val1.push_back( 1.0);
        ind1.push_back(tIdx [k]); val1.push_back(-1.0);
        ind2.push_back(tpIdx[k]); val2.push_back( 1.0);
        ind2.push_back(tIdx [k]); val2.push_back(-1.0);
        bool any = false;
        for (auto& t : P) if (get<2>(t) == k) {
            ind1.push_back(yIdx[t]); val1.push_back(-BIG_M);
            ind2.push_back(yIdx[t]); val2.push_back( BIG_M);
            any = true;
        }
        if (any) {
            addRow(ind1, val1, 'G', -BIG_M);
            addRow(ind2, val2, 'L',  BIG_M);
        }
    }

    // (16) truck time propagation:
    //   t_k >= t_h + tau_hk + s_L * (launched at k) + s_R * (retrieved at k) - M(1 - x_hk)
    //  => t_k - t_h - s_L Y1 - s_R Y2 - M x_hk >= tau_hk - M
    for (int h : N0set)
        for (int k : Npset) {
            if (k == h) continue;
            vector<int> ind; vector<double> val;
            ind.push_back(tIdx[k]);     val.push_back( 1.0);
            ind.push_back(tIdx[h]);     val.push_back(-1.0);
            ind.push_back(xIdx[{h,k}]); val.push_back(-BIG_M);
            // Y1: sorties launched at k
            for (auto& t : P) if (get<0>(t) == k) {
                ind.push_back(yIdx[t]); val.push_back(-S_L);
            }
            // Y2: sorties retrieved at k
            for (auto& t : P) if (get<2>(t) == k) {
                ind.push_back(yIdx[t]); val.push_back(-S_R);
            }
            addRow(ind, val, 'G', tau[h][k] - BIG_M);
        }

    // (17) drone flight to customer j (or return depot):
    //   t'_j >= t'_i + tau'_ij - M (1 - sum_k y_ijk)
    //   forall j in C', i in N_0, i != j
    //  => t'_j - t'_i - M * Y >= tau'_ij - M
    for (int j : Cpset)
        for (int i : N0set) {
            if (i == j) continue;
            vector<int> ind; vector<double> val;
            ind.push_back(tpIdx[j]); val.push_back( 1.0);
            ind.push_back(tpIdx[i]); val.push_back(-1.0);
            bool any = false;
            for (auto& t : P)
                if (get<0>(t) == i && get<1>(t) == j) {
                    ind.push_back(yIdx[t]); val.push_back(-BIG_M);
                    any = true;
                }
            if (any)
                addRow(ind, val, 'G', tauP[i][j] - BIG_M);
        }

    // (18) drone return to retrieval node k:
    //   t'_k >= t'_j + tau'_jk + s_R - M (1 - sum_i y_ijk)
    //   forall j in C', k in N_+, k != j
    //  => t'_k - t'_j - M * Y >= tau'_jk + s_R - M
    for (int j : Cpset)
        for (int k : Npset) {
            if (k == j) continue;
            vector<int> ind; vector<double> val;
            ind.push_back(tpIdx[k]); val.push_back( 1.0);
            ind.push_back(tpIdx[j]); val.push_back(-1.0);
            bool any = false;
            for (auto& t : P)
                if (get<1>(t) == j && get<2>(t) == k) {
                    ind.push_back(yIdx[t]); val.push_back(-BIG_M);
                    any = true;
                }
            if (any)
                addRow(ind, val, 'G', tauP[j][k] + S_R - BIG_M);
        }

    // (19) drone endurance:
    //   t'_k - (t'_j - tau'_ij) <= epsilon + M (1 - y_ijk)
    //  => t'_k - t'_j + M y_ijk <= epsilon + M - tau'_ij
    for (auto& t : P) {
        int i = get<0>(t), j = get<1>(t), k = get<2>(t);
        vector<int> ind; vector<double> val;
        ind.push_back(tpIdx[k]); val.push_back( 1.0);
        ind.push_back(tpIdx[j]); val.push_back(-1.0);
        ind.push_back(yIdx[t]);  val.push_back( BIG_M);
        addRow(ind, val, 'L', EPSILON + BIG_M - tauP[i][j]);
    }

    // (20) u_i - u_j >= 1 - (c+2) p_ij
    //   => u_i - u_j + (c+2) p_ij >= 1
    for (int i : Cset)
        for (int j : Cset) {
            if (i == j) continue;
            vector<int> ind; vector<double> val;
            ind.push_back(uIdx[i]);     val.push_back( 1.0);
            ind.push_back(uIdx[j]);     val.push_back(-1.0);
            ind.push_back(pIdx[{i,j}]); val.push_back( static_cast<double>(c + 2));
            addRow(ind, val, 'G', 1.0);
        }

    // (21) u_i - u_j <= -1 + (c+2)(1 - p_ij)
    //   => u_i - u_j + (c+2) p_ij <= c+1
    for (int i : Cset)
        for (int j : Cset) {
            if (i == j) continue;
            vector<int> ind; vector<double> val;
            ind.push_back(uIdx[i]);     val.push_back( 1.0);
            ind.push_back(uIdx[j]);     val.push_back(-1.0);
            ind.push_back(pIdx[{i,j}]); val.push_back( static_cast<double>(c + 2));
            addRow(ind, val, 'L', static_cast<double>(c + 1));
        }

    // (22) p_ij + p_ji = 1   (add only i<j to avoid duplicating)
    for (int i : Cset)
        for (int j : Cset) {
            if (j <= i) continue;
            vector<int> ind; vector<double> val;
            ind.push_back(pIdx[{i,j}]); val.push_back(1.0);
            ind.push_back(pIdx[{j,i}]); val.push_back(1.0);
            addRow(ind, val, 'E', 1.0);
        }

    // (23) drone reuse timing:
    //   t'_l >= t'_k - M (3 - A - B - p_il)
    //    A = sum_{j in C, j!=l, (i,j,k) in P} y_ijk
    //    B = sum_{m in C, m!=l, n in N_+, n!=i, n!=k, (l,m,n) in P} y_lmn
    //   forall i in N_0, k in N_+: k!=i, l in C: l!=i, l!=k
    //  => t'_l - t'_k - M A - M B - M p_il >= -3M
    for (int i : N0set)
        for (int k : Npset) {
            if (k == i) continue;
            // gather A-candidates once per (i,k)
            vector<tuple<int,int,int>> Aall;
            for (auto& t : P)
                if (get<0>(t) == i && get<2>(t) == k) Aall.push_back(t);
            if (Aall.empty()) continue;

            for (int l : Cset) {
                if (l == i || l == k) continue;

                // A: restrict Aall to j != l
                vector<tuple<int,int,int>> Alist;
                for (auto& t : Aall)
                    if (get<1>(t) != l) Alist.push_back(t);

                // B: sorties from l with n != i, n != k
                vector<tuple<int,int,int>> Blist;
                for (auto& t : P) {
                    if (get<0>(t) != l) continue;
                    int n = get<2>(t);
                    if (n == i || n == k) continue;
                    Blist.push_back(t);
                }

                vector<int> ind; vector<double> val;
                ind.push_back(tpIdx[l]); val.push_back( 1.0);
                ind.push_back(tpIdx[k]); val.push_back(-1.0);
                for (auto& t : Alist) {
                    ind.push_back(yIdx[t]); val.push_back(-BIG_M);
                }
                for (auto& t : Blist) {
                    ind.push_back(yIdx[t]); val.push_back(-BIG_M);
                }
                // p_{i,l}: exists for i in N_0, l in C, l != i  (always true here)
                ind.push_back(pIdx[{i,l}]); val.push_back(-BIG_M);

                addRow(ind, val, 'G', -3.0 * BIG_M);
            }
        }

    // -----------------------------------------------------------------
    // 8. SOLVE
    // -----------------------------------------------------------------
    cout << "Rows: " << CPXgetnumrows(env, lp)
         << "  Cols: " << CPXgetnumcols(env, lp) << endl;

    // (Optional) write the LP for debugging
    // CPXwriteprob(env, lp, "fstsp.lp", NULL);

    if (TILIM > 0.0) CPXsetdblparam(env, CPX_PARAM_TILIM, TILIM);

    status = CPXmipopt(env, lp);
    if (status) die("CPXmipopt failed", status);

    const int solstat = CPXgetstat(env, lp);
    char statString[CPXMESSAGEBUFSIZE];
    CPXgetstatstring(env, solstat, statString);
    cout << "\nCPLEX solution status: " << solstat << " (" << statString << ")" << endl;

    double objval = 0.0;
    if (CPXgetobjval(env, lp, &objval) == 0)
        cout << "Objective (makespan t_{c+1}) = " << objval << endl;

    // -----------------------------------------------------------------
    // 9. REPORT SOLUTION
    // -----------------------------------------------------------------
    const int nc = CPXgetnumcols(env, lp);
    vector<double> xsol(nc, 0.0);
    if (CPXgetx(env, lp, xsol.data(), 0, nc - 1) == 0) {

        cout << "\n-- Truck arcs (x_ij = 1) --\n";
        // Build truck tour by following x[0][*]
        int cur = 0;
        for (int step = 0; step <= cp1; ++step) {
            int nxt = -1;
            for (int j : Npset) {
                if (j == cur) continue;
                auto it = xIdx.find({cur, j});
                if (it == xIdx.end()) continue;
                if (xsol[it->second] > 0.5) { nxt = j; break; }
            }
            if (nxt == -1) break;
            cout << "  " << cur << " -> " << nxt
                 << "   (tau = " << tau[cur][nxt] << ")\n";
            if (nxt == cp1) break;
            cur = nxt;
        }

        cout << "\n-- Drone sorties (y_ijk = 1) --\n";
        for (auto& kv : yIdx) {
            if (xsol[kv.second] > 0.5) {
                int i,j,k; tie(i,j,k) = kv.first;
                cout << "  launch " << i << " -> serve " << j
                     << " -> retrieve " << k
                     << "   (flight = " << (tauP[i][j] + tauP[j][k]) << ")\n";
            }
        }

        cout << "\n-- Node arrival times --\n";
        for (int i : Nset) {
            cout << "  node " << i
                 << "  t = "   << xsol[tIdx[i]]
                 << "   t' = " << xsol[tpIdx[i]];
            if (i >= 1) cout << "   u = " << xsol[uIdx[i]];
            cout << "\n";
        }
    } else {
        cout << "No feasible solution to report." << endl;
    }

    // -----------------------------------------------------------------
    // 10. CLEANUP
    // -----------------------------------------------------------------
    if (lp)  CPXfreeprob(env, &lp);
    if (env) CPXcloseCPLEX(&env);
    return 0;
}
