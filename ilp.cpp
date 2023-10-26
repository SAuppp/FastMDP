#include <bits/stdc++.h>

#include "gurobi_c++.h"

using namespace std;

int n;
int m;
double** mat;

void read_instance(const string& path) {
    fstream in(path);
    if (!in.is_open()) {
        printf("cannot open [%s]\n", path.c_str());
        exit(0);
    }

    in >> n >> m;
    mat = new double*[n];
    for (int i = 0; i < n; i++) {
        mat[i] = new double[n];
    }
    int s, t;
    double d;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            in >> s >> t >> d;
            assert(s == i);
            assert(t == j);
            mat[s][t] = mat[t][s] = d;
        }
    }
    in.close();
}

void release() {
    for (int i = 0; i < n; i++) {
        delete[] mat[i];
    }
    delete[] mat;
}

bool validate(const vector<int>& sol) {
    vector<bool> exists(n, false);
    if (sol.size() != m) {
        printf("solution size is [%d], expected [%d]\n", (int)sol.size(), m);
        return false;
    }

    for (int i : sol) {
        if (!(i >= 0 && i < n)) {
            printf("element [%d] out of range\n", i);
            return false;
        }
        if (exists[i]) {
            printf("element [%d] duplicated\n", i);
            return false;
        }
        exists[i] = true;
    }

    double total_distance = 0.0;
    for (int i = 0; i < m; i++) {
        for (int j = i + 1; j < m; j++) {
            total_distance += mat[sol[i]][sol[j]];
        }
    }
    printf("obj: %f\n", total_distance);

    return true;
}

vector<int> ilp2() {
    GRBEnv* env = new GRBEnv();
    GRBModel model = GRBModel(env);
    // model.set(GRB_DoubleParam_MIPGap, 0.0);
    // model.set(GRB_IntParam_Threads, 1);

    GRBVar* x = new GRBVar[n];
    GRBVar** y = new GRBVar*[n];
    for (int i = 0; i < n; i++) {
        y[i] = new GRBVar[n];
    }

    for (int i = 0; i < n; i++) {
        x[i] = model.addVar(0.0, 1.0, 0.0, GRB_BINARY);
    }
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            y[i][j] = model.addVar(0.0, 1.0, 0.0, GRB_CONTINUOUS);
            // y[i][j] = model.addVar(0.0, GRB_INFINITY, 0.0, GRB_CONTINUOUS);
        }
    }

    GRBLinExpr exp = 0;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            exp += mat[i][j] * y[i][j];
        }
    }
    model.setObjective(exp, GRB_MAXIMIZE);

    exp = 0;
    for (int i = 0; i < n; i++) {
        exp += x[i];
    }
    model.addConstr(exp == m);

    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            model.addConstr(x[i] + x[j] - y[i][j] <= 1);
            model.addConstr(-x[i] + y[i][j] <= 0);
            model.addConstr(-x[j] + y[i][j] <= 0);
        }
    }

    model.optimize();

    vector<int> solution;
    for (int i = 0; i < n; i++) {
        double val = x[i].get(GRB_DoubleAttr_X);
        if (val > 0.5) {
            solution.push_back(i);
        }
    }

    // double obj = model.get(GRB_DoubleAttr_ObjVal);

    delete[] x;
    for (int i = 0; i < n; i++) {
        delete[] y[i];
    }
    delete[] y;

    return solution;
}

vector<int> ilp3() {
    GRBEnv* env = new GRBEnv();
    GRBModel model = GRBModel(env);
    // model.set(GRB_DoubleParam_MIPGap, 0.0);

    GRBVar* x = new GRBVar[n];
    GRBVar* w = new GRBVar[n - 1];

    for (int i = 0; i < n; i++) {
        x[i] = model.addVar(0.0, 1.0, 0.0, GRB_BINARY);
    }
    for (int i = 0; i < n - 1; i++) {
        w[i] = model.addVar(-GRB_INFINITY, GRB_INFINITY, 0.0, GRB_CONTINUOUS);
    }

    GRBLinExpr exp = 0;
    for (int i = 0; i < n - 1; i++) {
        exp += w[i];
    }
    model.setObjective(exp, GRB_MAXIMIZE);

    exp = 0;
    for (int i = 0; i < n; i++) {
        exp += x[i];
    }
    model.addConstr(exp == m);

    for (int i = 0; i < n - 1; i++) {
        double ub = 0;
        double lb = 0;
        exp = 0;
        for (int j = i + 1; j < n; j++) {
            ub += max(0.0, mat[i][j]);
            lb += min(0.0, mat[i][j]);
            exp += mat[i][j] * x[j];
        }
        model.addConstr(-ub * x[i] + w[i] <= 0);
        model.addConstr(-exp + lb * (1 - x[i]) + w[i] <= 0);
    }

    model.optimize();

    vector<int> solution;
    for (int i = 0; i < n; i++) {
        double val = x[i].get(GRB_DoubleAttr_X);
        if (val > 0.5) {
            solution.push_back(i);
        }
    }

    delete[] x;
    delete[] w;

    return solution;
}

int main(int argc, char** argv) {
    string path;
    int method = 2;
    if (argc == 2) {
        path = argv[1];
    } else if (argc == 3) {
        path = argv[1];
        method = atoi(argv[2]);
    } else {
        printf("usage: %s <instance> [ilp method]\n", argv[0]);
        return 0;
    }

    int start = path.find_last_of('/') + 1;
    int len = path.find('.') - start;
    string instance = path.substr(start, len);

    printf("instance: %s\n", instance.c_str());
    printf("method: %d\n", method);

    read_instance(path);

    vector<int> sol;
    if (method == 2) {
        sol = ilp2();
    } else if (method == 3) {
        sol = ilp3();
    } else {
        printf("invalid method: %d\n", method);
        return 0;
    }

    validate(sol);

    release();

    return 0;
}
