// MARTÍ, RAFAEL, MICAEL GALLEGO, and ABRAHAM DUARTE. "An exact method for the
// maximum diversity problem." European Journal of Operational Research 200.1
// (2010): 36-44.

#include <bits/stdc++.h>
using namespace std;

int n;
int m;
double** mat;

double start_time;
vector<int> best;
double lb;
int node_explored = 0;

vector<double> d_max;
vector<double> d_min;

int dominate_work_count = 0;

// todo: 根据数据是整数还是浮点数决定 tol
double tol = 1e-5;

vector<vector<vector<double>>> z_unsel_table;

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

double get_obj(const vector<int>& sol) {
    assert(sol.size() == m);
    double total_distance = 0.0;
    for (int i = 0; i < m; i++) {
        for (int j = i + 1; j < m; j++) {
            total_distance += mat[sol[i]][sol[j]];
        }
    }
    return total_distance;
}

bool double_eq(double a, double b, double tol) {
    return abs(a - b) <= abs(b) * tol + tol;
}

bool double_gt(double a, double b, double tol) {
    return (a - b) > abs(b) * tol + tol;
}

bool validate(const vector<int>& sol, double expected) {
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

    double obj = get_obj(sol);

    if (!double_eq(obj, expected, tol)) {
        printf("obj: %f, expected: %f\n", obj, expected);
        return false;
    }

    return true;
}
double time() { return (clock() - start_time) / CLOCKS_PER_SEC; }

vector<int> heuristic() {
    vector<int> sol;
    for (int i = 0; i < m; i++) {
        sol.push_back(i);
    }
    return sol;
}

double upper_bound(const vector<int>& C) {
    double z1 = 0.0;
    int k = C.size();
    for (int i = 0; i < k; i++) {
        for (int j = i + 1; j < k; j++) {
            z1 += mat[C[i]][C[j]];
        }
    }

    int start = (k == 0) ? 0 : C.back() + 1;

    vector<double> z;
    for (int i = start; i < n; i++) {
        double z_sel = 0.0;
        for (int j : C) {
            z_sel += mat[i][j];
        }
        if (z_unsel_table[start][k][i] < 0.0) {
            vector<double> d_unsel;
            for (int j = start; j < n; j++) {
                if (j == i) continue;
                d_unsel.push_back(mat[i][j]);
            }
            sort(d_unsel.begin(), d_unsel.end(), greater<>());
            double z_unsel = 0.0;
            for (int i = 0; i < m - k - 1; i++) {
                z_unsel += d_unsel[i];
            }
            z_unsel_table[start][k][i] = 0.5 * z_unsel;
        }

        z.push_back(z_sel + z_unsel_table[start][k][i]);
    }

    sort(z.begin(), z.end(), greater<>());
    double upper23 = 0.0;
    for (int i = 0; i < m - k; i++) {
        upper23 += z[i];
    }

    return z1 + upper23;
}

void search(vector<int>& C) {
    node_explored++;

    if (C.size() == m) {
        double current_obj = get_obj(C);
        if (current_obj > lb) {
            lb = current_obj;
            best = C;
            printf("time: %.2f, node: %d, lb: %.3f\n", time(), node_explored,
                   lb);
        }

        return;
    }

    if (upper_bound(C) <= lb * (1 - tol)) {
        return;
    }

    if (C.size()) {
        int v = C.back();
        // check if there is an unselected vertex u
        // with d_min[u] >  d_max[v]
        vector<bool> exists(v + 1, false);
        for (int u : C) {
            assert(u <= v);
            exists[u] = true;
        }
        for (int u = 0; u < v; u++) {
            if (!exists[u] && double_gt(d_min[u], d_max[v], tol)) {
                dominate_work_count++;
                return;
            }
        }
    }

    int k = C.size();
    int start = (k == 0) ? 0 : C.back() + 1;

    for (int i = start; i < n - (m - k) + 1; i++) {
        C.push_back(i);
        search(C);
        C.pop_back();
    }
}

void compute_d_max_min() {
    d_max.resize(n);
    d_min.resize(n);
    for (int i = 0; i < n; i++) {
        vector<double> dis;
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            dis.push_back(mat[i][j]);
        }
        sort(dis.begin(), dis.end());
        double d_min_sum = 0.0;
        double d_max_sum = 0.0;
        for (int j = 0; j < m - 1; j++) {
            d_min_sum += dis[j];
            d_max_sum += dis[dis.size() - 1 - j];
        }
        d_min[i] = d_min_sum;
        d_max[i] = d_max_sum;
    }
}

void start_search() {
    // todo: reorder
    z_unsel_table.resize(n, vector<vector<double>>(n, vector<double>(n, -1.0)));
    compute_d_max_min();
    vector<int> C;
    search(C);
}

int main(int argc, char** argv) {
    string path;
    int method = 2;
    if (argc == 2) {
        path = argv[1];
    } else {
        printf("usage: %s <instance>\n", argv[0]);
        return 0;
    }

    int start = path.find_last_of('/') + 1;
    int len = path.find('.') - start;
    string instance = path.substr(start, len);

    printf("instance: %s\n", instance.c_str());
    printf("method: %d\n", method);

    read_instance(path);

    double heuristic_start = clock();
    best = heuristic();
    double heuristic_time = (clock() - start) / CLOCKS_PER_SEC;
    lb = get_obj(best);
    printf("lb: %f\n", lb);
    printf("heuristic time: %.3f\n", heuristic_time);

    start_time = clock();
    start_search();
    double search_time = (clock() - start_time) / CLOCKS_PER_SEC;
    printf("search time: %.3f\n", search_time);
    printf("total time: %.3f\n", heuristic_time + search_time);
    printf("node explored: %d\n", node_explored);
    printf("dominate work count: %d\n", dominate_work_count);
    printf("opt: %f\n", lb);

    validate(best, lb);

    release();

    return 0;
}
