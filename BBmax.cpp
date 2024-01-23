// MARTÍ, RAFAEL, MICAEL GALLEGO, and ABRAHAM DUARTE. "An exact method for the
// maximum diversity problem." European Journal of Operational Research 200.1
// (2010): 36-44.

#include <bits/stdc++.h>
#include <sys/time.h>
using namespace std;

int n;
int m;
vector<vector<double>> mat;
vector<vector<double>> mat_original;

double start_time;
vector<int> best;
double lb;
uint64_t node_explored = 0;

vector<double> d_max;
vector<double> d_min;

int dominate_work_count = 0;

vector<int> order;

double tol = 1e-5;

vector<vector<vector<double>>> z_unsel_table;

int is_proven_optimal = 1;
int timelimit = 3600;

void read_instance(const string& path) {
    fstream in(path);
    if (!in.is_open()) {
        printf("cannot open [%s]\n", path.c_str());
        exit(0);
    }

    in >> n >> m;
    mat.resize(n, vector<double>(n));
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
    mat_original = mat;
    in.close();
}

double get_wall_time() {
    struct timeval time;
    if (gettimeofday(&time, NULL)) {
        //  Handle error
        return 0;
    }
    return (double)time.tv_sec + (double)time.tv_usec * .000001;
}

double get_obj_original(const vector<int>& sol) {
    assert(sol.size() == m);
    double total_distance = 0.0;
    for (int i = 0; i < m; i++) {
        for (int j = i + 1; j < m; j++) {
            total_distance += mat_original[sol[i]][sol[j]];
        }
    }
    return total_distance;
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

    double obj = get_obj_original(sol);

    if (!double_eq(obj, expected, tol)) {
        printf("obj: %f, expected: %f\n", obj, expected);
        return false;
    }

    return true;
}

double time() { return get_wall_time() - start_time; }

vector<int> heuristic() {
    vector<int> C(n);
    iota(C.begin(), C.end(), 0);

    while (C.size() > m) {
        int u_selected = -1;
        double min_dis_sum = DBL_MAX;

        for (int u : C) {
            double dis_sum = 0.0;
            for (int v : C) {
                if (u == v) continue;
                dis_sum += mat[u][v];
            }
            if (dis_sum < min_dis_sum) {
                min_dis_sum = dis_sum;
                u_selected = u;
            }
        }

        assert(u_selected != -1);
        int u = u_selected;
        C.erase(find(C.begin(), C.end(), u));
    }

    return C;
}

vector<int> restore_solution(const vector<int>& C) {
    vector<int> C1;
    for (int i : C) {
        C1.push_back(order[i]);
    }
    return C1;
}

double upper_bound(const vector<int>& C) {
    double z1 = 0.0;
    int k = m - C.size();
    for (int i = 0; i < C.size(); i++) {
        for (int j = i + 1; j < C.size(); j++) {
            z1 += mat[C[i]][C[j]];
        }
    }

    int start = (k == m) ? 0 : C.back() + 1;

    vector<double> z;
    for (int i = start; i < n; i++) {
        double z_sel = 0.0;
        for (int j : C) {
            z_sel += mat[i][j];
        }
        assert(z_unsel_table[k][start][i] >= 0.0);
        z.push_back(z_sel + z_unsel_table[k][start][i]);
    }

    double upper23 = 0.0;
    sort(z.begin(), z.end(), greater<>());
    for (int i = 0; i < k; i++) {
        upper23 += z[i];
    }

    return z1 + upper23;
}

void search(vector<int>& C) {
    if (time() > timelimit) {
        is_proven_optimal = 0;
        return;
    }

    node_explored++;

    if (C.size() == m) {
        double current_obj = get_obj(C);
        if (current_obj > lb) {
            lb = current_obj;
            best = restore_solution(C);
            printf("time: %.3f, node: %lu, lb: %.3f\n", time(), node_explored,
                   lb);
            fflush(stdout);
        }

        return;
    }

    if (upper_bound(C) <= lb) {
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

void reorder() {
    order.resize(n);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(),
         [&](int i, int j) { return d_max[i] > d_max[j]; });

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            mat[i][j] = mat_original[order[i]][order[j]];
        }
    }

    // update d_max d_min
    vector<double> d_max1(n);
    vector<double> d_min1(n);
    for (int i = 0; i < n; i++) {
        d_max1[i] = d_max[order[i]];
        d_min1[i] = d_min[order[i]];
    }

    d_max = d_max1;
    d_min = d_min1;
}

void fill_table() {
    for (int i = 0; i < n; i++) {
        vector<double> d_unsel;
        for (int j = n - 1; j > i; j--) {
            d_unsel.push_back(mat[i][j]);
        }
        sort(d_unsel.begin(), d_unsel.end());
        for (int j = i; j >= 0; j--) {
            double d = (i == j) ? 0.0 : mat[i][j];
            if (d_unsel.empty() || d >= d_unsel.back()) {
                d_unsel.push_back(d);
            } else {
                d_unsel.push_back(0.0);
                int s = d_unsel.size() - 2;
                for (; s >= 0 && d_unsel[s] > d; s--) {
                    d_unsel[s + 1] = d_unsel[s];
                }
                d_unsel[s + 1] = d;
            }
            double sum = 0.0;
            z_unsel_table[0][j][i] = 0.0;
            z_unsel_table[1][j][i] = 0.0;
            for (int k = 2; k <= min(m, n - j); k++) {
                sum += d_unsel[d_unsel.size() - (k - 1)];
                z_unsel_table[k][j][i] = 0.5 * sum;
            }
        }
    }
}

void start_search() {
    z_unsel_table.resize(n, vector<vector<double>>(n, vector<double>(n, -1.0)));
    compute_d_max_min();
    reorder();
    fill_table();
    vector<int> C;
    search(C);
}

int main(int argc, char** argv) {
    string path;
    if (argc == 2) {
        path = argv[1];
    } else if (argc == 3) {
        path = argv[1];
        timelimit = atoi(argv[2]);
    } else {
        fprintf(stderr, "usage: %s <instance> [timelimit (seconds)]\n",
                argv[0]);
        return 0;
    }

    int start = path.find_last_of('/') + 1;
    int len = path.find('.') - start;
    string instance = path.substr(start, len);

    printf("instance: %s\n", instance.c_str());
    printf("time limit: %d seconds\n", timelimit);

    read_instance(path);

    double heuristic_start = get_wall_time();
    best = heuristic();
    double heuristic_time = get_wall_time() - heuristic_start;
    lb = get_obj_original(best);
    printf("lb: %f\n", lb);
    printf("heuristic time: %.3f\n", heuristic_time);

    start_time = get_wall_time();
    start_search();
    double search_time = get_wall_time() - start_time;
    printf("dominate work count: %d\n", dominate_work_count);
    printf("* instance %s opt %f time %.3f node %lu optimal %d\n",
           instance.c_str(), lb, heuristic_time + search_time, node_explored,
           is_proven_optimal);

    validate(best, lb);

    return 0;
}
