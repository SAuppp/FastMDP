#include <bits/stdc++.h>
#include <sys/time.h>
using namespace std;

int n;
int m;
vector<vector<double>> mat;

double tol = 1e-5;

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
    in.close();
    for (int i = 0; i < n; i++) {
        mat[i][i] = -1.0;
    }
}

double get_wall_time() {
    struct timeval time;
    if (gettimeofday(&time, NULL)) {
        //  Handle error
        return 0;
    }
    return (double)time.tv_sec + (double)time.tv_usec * .000001;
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

vector<int> heuristic1() {
    vector<int> C;
    vector<int> S(n);
    iota(S.begin(), S.end(), 0);
    for (int i = 0; i < m; i++) {
        int k = m - C.size();
        int u_selected = -1;
        double max_sigma = -1.0;
        for (int u : S) {
            double vertex_weight = 0;
            for (int v : C) {
                vertex_weight += mat[u][v];
            }
            vector<double> dis;
            for (int v : S) {
                dis.push_back(mat[u][v]);
            }
            double top_k_sum = 0.0;
            sort(dis.begin(), dis.end(), greater<>());
            for (int i = 0; i < k - 1; i++) {
                top_k_sum += dis[i];
            }
            double sigma = vertex_weight + 0.5 * top_k_sum;
            if (sigma > max_sigma) {
                max_sigma = sigma;
                u_selected = u;
            }
        }

        int u = u_selected;
        C.push_back(u);
        S.erase(find(S.begin(), S.end(), u));
    }

    return C;
}

// The D2 method from
// Glover, Fred, Ching-Chung Kuo, and Krishna S. Dhir. "Heuristic algorithms for
// the maximum diversity problem." Journal of information and Optimization
// Sciences 19.1 (1998): 109-132.
vector<int> heuristic2() {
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

vector<int> heuristic3() {
    // eXploring Tabu Search (XTS) from
    // Aringhieri, Roberto, Bruglieri Maurizio, and Cordone Roberto. "Optimal
    // results and tight bounds for the maximum diversity problem." Foundations
    // of Computing and Decision Science 34 (2009): 73-85.

    // select the edge (u, v) with largest weight
    double u_selected = -1;
    double v_selected = -1;
    double max_weight = -1.0;
    for (int u = 0; u < n; u++) {
        for (int v = u + 1; v < n; v++) {
            if (mat[u][v] > max_weight) {
                max_weight = mat[u][v];
                u_selected = u;
                v_selected = v;
            }
        }
    }

    assert(u_selected != -1);
    assert(v_selected != -1);

    vector<int> C;
    C.push_back(u_selected);
    C.push_back(v_selected);
    vector<int> S(n);
    iota(S.begin(), S.end(), 0);
    S.erase(find(S.begin(), S.end(), u_selected));
    S.erase(find(S.begin(), S.end(), v_selected));

    while (C.size() < m) {
        int u_selected = -1;
        double max_contribution = -1.0;
        for (int u : S) {
            double contribution = 0.0;
            for (int v : C) {
                contribution += mat[u][v];
            }
            if (contribution > max_contribution) {
                max_contribution = contribution;
                u_selected = u;
            }
        }
        assert(u_selected != -1);
        int u = u_selected;
        C.push_back(u);
        S.erase(find(S.begin(), S.end(), u));
    }

    double max_obj = get_obj(C);
    vector<int> best = C;

    // tabu search

    vector<int> leave_tabu(n, INT_MIN);
    vector<int> enter_tabu(n, INT_MIN);

    int tenure = 1000;
    int iter = 0;
    while (iter++ < 100000) {
        int u_selected = -1;
        int v_selected = -1;
        double max_delta = -1e10;

        for (int u : C) {
            if (leave_tabu[u] + tenure > iter) {
                continue;
            }

            double u_contribution = 0.0;
            for (int u1 : C) {
                if (u1 == u) continue;
                u_contribution += mat[u][u1];
            }

            for (int v : S) {
                if (enter_tabu[v] + tenure > iter) continue;

                double v_contribution = 0.0;
                for (int u1 : C) {
                    if (u1 == u) continue;
                    v_contribution += mat[u1][v];
                }

                double delta = v_contribution - u_contribution;
                if (delta > max_delta) {
                    max_delta = delta;
                    u_selected = u;
                    v_selected = v;
                }
            }
        }

        if (u_selected == -1) {
            assert(v_selected == -1);
            continue;
        }

        double obj1 = get_obj(C);
        int u = u_selected;
        int v = v_selected;
        C.erase(find(C.begin(), C.end(), u));
        S.erase(find(S.begin(), S.end(), v));
        C.push_back(v);
        S.push_back(u);
        enter_tabu[u] = iter;
        leave_tabu[v] = iter;
        double obj2 = get_obj(C);
        assert(double_eq(obj2 - obj1, max_delta, tol));
        if (obj2 > max_obj) {
            max_obj = obj2;
            best = C;
        }
    }

    return best;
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

    read_instance(path);

    {
        double start_time = get_wall_time();
        auto sol = heuristic1();
        double duration = get_wall_time() - start_time;
        double obj = get_obj(sol);
        validate(sol, obj);
        printf("obj: %f, time: %.3f\n", obj, duration);
    }

    {
        double start_time = get_wall_time();
        auto sol = heuristic2();
        double duration = get_wall_time() - start_time;
        double obj = get_obj(sol);
        validate(sol, obj);
        printf("obj: %f, time: %.3f\n", obj, duration);
    }

    {
        double start_time = get_wall_time();
        auto sol = heuristic3();
        double duration = get_wall_time() - start_time;
        double obj = get_obj(sol);
        validate(sol, obj);
        printf("obj: %f, time: %.3f\n", obj, duration);
    }

    return 0;
}
