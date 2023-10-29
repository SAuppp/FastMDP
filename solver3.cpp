#include <bits/stdc++.h>
using namespace std;

int n;
int m;
vector<vector<double>> mat;

double start_time;
vector<int> best;
double lb;
uint64_t node_explored = 0;

double tol = 1e-5;

vector<int> order;
vector<int> index_reordered;

vector<vector<vector<double>>> z_unsel_table;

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

vector<int> getBranches(const vector<int>& C, const vector<int>& S) {
    vector<int> P;
    vector<int> B;

    int k = m - C.size();

    double C_weight = 0.0;
    for (int i = 0; i < C.size(); i++) {
        for (int j = i + 1; j < C.size(); j++) {
            C_weight += mat[C[i]][C[j]];
        }
    }

    vector<double> vertex_weight(n);
    for (int v : S) {
        double sum = 0.0;
        for (int u : C) {
            sum += mat[u][v];
        }
        vertex_weight[v] = sum;
    }

    // 先加入 k - 1 个
    for (int i = 0; i < k - 1; i++) {
        int v = S[i];
        P.push_back(v);
    }

    for (int i = k - 1; i < S.size(); i++) {
        int v_star = S[i];

        vector<double> sigma(P.size());
        for (int j = 0; j < P.size(); j++) {
            int v = P[j];
            // if (z_unsel_table[k - 1][v_star][v] < 0.0) {
            //     vector<double> d_unsel;
            //     for (int s = 0; s < index_reordered[v_star]; s++) {
            //         int u = order[s];
            //         if (u == v) continue;
            //         d_unsel.push_back(mat[u][v]);
            //     }
            //     // nth_element(d_unsel.begin(), d_unsel.end() - (k - 2),
            //     // d_unsel.end());
            //     sort(d_unsel.begin(), d_unsel.end());
            //     double z_unsel = 0.0;
            //     for (int i = 0; i < k - 2; i++) {
            //         z_unsel += d_unsel[d_unsel.size() - 1 - i];
            //     }
            //     z_unsel_table[k - 1][v_star][v] = 0.5 * z_unsel;
            // }
            // assert(index_reordered[v] < index_reordered[v_star]);
            // assert(k - 1 <= index_reordered[v_star]);
            // assert(z_unsel_table[v][v_star][k - 1] >= 0.0);
            sigma[j] = vertex_weight[v] + mat[v_star][v] +
                       z_unsel_table[v][v_star][k - 1];
        }

        nth_element(sigma.begin(), sigma.end() - (k - 1), sigma.end());

        double upper = C_weight + vertex_weight[v_star];
        for (int j = 0; j < k - 1; j++) {
            upper += sigma[P.size() - 1 - j];
        }

        if (upper <= lb) {
            P.push_back(v_star);
        } else {
            B.push_back(v_star);
        }
    }

    return B;
}

void search(vector<int>& C, vector<int> S) {
    node_explored++;

    // k 为还需要加入的点的个数
    int k = m - C.size();

    if (k == 0) {
        double current_obj = get_obj(C);
        if (current_obj > lb) {
            lb = current_obj;
            best = C;
            printf("time: %.2f, node: %lu, lb: %.3f\n", time(), node_explored,
                   lb);
            fflush(stdout);
        }

        return;
    }

    // 对应的子问题下不存在可行解
    if (k > S.size()) return;

    vector<int> B = getBranches(C, S);

    // todo: sort B
    reverse(B.begin(), B.end());

    for (int v : B) {
        C.push_back(v);
        S.erase(find(S.begin(), S.end(), v));
        search(C, S);
        C.pop_back();
    }
}

vector<int> reorder() {
    vector<double> d_max(n);
    for (int i = 0; i < n; i++) {
        vector<double> dis;
        for (int j = 0; j < n; j++) {
            if (j == i) continue;
            dis.push_back(mat[i][j]);
        }
        sort(dis.begin(), dis.end());
        double d_max_sum = 0.0;
        for (int j = 0; j < m - 1; j++) {
            d_max_sum += dis[dis.size() - 1 - j];
        }
        d_max[i] = d_max_sum;
    }

    vector<int> S(n);
    iota(S.begin(), S.end(), 0);
    sort(S.begin(), S.end(), [&](int i, int j) { return d_max[i] < d_max[j]; });

    return S;
}

void fill_table() {
    for (int i = 0; i < n; i++) {
        int u = order[i];
        vector<double> d_unsel;
        for (int j = 0; j < i; j++) {
            int v = order[j];
            d_unsel.push_back(mat[u][v]);
        }
        sort(d_unsel.begin(), d_unsel.end());
        for (int j = i + 1; j < n; j++) {
            int v = order[j];
            double d = (v == u) ? 0.0 : mat[u][order[j - 1]];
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

            for (int i = 0; i < d_unsel.size() - 1; i++) {
                assert(d_unsel[i] <= d_unsel[i + 1]);
            }

            double sum = 0.0;
            z_unsel_table[u][v][0] = 0.0;
            z_unsel_table[u][v][1] = 0.0;
            for (int k = 2; k <= min(m, j); k++) {
                sum += d_unsel[d_unsel.size() - (k - 1)];
                z_unsel_table[u][v][k] = 0.5 * sum;
            }
        }
    }
}

void start_search() {
    z_unsel_table.resize(n, vector<vector<double>>(n, vector<double>(n, -1.0)));
    vector<int> C;
    // vector<int> S(n);
    // iota(S.begin(), S.end(), 0);
    vector<int> S = reorder();
    order = S;
    index_reordered.resize(n);
    for (int i = 0; i < n; i++) {
        index_reordered[order[i]] = i;
    }
    fill_table();
    search(C, S);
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
    printf("node explored: %lu\n", node_explored);
    printf("opt: %f\n", lb);

    validate(best, lb);

    return 0;
}
