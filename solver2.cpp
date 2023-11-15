#include <bits/stdc++.h>
#include <sys/time.h>
using namespace std;

#define MAX_N 256

int n;
int m;
vector<vector<double>> mat;

vector<bitset<MAX_N>> bitmap;
vector<vector<int>> v_to_id;
vector<vector<int>> id_to_v;

double start_time;
vector<int> best;
double lb;
uint64_t node_explored = 0;

double tol = 1e-5;

// the weight of current partial clique
double C_weight = 0.0;
vector<double> vertex_weight;
vector<double> top_k_sum;
vector<int> top_k_pos;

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

double time() { return get_wall_time() - start_time; }

vector<int> heuristic() {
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

    // 一开始记录 S 中每个点的 top-k 信息，用于最后恢复
    vector<double> top_k_sum1(n);
    vector<int> top_k_pos1(n);
    for (int u : S) {
        top_k_sum1[u] = top_k_sum[u];
        top_k_pos1[u] = top_k_pos[u];
    }

    vector<double> sigma(n);
    for (int i = 0; i < S.size(); i++) {
        int u = S[i];
        sigma[u] = vertex_weight[u] + 0.5 * top_k_sum[u];
    }

    sort(S.begin(), S.end(), [&](int u, int v) { return sigma[u] > sigma[v]; });

    double upper = C_weight;
    for (int i = 0; i < k - 1; i++) {
        int u = S[i];
        upper += sigma[u];
    }
    int i = 0;
    for (; i < S.size() - (k - 1); i++) {
        int u = S[i];
        upper += sigma[S[i + k - 1]];
        if (upper <= lb) break;

        C.push_back(u);
        C_weight += vertex_weight[u];

        vector<int> S1;
        for (int j = i + 1; j < S.size(); j++) {
            int v = S[j];
            S1.push_back(v);

            bitmap[v][v_to_id[v][u]] = 0;
            if (i == 0) {
                if (v_to_id[v][u] < top_k_pos[v]) {
                    top_k_sum[v] -= mat[v][u];
                } else {
                    int i = top_k_pos[v];
                    top_k_sum[v] -= mat[v][id_to_v[v][i]];
                    i--;
                    while (i >= 0 && bitmap[v][i] == 0) i--;
                    top_k_pos[v] = i;
                }
            } else {
                if (v_to_id[v][u] <= top_k_pos[v]) {
                    int pos = bitmap[v]._Find_next(top_k_pos[v]);
                    top_k_pos[v] = pos;
                    top_k_sum[v] += mat[v][id_to_v[v][pos]] - mat[u][v];
                }
            }

            vertex_weight[v] += mat[u][v];
        }

        search(C, S1);

        C.pop_back();
        C_weight -= vertex_weight[u];
        for (int j = i + 1; j < S.size(); j++) {
            int v = S[j];
            vertex_weight[v] -= mat[u][v];
        }

        upper -= sigma[S[i]];
    }

    for (int j = i - 1; j >= 0; j--) {
        int u = S[j];
        for (int s = j + 1; s < S.size(); s++) {
            int v = S[s];
            bitmap[v][v_to_id[v][u]] = 1;
        }
    }

    for (int u : S) {
        top_k_sum[u] = top_k_sum1[u];
        top_k_pos[u] = top_k_pos1[u];
    }
}

void init() {
    C_weight = 0.0;
    vertex_weight.resize(n, 0.0);
    top_k_sum.resize(n);
    top_k_pos.resize(n);

    bitmap.resize(n, bitset<MAX_N>(n));
    v_to_id.resize(n, vector<int>(n));
    id_to_v.resize(n, vector<int>(n));

    vector<int> order(n);
    iota(order.begin(), order.end(), 0);
    for (int u = 0; u < n; u++) {
        sort(order.begin(), order.end(),
             [&](int v1, int v2) { return mat[u][v1] > mat[u][v2]; });

        id_to_v[u] = order;
        for (int i = 0; i < n; i++) {
            v_to_id[u][order[i]] = i;
        }

        for (int i = 0; i < n; i++) {
            bitmap[u][i] = 1;
        }
    }

    for (int u = 0; u < n; u++) {
        double sum = 0.0;
        for (int i = 0; i < m - 1; i++) {
            sum += mat[u][id_to_v[u][i]];
        }
        top_k_sum[u] = sum;
        top_k_pos[u] = m - 2;
    }
}

void start_search() {
    init();
    vector<int> C;
    vector<int> S(n);
    iota(S.begin(), S.end(), 0);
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

    double heuristic_start = get_wall_time();
    best = heuristic();
    double heuristic_time = get_wall_time() - heuristic_start;
    lb = get_obj(best);
    printf("lb: %f\n", lb);
    printf("heuristic time: %.3f\n", heuristic_time);

    start_time = get_wall_time();
    start_search();
    double search_time = get_wall_time() - start_time;
    printf("search time: %.3f\n", search_time);
    printf("total time: %.3f\n", heuristic_time + search_time);
    printf("node explored: %lu\n", node_explored);
    printf("opt: %f\n", lb);

    validate(best, lb);

    return 0;
}
