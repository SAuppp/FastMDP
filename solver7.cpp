#include <bits/stdc++.h>
using namespace std;

int n;
int m;
vector<vector<double>> mat;

vector<vector<double>> d_sorted;
vector<vector<int>> index_sorted;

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

    vector<double> sigma(n);
    vector<int> B;
    vector<int> T;
    vector<bool> removed(n, false);

    // 当剩余顶点小于 k 时，定义 top k 为剩余值之和
    double upper = C_weight;
    while (true) {
        // 找到 sigma 最大的顶点
        int u_selected = -1;
        double max_sigma = -1.0;

        for (int u : S) {
            if (removed[u]) continue;

            double sigma = vertex_weight[u] + top_k_sum[u];

            if (sigma > max_sigma) {
                max_sigma = sigma;
                u_selected = u;
            }
        }

        if (u_selected == -1) {
            assert(T.size() == S.size());
            break;
        }

        int u = u_selected;

        upper += max_sigma;
        sigma[u] = max_sigma;

        if (T.size() >= k - 1 && upper <= lb) {
            // 加上 u 后，T 的最后 k 个的 sigma 之和 + C_weight 不超过上界
            break;
        }

        T.push_back(u);
        removed[u] = true;
        if (T.size() >= k) {
            int v = T[T.size() - k];
            B.push_back(v);
            upper -= sigma[v];
        }

        for (int v : S) {
            if (removed[v]) continue;

            assert(index_sorted[v][u] < d_sorted[v].size());
            d_sorted[v][index_sorted[v][u]] = -1.0;
            if (index_sorted[v][u] <= top_k_pos[v]) {
                int pos = top_k_pos[v] + 1;
                while (d_sorted[v][pos] < 0.0) {
                    pos++;
                    assert(pos < m + n);
                }
                top_k_pos[v] = pos;
                top_k_sum[v] += d_sorted[v][pos] - mat[u][v];
            }
        }
    }

    // recover top-k
    for (int i = T.size() - 1; i >= 0; i--) {
        int u = T[i];
        for (int v = 0; v < n; v++) {
            if (removed[v]) continue;
            d_sorted[v][index_sorted[v][u]] = mat[u][v];
            if (index_sorted[v][u] <= top_k_pos[v]) {
                top_k_sum[v] += mat[u][v] - d_sorted[v][top_k_pos[v]];
                int pos = top_k_pos[v] - 1;
                while (d_sorted[v][pos] < 0.0) pos--;
                top_k_pos[v] = pos;
            }
        }
        removed[u] = false;
    }

    // 目前是 top-(k-1) sum
    // 我们将其修改为 top-(k-2) sum
    for (int u : S) {
        int pos = top_k_pos[u];
        top_k_sum[u] -= d_sorted[u][pos];
        pos--;
        while (pos >= 0 && d_sorted[u][pos] < 0.0) pos--;
        top_k_pos[u] = pos;
    }

    for (int u : B) {
        C.push_back(u);
        C_weight += vertex_weight[u];
        removed[u] = true;

        vector<int> S1;
        for (int v : S) {
            if (removed[v]) continue;
            S1.push_back(v);
            d_sorted[v][index_sorted[v][u]] = -1.0;
            if (index_sorted[v][u] <= top_k_pos[v]) {
                int pos = top_k_pos[v] + 1;
                while (d_sorted[v][pos] < 0.0) pos++;
                top_k_pos[v] = pos;
                top_k_sum[v] += d_sorted[v][pos] - mat[u][v];
            }
            vertex_weight[v] += mat[u][v];
        }

        search(C, S1);

        C.pop_back();
        C_weight -= vertex_weight[u];
        for (int v : S1) {
            vertex_weight[v] -= mat[u][v];
        }
    }

    for (int i = B.size() - 1; i >= 0; i--) {
        int u = B[i];
        for (int v = 0; v < n; v++) {
            if (removed[v]) continue;
            d_sorted[v][index_sorted[v][u]] = mat[u][v];
            if (index_sorted[v][u] <= top_k_pos[v]) {
                top_k_sum[v] += mat[u][v] - d_sorted[v][top_k_pos[v]];
                int pos = top_k_pos[v] - 1;
                while (d_sorted[v][pos] < 0.0) pos--;
                top_k_pos[v] = pos;
            }
        }
        removed[u] = false;
    }

    for (int u : S) {
        int i = top_k_pos[u] + 1;
        while (d_sorted[u][i] < 0.0) i++;
        top_k_pos[u] = i;
        top_k_sum[u] += d_sorted[u][i];
    }
}

void init() {
    C_weight = 0.0;
    vertex_weight.resize(n, 0.0);
    top_k_sum.resize(n);
    top_k_pos.resize(n);

    d_sorted.resize(n, vector<double>(n + m));
    index_sorted.resize(n, vector<int>(n));

    vector<int> order(n);
    iota(order.begin(), order.end(), 0);
    for (int u = 0; u < n; u++) {
        sort(order.begin(), order.end(),
             [&](int v1, int v2) { return mat[u][v1] > mat[u][v2]; });

        auto& index_arr = index_sorted[u];
        for (int i = 0; i < n; i++) {
            index_arr[order[i]] = i;
        }

        // d_arr[index_arr[v]] = mat[u][v]
        auto& d_arr = d_sorted[u];
        for (int i = 0; i < n; i++) {
            d_arr[i] = mat[u][order[i]];
        }
        for (int i = n; i < n + m; i++) {
            d_arr[i] = 0.0;
        }
    }

    for (int u = 0; u < n; u++) {
        double sum = 0.0;
        for (int i = 0; i < m - 1; i++) {
            sum += d_sorted[u][i];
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
