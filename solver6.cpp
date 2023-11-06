#include <bits/stdc++.h>
using namespace std;

int n;
int m;
vector<vector<double>> mat;
vector<vector<double>> rho;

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
    for (int i = 0; i < S.size(); i++) {
        int u = S[i];
        sigma[u] = vertex_weight[u] + top_k_sum[u];
    }

    sort(S.begin(), S.end(), [&](int u, int v) { return sigma[u] > sigma[v]; });

    // 目前是 top-(k-1) sum
    // 我们将其修改为 top-(k-2) sum
    for (int u : S) {
        int i = top_k_pos[u];
        top_k_sum[u] -= d_sorted[u][i];
        i--;
        while (i >= 0 && d_sorted[u][i] < 0.0) i--;
        top_k_pos[u] = i;
    }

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
            d_sorted[v][index_sorted[v][u]] = -1.0;
            if (index_sorted[v][u] <= top_k_pos[v]) {
                int pos = top_k_pos[v] + 1;
                while (d_sorted[v][pos] < 0.0) pos++;
                top_k_pos[v] = pos;
                top_k_sum[v] += d_sorted[v][pos] - rho[v][u];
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
            d_sorted[v][index_sorted[v][u]] = rho[v][u];
            if (index_sorted[v][u] <= top_k_pos[v]) {
                top_k_sum[v] += rho[v][u] - d_sorted[v][top_k_pos[v]];
                int pos = top_k_pos[v] - 1;
                while (d_sorted[v][pos] < 0.0) pos--;
                top_k_pos[v] = pos;
            }
        }
    }

    for (int u : S) {
        int i = top_k_pos[u] + 1;
        while (d_sorted[u][i] < 0.0) i++;
        top_k_pos[u] = i;
        top_k_sum[u] += d_sorted[u][i];
    }
}

void update_rho() {
    int k = m;

    // 依次遍历 sigma 最大的点 v
    // 从 v 的第 k 个位置开始吸收边权
    vector<int> candidate(n);
    iota(candidate.begin(), candidate.end(), 0);

    vector<double> sigma(n);

    while (candidate.size()) {
        // 找到 sigma 最大的那个
        // 先计算 sigma 值
        for (int u : candidate) {
            vector<double> rho1 = rho[u];
            sort(rho1.begin(), rho1.end());
            double sum = 0.0;
            for (int i = 0; i < k - 1; i++) {
                sum += rho1[rho1.size() - 1 - i];
            }
            sigma[u] = sum;
        }
        sort(candidate.begin(), candidate.end(),
             [&](int u, int v) { return sigma[u] < sigma[v]; });

        int u = candidate.back();
        vector<double> rho1 = rho[u];
        sort(rho1.begin(), rho1.end());
        // 找到第 k - 1 大的元素
        double threshold = rho1[rho1.size() - 1 - (k - 2)];
        // printf("%d:", u);
        for (int i = candidate.size() - 2; i >= 0; i--) {
            int v = candidate[i];
            if (rho[u][v] >= threshold) continue;
            // 可以将 rho[u][v] 增加至多到 threshold
            double delta = min(threshold - rho[u][v], rho[v][u]);
            rho[u][v] += delta;
            rho[v][u] -= delta;
            // if (delta > 0.0) {
            // printf(" %.3f", delta);
            // }
        }
        // printf("\n");

        candidate.pop_back();
    }

    for (int u = 0; u < n; u++) {
        rho[u][u] = -1.0;
    }

    for (int u = 0; u < n; u++) {
        for (int v = 0; v < n; v++) {
            if (u == v) continue;
            assert(double_eq(rho[u][v] + rho[v][u], mat[u][v], tol));
        }
    }

    // for (int u = 0; u < n; u++) {
    //     vector<double> rho1 = rho[u];
    //     sort(rho1.begin(), rho1.end());
    //     double sum = 0.0;
    //     for (int i = 0; i < k - 1; i++) {
    //         sum += rho1[rho1.size() - 1 - i];
    //     }
    //     assert(double_eq(sigma[u], sum, tol));
    // }
}

void update_rho1() {
    // 每次选择 sigma 最高的，让它直接吸收后面所有边权
    int k = m;

    // 依次遍历 sigma 最大的点 v
    // 从 v 的第 k 个位置开始吸收边权
    vector<int> candidate(n);
    iota(candidate.begin(), candidate.end(), 0);

    vector<double> sigma(n);

    while (candidate.size()) {
        for (int u : candidate) {
            vector<double> rho1 = rho[u];
            sort(rho1.begin(), rho1.end());
            double sum = 0.0;
            for (int i = 0; i < k - 1; i++) {
                sum += rho1[rho1.size() - 1 - i];
            }
            sigma[u] = sum;
        }
        sort(candidate.begin(), candidate.end(),
             [&](int u, int v) { return sigma[u] < sigma[v]; });

        int u = candidate.back();
        for (int i = candidate.size() - 2; i >= 0; i--) {
            int v = candidate[i];
            rho[u][v] += rho[v][u];
            rho[v][u] = 0.0;
        }

        candidate.pop_back();
    }

    for (int u = 0; u < n; u++) {
        rho[u][u] = -1.0;
    }

    for (int u = 0; u < n; u++) {
        for (int v = 0; v < n; v++) {
            if (u == v) continue;
            assert(double_eq(rho[u][v] + rho[v][u], mat[u][v], tol));
        }
    }
}

void update_rho2() {
    int k = m;

    vector<int> candidate(n);
    iota(candidate.begin(), candidate.end(), 0);

    vector<double> sigma(n);
    vector<int> order_in_rho(n);
    iota(order_in_rho.begin(), order_in_rho.end(), 0);
    vector<double> threshold(n);
    vector<double> threshold1(n);

    int iter = 0;
    while (candidate.size()) {
        iter++;

        // 计算 sigma
        for (int u = 0; u < n; u++) {
            vector<double> rho1 = rho[u];
            sort(rho1.begin(), rho1.end(), greater<>());
            double sum = 0.0;
            for (int i = 0; i < k - 1; i++) {
                sum += rho1[i];
            }
            sigma[u] = sum;
            threshold[u] = rho1[k - 2];
            threshold1[u] = rho1[k - 1];
        }

        sort(candidate.begin(), candidate.end(),
             [&](int u, int v) { return sigma[u] < sigma[v]; });

        vector<double> sigma1 = sigma;
        sort(sigma1.begin(), sigma1.end(), greater<>());
        double sigma_threshold = sigma1[k - 1];
        double sigma_threshold1 = sigma1[k];
        double upper = 0.0;
        for (int i = 0; i < k; i++) {
            upper += sigma1[i];
        }

        int u = candidate.back();
        if (sigma[u] < sigma_threshold) break;

        sort(order_in_rho.begin(), order_in_rho.end(),
             [&](int v1, int v2) { return rho[u][v1] > rho[u][v2]; });

        bool success = false;
        for (int i = 0; i < k - 1; i++) {
            int v = order_in_rho[i];

            // 看看能不能将 rho[u][v] 分配一些到 rho[v][u] 上去
            if (sigma[v] >= sigma_threshold && rho[v][u] >= threshold[v])
                continue;

            double delta = min(rho[u][v], rho[u][v] - threshold1[u]);
            delta = min(delta, sigma[u] - sigma_threshold1);

            if (sigma[v] >= sigma_threshold) {
                delta = min(delta, threshold[v] - rho[v][u]);
            } else {
                // sigma[v] 不在 top-k
                if (rho[v][u] >= threshold[v]) {
                    delta = min(delta, sigma_threshold - sigma[v]);
                } else {
                    delta = min(delta, sigma_threshold - sigma[v] +
                                           threshold[v] - rho[v][u]);
                }
            }

            if (delta > 0) {
                rho[u][v] -= delta;
                rho[v][u] += delta;
                success = true;
                break;
            }
        }

        if (!success) {
            candidate.pop_back();
        }
    }

    for (int u = 0; u < n; u++) {
        rho[u][u] = -1.0;
    }

    for (int u = 0; u < n; u++) {
        for (int v = 0; v < n; v++) {
            if (u == v) continue;
            assert(double_eq(rho[u][v] + rho[v][u], mat[u][v], tol));
        }
    }
}

void init() {
    C_weight = 0.0;
    vertex_weight.resize(n, 0.0);
    top_k_sum.resize(n);
    top_k_pos.resize(n);

    d_sorted.resize(n, vector<double>(n));
    index_sorted.resize(n, vector<int>(n));

    rho.resize(n, vector<double>(n));
    for (int u = 0; u < n; u++) {
        for (int v = 0; v < n; v++) {
            rho[u][v] = 0.5 * mat[u][v];
        }
    }
    for (int u = 0; u < n; u++) {
        rho[u][u] = -1.0;
    }

    update_rho2();

    vector<int> order(n);
    iota(order.begin(), order.end(), 0);
    for (int u = 0; u < n; u++) {
        sort(order.begin(), order.end(),
             [&](int v1, int v2) { return rho[u][v1] > rho[u][v2]; });

        auto& index_arr = index_sorted[u];
        for (int i = 0; i < n; i++) {
            index_arr[order[i]] = i;
        }

        // d_arr[index_arr[v]] = mat[u][v]
        auto& d_arr = d_sorted[u];
        for (int i = 0; i < n; i++) {
            d_arr[i] = rho[u][order[i]];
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
