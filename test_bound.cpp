#include <bits/stdc++.h>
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

double compute_bound1() {
    int k = m;
    vector<double> sigma(n);
    for (int u = 0; u < n; u++) {
        vector<double> rho(n);
        for (int v = 0; v < n; v++) {
            rho[v] = 0.5 * mat[u][v];
        }
        sort(rho.begin(), rho.end());
        double sum = 0.0;
        for (int i = 0; i < k - 1; i++) {
            sum += rho[rho.size() - 1 - i];
        }
        sigma[u] = sum;
    }
    sort(sigma.begin(), sigma.end());
    double upper = 0.0;
    for (int i = 0; i < k; i++) {
        upper += sigma[sigma.size() - 1 - i];
    }

    return upper;
}

double compute_bound2() {
    int k = m;
    // rho[u][v] 表示 w[u][v] 划分到 u 的权值
    vector<vector<double>> rho(n, vector<double>(n));

    // 先对半分
    for (int u = 0; u < n; u++) {
        for (int v = 0; v < n; v++) {
            rho[u][v] = 0.5 * mat[u][v];
        }
    }
    for (int u = 0; u < n; u++) {
        rho[u][u] = -1.0;
    }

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
        for (int v = 0; v < n; v++) {
            if (u == v) continue;
            assert(double_eq(rho[u][v] + rho[v][u], mat[u][v], tol));
        }
    }

    for (int u = 0; u < n; u++) {
        vector<double> rho1 = rho[u];
        sort(rho1.begin(), rho1.end());
        double sum = 0.0;
        for (int i = 0; i < k - 1; i++) {
            sum += rho1[rho1.size() - 1 - i];
        }
        assert(double_eq(sigma[u], sum, tol));
    }

    sort(sigma.begin(), sigma.end());
    double upper = 0.0;
    for (int i = 0; i < k; i++) {
        upper += sigma[sigma.size() - 1 - i];
    }

    return upper;
}

double compute_bound3() {
    // 每次从 sigma 最大的点那边选择一条在 top-(k-1) 的边
    // 优先选择最大的 rho[u][v]
    // 检查减小这条边的 rho 能否降低 upper
    // 检查方法：如果 rho[v][u] 不在 top-k 的 top-(k-1) 里，那么就可以增大
    // rho[v][u] 但注意不要增大到让 v 进入 top-k

    // 一个顶点的 sigma 不能再缩小时，将其移除

    int k = m;
    // rho[u][v] 表示 w[u][v] 划分到 u 的权值
    vector<vector<double>> rho(n, vector<double>(n));

    // 先对半分
    for (int u = 0; u < n; u++) {
        for (int v = 0; v < n; v++) {
            rho[u][v] = 0.5 * mat[u][v];
        }
    }
    for (int u = 0; u < n; u++) {
        rho[u][u] = -1.0;
    }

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
        printf("iter: %d, upper bound: %.3f\n", iter, upper);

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
                printf("iter: %d, %d -> %d %.3f\n", iter, u, v, delta);
                success = true;
                break;
            }
        }

        if (!success) {
            printf("iter: %d, remove %d\n", iter, u);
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

    for (int u = 0; u < n; u++) {
        vector<double> rho1 = rho[u];
        sort(rho1.begin(), rho1.end(), greater<>());
        double sum = 0.0;
        for (int i = 0; i < k - 1; i++) {
            sum += rho1[i];
        }
        sigma[u] = sum;
    }
    vector<double> sigma1 = sigma;
    sort(sigma1.begin(), sigma1.end(), greater<>());
    double upper = 0.0;
    for (int i = 0; i < k; i++) {
        upper += sigma1[i];
    }

    return upper;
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

    double upper1 = compute_bound1();
    printf("bound1: %.3f\n", upper1);
    double upper2 = compute_bound2();
    printf("bound2: %.3f\n", upper2);
    double upper3 = compute_bound3();
    printf("bound3: %.3f\n", upper3);

    return 0;
}
