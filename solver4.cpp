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

struct top_k_t {
    double sum = 0.0;
    int size = 0;
    int k = -1;

    // https://www.geeksforgeeks.org/introduction-to-min-heap-data-structure/
    vector<double> heap;

    top_k_t(int k) : k(k) {
        if (k > 0) {
            heap.resize(k);
        }
    }

    double check_insert(double val) {
        if (k <= 0) return 0.0;
        if (size < k) {
            return sum + val;
        } else if (val > heap[0]) {
            return sum - heap[0] + val;
        }

        return sum;
    }

    void heapify(int i) {
        int smallest = i;
        int left = 2 * i + 1;
        int right = 2 * i + 2;
        if (left < k && heap[left] < heap[smallest]) {
            smallest = left;
        }

        if (right < k && heap[right] < heap[smallest]) {
            smallest = right;
        }

        if (smallest != i) {
            swap(heap[i], heap[smallest]);
            heapify(smallest);
        }
    }

    void heapify() {
        for (int i = k / 2 - 1; i >= 0; i--) {
            heapify(i);
        }
    }

    void insert(double val) {
        if (k <= 0) return;
        if (size < k) {
            sum += val;
            heap[size] = val;
            size++;

            if (size == k) {
                heapify();
            }
        } else if (val > heap[0]) {
            sum += val - heap[0];
            heap[0] = val;
            int index = 0;
            while (true) {
                int left = 2 * index + 1;
                int right = 2 * index + 2;
                int smallest = index;
                if (left < k && heap[left] < heap[smallest]) {
                    smallest = left;
                }
                if (right < k && heap[right] < heap[smallest]) {
                    smallest = right;
                }
                if (smallest == index) {
                    break;
                }

                swap(heap[index], heap[smallest]);
                index = smallest;
            }
        }
    }

    double threshold() {
        if (size <= 0) return 0.0;
        assert(size == k);
        return heap[0];
    }
};

void search(vector<int>& C, vector<int> S) {
    node_explored++;
    // printf("node: %lu\n", node_explored);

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

    vector<double> top_k_sum(n);
    for (int u : S) {
        double sum = 0.0;
        if (k - 1 >= 1) {
            int count = 0;
            for (double d : d_sorted[u]) {
                if (d < 0.0) continue;
                sum += d;
                count++;
                if (count == k - 1) break;
            }
            assert(count == k - 1);
        }

        top_k_sum[u] = sum;
    }

    vector<double> vertex_weight(n);
    for (int v : S) {
        double sum = 0.0;
        for (int u : C) {
            sum += mat[u][v];
        }
        vertex_weight[v] = sum;
    }

    vector<double> sigma(n);
    for (int i = 0; i < S.size(); i++) {
        int u = S[i];
        sigma[u] = vertex_weight[u] + 0.5 * top_k_sum[u];
    }

    sort(S.begin(), S.end(), [&](int u, int v) { return sigma[u] > sigma[v]; });

    double C_weight = 0.0;
    for (int i = 0; i < C.size(); i++) {
        for (int j = i + 1; j < C.size(); j++) {
            C_weight += mat[C[i]][C[j]];
        }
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
        vector<int> S1;
        for (int j = i + 1; j < S.size(); j++) {
            int v = S[j];
            S1.push_back(v);
            d_sorted[v][index_sorted[v][u]] = -1.0;
        }
        search(C, S1);
        C.pop_back();

        upper -= sigma[S[i]];
    }

    for (int j = i - 1; j >= 0; j--) {
        int u = S[j];
        for (int s = j + 1; s < S.size(); s++) {
            int v = S[s];
            d_sorted[v][index_sorted[v][u]] = mat[u][v];
        }
    }
}

void preprocess() {
    d_sorted.resize(n, vector<double>(n));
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
    }
}

void start_search() {
    preprocess();
    printf("time: %.3f, preprocess done\n", time());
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
