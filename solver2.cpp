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

struct top_k_t {
    double sum = 0.0;
    int size = 0;
    int k = -1;
    vector<double> arr;
    double min_val;
    double min_index = -1;

    top_k_t(int k) : k(k) {
        if (k > 0) {
            arr.resize(k);
        }
    }

    double check_insert(double val) {
        if (k <= 0) return 0.0;
        if (size < k) {
            return sum + val;
        } else if (val > min_val) {
            return sum - min_val + val;
        }

        return sum;
    }

    void update_min() {
        min_index = 0;
        min_val = arr[0];
        for (int i = 1; i < k; i++) {
            if (arr[i] < min_val) {
                min_val = arr[i];
                min_index = i;
            }
        }
    }

    void insert(double val) {
        if (k <= 0) return;
        if (size < k) {
            sum += val;
            arr[size] = val;
            size++;

            if (size == k) {
                update_min();
            }
        } else if (val > min_val) {
            sum += val - min_val;
            arr[min_index] = val;
            update_min();
        }
    }

    double threshold() {
        if (size <= 0) return 0.0;
        assert(size == k);
        return min_val;
    }
};

// struct top_k_t {
//     double sum = 0.0;
//     int size = 0;
//     int k = -1;

//     // https://www.geeksforgeeks.org/introduction-to-min-heap-data-structure/
//     vector<double> heap;

//     top_k_t(int k) : k(k) {
//         if (k > 0) {
//             heap.resize(k);
//         }
//     }

//     double check_insert(double val) {
//         if (k <= 0) return 0.0;
//         if (size < k) {
//             return sum + val;
//         } else if (val > heap[0]) {
//             return sum - heap[0] + val;
//         }

//         return sum;
//     }

//     void heapify(int i) {
//         int smallest = i;
//         int left = 2 * i + 1;
//         int right = 2 * i + 2;
//         if (left < k && heap[left] < heap[smallest]) {
//             smallest = left;
//         }

//         if (right < k && heap[right] < heap[smallest]) {
//             smallest = right;
//         }

//         if (smallest != i) {
//             swap(heap[i], heap[smallest]);
//             heapify(smallest);
//         }
//     }

//     void heapify() {
//         for (int i = k / 2 - 1; i >= 0; i--) {
//             heapify(i);
//         }
//     }

//     void insert(double val) {
//         if (k <= 0) return;
//         if (size < k) {
//             sum += val;
//             heap[size] = val;
//             size++;

//             if (size == k) {
//                 heapify();
//             }
//         } else if (val > heap[0]) {
//             sum += val - heap[0];
//             heap[0] = val;
//             int index = 0;
//             while (true) {
//                 int left = 2 * index + 1;
//                 int right = 2 * index + 2;
//                 int smallest = index;
//                 if (left < k && heap[left] < heap[smallest]) {
//                     smallest = left;
//                 }
//                 if (right < k && heap[right] < heap[smallest]) {
//                     smallest = right;
//                 }
//                 if (smallest == index) {
//                     break;
//                 }

//                 swap(heap[index], heap[smallest]);
//                 index = smallest;
//             }
//         }
//     }

//     double threshold() {
//         if (size <= 0) return 0.0;
//         assert(size == k);
//         return heap[0];
//     }
// };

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

    vector<top_k_t> top_k;

    // 先加入 k - 1 个
    for (int i = 0; i < k - 1; i++) {
        int v = S[i];
        P.push_back(v);
    }

    for (int i = 0; i < k - 1; i++) {
        top_k.push_back(top_k_t(k - 2));
        for (int j = 0; j < k - 1; j++) {
            if (j == i) continue;
            top_k.back().insert(mat[P[i]][P[j]]);
        }
    }

    for (int i = k - 1; i < S.size(); i++) {
        int v_star = S[i];

        vector<double> sigma(P.size());
        for (int j = 0; j < P.size(); j++) {
            int v = P[j];
            sigma[j] = vertex_weight[v] + mat[v_star][v] + 0.5 * top_k[j].sum;
        }

        sort(sigma.begin(), sigma.end(), greater<>());

        double upper = C_weight + vertex_weight[v_star];
        for (int j = 0; j < k - 1; j++) {
            upper += sigma[j];
        }

        if (upper <= lb) {
            top_k_t top_k_star(k - 2);
            for (int j = 0; j < P.size(); j++) {
                int v = P[j];
                top_k[j].insert(mat[v_star][v]);
                top_k_star.insert(mat[v_star][v]);
            }
            top_k.push_back(top_k_star);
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

void start_search() {
    vector<int> C;
    // vector<int> S(n);
    // iota(S.begin(), S.end(), 0);
    vector<int> S = reorder();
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
