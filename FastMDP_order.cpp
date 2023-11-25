#include <bits/stdc++.h>
#include <sys/time.h>
using namespace std;

#define MAX_N 256

struct ListNode {
    int curr;
    int prev;
    int next;
    double val;
};

int n;
int m;
vector<vector<double>> mat;

vector<vector<ListNode>> weight_lists;
vector<vector<int>> v_to_id;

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

void search(vector<int>& C, vector<int> S) {
    if (time() > timelimit) {
        is_proven_optimal = 0;
        return;
    }

    node_explored++;

    // k 为还需要加入的点的个数
    int k = m - C.size();

    if (k == 0) {
        double current_obj = get_obj(C);
        if (current_obj > lb) {
            lb = current_obj;
            best = C;
            printf("time: %.3f, node: %lu, lb: %.3f\n", time(), node_explored,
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

    vector<double> sigma(n, -1.0);
    for (int i = 0; i < S.size(); i++) {
        int u = S[i];
        sigma[u] = vertex_weight[u] + 0.5 * top_k_sum[u];
    }

    // only sort the vertices at the root node
    if (C.size() == 0) {
        sort(S.begin(), S.end(),
             [&](int u, int v) { return sigma[u] > sigma[v]; });
    }

    // Note that we need to change the way to compute
    // the top-k sum of sigma(.)

    // the sigma sorted in descending order
    vector<double> sigma_sorted(n);
    // sigma_sorted[sigma_index[v]] = sigma[v]
    vector<double> sigma_index(n);
    // the position of the k-th sigma
    int upper_pos = -1;
    // the upper bound for the remaining vertices
    double upper = 0.0;

    vector<int> order(n);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(),
         [&](int u, int v) { return sigma[u] > sigma[v]; });
    for (int i = 0; i < n; i++) {
        sigma_sorted[i] = sigma[order[i]];
        sigma_index[order[i]] = i;
    }

    upper_pos = k - 1;
    upper = C_weight;
    for (int i = 0; i < k; i++) {
        upper += sigma_sorted[i];
    }

    int i = 0;
    for (; i < S.size() - (k - 1); i++) {
        if (i > 0) {
            // remove the previous vertex
            // update upper
            int u = S[i - 1];
            sigma_sorted[sigma_index[u]] = -1.0;
            if (sigma_index[u] <= upper_pos) {
                upper -= sigma[u];
                int i = upper_pos + 1;
                // note that there are at least k
                // non-negative entries
                // sort i will be no more than n - 1
                while (sigma_sorted[i] < 0.0) i++;
                upper += sigma_sorted[i];
                upper_pos = i;
            }
        }

        if (upper <= lb) break;

        int u = S[i];
        C.push_back(u);
        C_weight += vertex_weight[u];

        vector<int> S1;
        for (int j = i + 1; j < S.size(); j++) {
            int v = S[j];
            S1.push_back(v);

            auto& list = weight_lists[v];
            int curr = v_to_id[v][u];
            list[list[curr].prev].next = list[curr].next;
            list[list[curr].next].prev = list[curr].prev;
            if (i == 0) {
                if (curr < top_k_pos[v]) {
                    top_k_sum[v] -= list[curr].val;
                } else {
                    top_k_sum[v] -= list[top_k_pos[v]].val;
                    top_k_pos[v] = list[top_k_pos[v]].prev;
                }
            } else {
                if (curr <= top_k_pos[v]) {
                    top_k_pos[v] = list[top_k_pos[v]].next;
                    top_k_sum[v] += list[top_k_pos[v]].val - list[curr].val;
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
    }

    for (int j = i - 1; j >= 0; j--) {
        int u = S[j];
        for (int s = j + 1; s < S.size(); s++) {
            int v = S[s];
            auto& list = weight_lists[v];
            int curr = v_to_id[v][u];
            list[list[curr].prev].next = curr;
            list[list[curr].next].prev = curr;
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

    weight_lists.resize(n, vector<ListNode>(n + 2));
    v_to_id.resize(n, vector<int>(n));

    for (int u = 0; u < n; u++) {
        auto& list = weight_lists[u];
        list[0].prev = -1;
        list[0].next = 1;
        list[0].curr = 0;
        list[0].val = -1.0;
        for (int v = 1; v <= n; v++) {
            list[v].prev = v - 1;
            list[v].next = v + 1;
            list[v].curr = v;
        }
        list[n + 1].prev = n;
        list[n + 1].next = -1;
        list[n + 1].curr = n + 1;
        list[n + 1].val = -1.0;
    }

    vector<int> order(n);
    iota(order.begin(), order.end(), 0);
    for (int u = 0; u < n; u++) {
        sort(order.begin(), order.end(),
             [&](int v1, int v2) { return mat[u][v1] > mat[u][v2]; });

        auto& list = weight_lists[u];
        for (int i = 0; i < n; i++) {
            v_to_id[u][order[i]] = i + 1;
            list[i + 1].val = mat[u][order[i]];
        }
    }

    for (int u = 0; u < n; u++) {
        double sum = 0.0;
        for (int i = 1; i <= m - 1; i++) {
            sum += weight_lists[u][i].val;
        }
        top_k_sum[u] = sum;
        top_k_pos[u] = m - 1;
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
    lb = get_obj(best);
    printf("lb: %f\n", lb);
    printf("heuristic time: %.3f\n", heuristic_time);

    start_time = get_wall_time();
    start_search();
    double search_time = get_wall_time() - start_time;

    printf("* instance %s opt %f time %.3f node %lu optimal %d\n",
           instance.c_str(), lb, heuristic_time + search_time, node_explored,
           is_proven_optimal);

    validate(best, lb);

    return 0;
}
