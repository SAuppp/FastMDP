#include <bits/stdc++.h>
#include <sys/time.h>
using namespace std;

#include "blockmat.h"
#include "index.h"
#include "parameters.h"

#ifdef __cplusplus
extern "C" {
#endif

int easy_sdp(int n, int k, struct blockmatrix C, double *a,
             struct constraintmatrix *constraints, double constant_offset,
             struct blockmatrix *pX, double **py, struct blockmatrix *pZ,
             double *ppobj, double *pdobj);

void initsoln(int n, int k, struct blockmatrix C, double *a,
              struct constraintmatrix *constraints, struct blockmatrix *pX0,
              double **py0, struct blockmatrix *pZ0);

void free_prob(int n, int k, struct blockmatrix C, double *a,
               struct constraintmatrix *constraints, struct blockmatrix X,
               double *y, struct blockmatrix Z);

int write_prob(char *fname, int n, int k, struct blockmatrix C, double *a,
               struct constraintmatrix *constraints);

#ifdef __cplusplus
}
#endif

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

void read_instance(const string &path) {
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

double get_obj(const vector<int> &sol) {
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

bool validate(const vector<int> &sol, double expected) {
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

double sdr(const vector<int> &selected, const vector<int> &S) {
    double obj = 0.0;

    struct blockmatrix C;
    double *b;
    struct constraintmatrix *constraints;

    struct blockmatrix X, Z;
    double *y;
    double pobj, dobj;
    struct sparseblock *blockptr;
    int ret;

    int N = S.size();
    int k = m - selected.size();

    vector<double> vertex_weight(n);
    for (int u : S) {
        double sum = 0.0;
        for (int v : selected) {
            sum += mat[u][v];
        }
        vertex_weight[u] = sum;
    }

    double offset = 0.0;
    for (int u : selected) {
        for (int v : selected) {
            if (u == v) continue;
            offset += mat[u][v];
        }
    }
    offset *= 0.5;

    C.nblocks = 1;
    C.blocks = (struct blockrec *)malloc(2 * sizeof(struct blockrec));
    C.blocks[1].blockcategory = MATRIX;
    C.blocks[1].blocksize = N + 1;
    C.blocks[1].data.mat = (double *)malloc((N + 1) * (N + 1) * sizeof(double));

    for (int i = 1; i <= N + 1; i++) {
        C.blocks[1].data.mat[ijtok(1, i, N + 1)] = 0.0;
        C.blocks[1].data.mat[ijtok(i, 1, N + 1)] = 0.0;
    }
    for (int i = 0; i < N; i++) {
        int u = S[i];
        C.blocks[1].data.mat[ijtok(i + 2, i + 2, N + 1)] = vertex_weight[u];
        for (int j = i + 1; j < N; j++) {
            int v = S[j];
            double val = 0.5 * mat[u][v];
            C.blocks[1].data.mat[ijtok(i + 2, j + 2, N + 1)] = val;
            C.blocks[1].data.mat[ijtok(j + 2, i + 2, N + 1)] = val;
        }
    }

    b = (double *)malloc((1 + 1 + N + 1) * sizeof(double));
    b[1] = 1.0;
    for (int i = 1; i <= N; i++) {
        b[1 + i] = 0.0;
    }
    b[1 + N + 1] = k * k;

    constraints = (struct constraintmatrix *)malloc(
        (1 + 1 + N + 1) * sizeof(struct constraintmatrix));

    constraints[1].blocks = NULL;
    blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
    blockptr->blocknum = 1;
    blockptr->blocksize = N + 1;
    blockptr->constraintnum = 1;
    blockptr->next = NULL;
    blockptr->nextbyblock = NULL;
    blockptr->entries = (double *)malloc((1 + 1) * sizeof(double));
    blockptr->iindices = (int *)malloc((1 + 1) * sizeof(int));
    blockptr->jindices = (int *)malloc((1 + 1) * sizeof(int));

    blockptr->numentries = 1;
    blockptr->iindices[1] = 1;
    blockptr->jindices[1] = 1;
    blockptr->entries[1] = 1.0;

    blockptr->next = constraints[1].blocks;
    constraints[1].blocks = blockptr;

    for (int i = 1; i <= N; i++) {
        constraints[1 + i].blocks = NULL;
        blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
        blockptr->blocknum = 1;
        blockptr->blocksize = N + 1;
        blockptr->constraintnum = 1 + i;
        blockptr->next = NULL;
        blockptr->nextbyblock = NULL;
        blockptr->entries = (double *)malloc((1 + 2) * sizeof(double));
        blockptr->iindices = (int *)malloc((1 + 2) * sizeof(int));
        blockptr->jindices = (int *)malloc((1 + 2) * sizeof(int));

        blockptr->numentries = 2;
        blockptr->iindices[1] = 1;
        blockptr->jindices[1] = 1 + i;
        blockptr->entries[1] = -0.5;
        blockptr->iindices[2] = 1 + i;
        blockptr->jindices[2] = 1 + i;
        blockptr->entries[2] = 1.0;

        blockptr->next = constraints[1 + i].blocks;
        constraints[1 + i].blocks = blockptr;
    }

    constraints[1 + N + 1].blocks = NULL;
    blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
    blockptr->blocknum = 1;
    blockptr->blocksize = N + 1;
    blockptr->constraintnum = 1 + N + 1;
    blockptr->next = NULL;
    blockptr->nextbyblock = NULL;
    blockptr->entries =
        (double *)malloc((1 + N * (N + 1) / 2) * sizeof(double));
    blockptr->iindices = (int *)malloc((1 + N * (N + 1) / 2) * sizeof(int));
    blockptr->jindices = (int *)malloc((1 + N * (N + 1) / 2) * sizeof(int));

    blockptr->numentries = N * (N + 1) / 2;
    int count = 0;
    for (int i = 1; i <= N; i++) {
        for (int j = i; j <= N; j++) {
            count++;
            blockptr->iindices[count] = 1 + i;
            blockptr->jindices[count] = 1 + j;
            blockptr->entries[count] = 1.0;
        }
    }
    assert(count == N * (N + 1) / 2);

    blockptr->next = constraints[1 + N + 1].blocks;
    constraints[1 + N + 1].blocks = blockptr;

    // disable stdout
    initsoln(N + 1, 1 + N + 1, C, b, constraints, &X, &y, &Z);

    ret = easy_sdp(N + 1, 1 + N + 1, C, b, constraints, offset, &X, &y, &Z,
                   &pobj, &dobj);

    if (ret == 0) {
        obj = (dobj + pobj) / 2;
    } else {
        obj = dobj;
    }

    free_prob(N + 1, 1 + N + 1, C, b, constraints, X, y, Z);

    return obj;
}

void search(vector<int> &C, vector<int> S) {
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

    if (sdr(C, S) <= lb) {
        return;
    }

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

            auto &list = weight_lists[v];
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

        upper -= sigma[S[i]];
    }

    for (int j = i - 1; j >= 0; j--) {
        int u = S[j];
        for (int s = j + 1; s < S.size(); s++) {
            int v = S[s];
            auto &list = weight_lists[v];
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
        auto &list = weight_lists[u];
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

        auto &list = weight_lists[u];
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

int main(int argc, char **argv) {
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
