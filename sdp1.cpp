#include <bits/stdc++.h>
#include <sys/time.h>
using namespace std;

/*
 * Include CSDP declarations so that we'll know the calling interfaces.
 */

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

int n;
int m;
vector<vector<double>> mat;

vector<int> best;
double lb;
double ub;
uint64_t node_count = 0;
uint64_t node_explored = 0;

double tol = 1e-5;

int timelimit = 3600;

double search_time_start = 0.0;
int is_proven_optimal = 1;
double gap = 100.0;

double get_wall_time() {
    struct timeval time;
    if (gettimeofday(&time, NULL)) {
        //  Handle error
        return 0;
    }
    return (double)time.tv_sec + (double)time.tv_usec * .000001;
}

double duration() { return get_wall_time() - search_time_start; }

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
        fprintf(stderr, "solution size is [%d], expected [%d]\n",
                (int)sol.size(), m);
        return false;
    }

    for (int i : sol) {
        if (!(i >= 0 && i < n)) {
            fprintf(stderr, "element [%d] out of range\n", i);
            return false;
        }
        if (exists[i]) {
            fprintf(stderr, "element [%d] duplicated\n", i);
            return false;
        }
        exists[i] = true;
    }

    double obj = get_obj(sol);

    if (!double_eq(obj, expected, tol)) {
        fprintf(stderr, "obj: %f, expected: %f\n", obj, expected);
        return false;
    }

    return true;
}

struct search_node_t {
    uint64_t id;
    uint64_t parent;
    double obj;
    vector<int> C;
    vector<int> S;
};

// 必须选择 C 中的点
// 再从 S 中选择 k = m - |C| 个
// 将解保存到 sol 中
// 将求得的上界保存到 obj 中
void solve_sdp(const vector<int> &selected, const vector<int> &S,
               vector<double> &sol, double &obj) {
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
        // b[1 + N + i] = 0.0;
        // b[1 + 2 * N + i] = k;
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

    // for (int i = 1; i <= N; i++) {
    //     constraints[1 + N + i].blocks = NULL;
    //     blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
    //     blockptr->blocknum = 1;
    //     blockptr->blocksize = N + 1;
    //     blockptr->constraintnum = 1 + N + i;
    //     blockptr->next = NULL;
    //     blockptr->nextbyblock = NULL;
    //     blockptr->entries = (double *)malloc((1 + N) * sizeof(double));
    //     blockptr->iindices = (int *)malloc((1 + N) * sizeof(int));
    //     blockptr->jindices = (int *)malloc((1 + N) * sizeof(int));

    //     blockptr->numentries = N;

    //     for (int j = 1; j <= N; j++) {
    //         blockptr->iindices[j] = 1 + min(i, j);
    //         blockptr->jindices[j] = 1 + max(i, j);
    //         if (i == j) {
    //             blockptr->entries[j] = 1.0 - k;
    //         } else {
    //             blockptr->entries[j] = 0.5;
    //         }
    //     }

    //     blockptr->next = constraints[1 + N + i].blocks;
    //     constraints[1 + N + i].blocks = blockptr;
    // }

    // for (int i = 1; i <= N; i++) {
    //     constraints[1 + 2 * N + i].blocks = NULL;
    //     blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
    //     blockptr->blocknum = 1;
    //     blockptr->blocksize = N + 1;
    //     blockptr->constraintnum = 1 + 2 * N + i;
    //     blockptr->next = NULL;
    //     blockptr->nextbyblock = NULL;
    //     blockptr->entries = (double *)malloc((1 + 2 * N - 1) *
    //     sizeof(double)); blockptr->iindices = (int *)malloc((1 + 2 * N - 1) *
    //     sizeof(int)); blockptr->jindices = (int *)malloc((1 + 2 * N - 1) *
    //     sizeof(int));

    //     int count = 0;
    //     blockptr->numentries = 2 * N - 1;
    //     blockptr->iindices[1 + count] = 1 + i;
    //     blockptr->jindices[1 + count] = 1 + i;
    //     blockptr->entries[1 + count] = k;
    //     count++;

    //     for (int j = 1; j <= N; j++) {
    //         if (j == i) continue;
    //         blockptr->iindices[1 + count] = 1 + j;
    //         blockptr->jindices[1 + count] = 1 + j;
    //         blockptr->entries[1 + count] = 1.0;
    //         count++;
    //     }

    //     for (int j = 1; j <= N; j++) {
    //         if (j == i) continue;
    //         blockptr->iindices[1 + count] = 1 + min(i, j);
    //         blockptr->jindices[1 + count] = 1 + max(i, j);
    //         blockptr->entries[1 + count] = -0.5;
    //         count++;
    //     }

    //     blockptr->next = constraints[1 + 2 * N + i].blocks;
    //     constraints[1 + 2 * N + i].blocks = blockptr;
    // }

    // constraints[1 + N + 1].blocks = NULL;
    // blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
    // blockptr->blocknum = 1;
    // blockptr->blocksize = N + 1;
    // blockptr->constraintnum = 1 + N + 1;
    // blockptr->next = NULL;
    // blockptr->nextbyblock = NULL;
    // blockptr->entries = (double *)malloc((1 + N) * sizeof(double));
    // blockptr->iindices = (int *)malloc((1 + N) * sizeof(int));
    // blockptr->jindices = (int *)malloc((1 + N) * sizeof(int));

    // blockptr->numentries = N;
    // for (int i = 1; i <= N; i++) {
    //     blockptr->iindices[i] = 1 + i;
    //     blockptr->jindices[i] = 1 + i;
    //     blockptr->entries[i] = 1.0;
    // }

    // blockptr->next = constraints[1 + N + 1].blocks;
    // constraints[1 + N + 1].blocks = blockptr;

    constraints[1 + N + 1].blocks = NULL;
    blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
    blockptr->blocknum = 1;
    blockptr->blocksize = N + 1;
    blockptr->constraintnum = 1 + N + 1;
    blockptr->next = NULL;
    blockptr->nextbyblock = NULL;
    blockptr->entries = (double *)malloc((1 + N * (N + 1) / 2) * sizeof(double));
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
        // printf("The objective value is %.3f \n", (dobj + pobj) / 2);
        sol.resize(N);
        for (int i = 0; i < N; i++) {
            sol[i] = X.blocks[1].data.mat[ijtok(i + 1, i + 1, N + 1)];
        }
        obj = (dobj + pobj) / 2;
    } else {
        // The model is always feasible
        // Sometimes CSDP reports "Stuck at edge of primal feasibility, giving
        // up" In this case, the model is not solved to optima But the primal
        // obj and dual obj are close to each other and the dual obj is a valid
        // upper bound so we return the dual obj printf("SDP failed.\n");
        // printf("dump the model\n");
        // write_prob("prob.tmp.txt", N + 1, 1 + N, C, b, constraints);
        // assert(false);
        // printf("Return code %d, use dual obj: %.3f\n", ret, dobj);
        sol.resize(N);
        for (int i = 0; i < N; i++) {
            sol[i] = X.blocks[1].data.mat[ijtok(i + 1, i + 1, N + 1)];
        }
        // printf("sol:");
        // for (double val : sol) {
        //     printf(" %.2f", val);
        // }
        // printf("\n");
        obj = dobj;
    }

    free_prob(N + 1, 1 + N + 1, C, b, constraints, X, y, Z);
}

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

vector<int> heuristic1() {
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

void search() {
    auto cmp = [](search_node_t lhs, search_node_t rhs) {
        return lhs.obj < rhs.obj;
    };
    priority_queue<search_node_t, vector<search_node_t>, decltype(cmp)> pq(cmp);
    search_node_t root;
    root.parent = 0;
    root.id = ++node_count;
    root.obj = 1e8;
    root.S.resize(n);
    iota(root.S.begin(), root.S.end(), 0);
    pq.push(root);

    while (pq.size()) {
        if (duration() > timelimit) {
            is_proven_optimal = 0;
            break;
        }

        node_explored++;

        search_node_t node = pq.top();
        pq.pop();

        if (node.obj <= lb) {
            ub = lb;
            gap = 0.0;
            break;
        }

        ub = node.obj;

        if (node_explored > 1) {
            gap = 100.0 * (node.obj - lb) / lb;
            fprintf(stderr,
                    "time: %.3f, node: %lu, lb: %.3f, ub: %.3f, gap: %.2f%%\n",
                    duration(), node_explored, lb, node.obj, gap);
            fflush(stderr);
        }

        auto &C = node.C;
        auto &S = node.S;

        if (S.size() < m - C.size()) continue;  // infeasible
        if (C.size() == m) {
            double obj1 = get_obj(C);
            if (obj1 > lb) {
                lb = obj1;
                best = C;
                fprintf(stderr, "node: %lu, lb: %.3f\n", node_explored, lb);
            }
            continue;  // exhausted
        }

        vector<double> sol;
        double obj;
        solve_sdp(node.C, node.S, sol, obj);

        if (node_explored == 1) {
            gap = 100.0 * (obj - lb) / lb;
            ub = obj;
            fprintf(stderr, "node: %lu, lb: %.3f, ub: %.3f, gap: %.2f%%\n",
                    node_explored, lb, obj, gap);
            fflush(stderr);
        }

        // selected the vertex closest to 0.5 to branch
        double min_delta = 2.0;
        int u_selected = -1;
        for (int i = 0; i < S.size(); i++) {
            double val = sol[i];
            double delta = abs(val - 0.5);
            if (delta < min_delta) {
                min_delta = delta;
                u_selected = S[i];
            }
        }

        assert(u_selected != -1);

        // extract a heuristic solution from the SDP solution
        vector<int> order(S.size());
        iota(order.begin(), order.end(), 0);
        sort(order.begin(), order.end(),
             [&](int i, int j) { return sol[i] > sol[j]; });
        auto C1 = C;
        int k = m - C.size();
        for (int i = 0; i < k; i++) {
            C1.push_back(S[order[i]]);
        }
        double obj1 = get_obj(C1);
        if (obj1 > lb) {
            lb = obj1;
            best = C1;
            fprintf(stderr, "heuristic solution, node: %lu, lb: %.3f\n",
                    node_explored, lb);
        }

        // branch
        search_node_t node1;
        search_node_t node2;
        auto S1 = S;
        S.erase(find(S.begin(), S.end(), u_selected));
        node1.C = C;
        node1.S = S;
        node1.obj = obj;
        node1.parent = node.id;
        node1.id = ++node_count;
        pq.push(node1);
        node2.C = C;
        node2.C.push_back(u_selected);
        node2.S = S;
        node2.obj = obj;
        node2.parent = node.id;
        node2.id = ++node_count;
        pq.push(node2);
    }
}

// 读取一个问题，计算其上界
int main(int argc, char **argv) {
    freopen("/dev/null", "w", stdout);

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

    fprintf(stderr, "instance: %s\n", instance.c_str());
    fprintf(stderr, "time limit: %d seconds\n", timelimit);

    read_instance(path);

    double heuristic_start = get_wall_time();
    best = heuristic();
    double heuristic_time = get_wall_time() - heuristic_start;
    lb = get_obj(best);
    fprintf(stderr, "lb: %f\n", lb);
    fprintf(stderr, "heuristic time: %.3f\n", heuristic_time);

    double cpu_time_start = clock();
    search_time_start = get_wall_time();
    search();
    double cpu_time = (clock() - cpu_time_start) / CLOCKS_PER_SEC;
    double wall_time = duration();
    fprintf(stderr, "search cpu time: %.3f\n", cpu_time);
    fprintf(stderr, "search wall time: %.3f\n", wall_time);
    fprintf(stderr, "node explored: %lu\n", node_explored);
    fprintf(stderr, "total node: %lu\n", node_count);

    fprintf(stderr,
            "* instance %s lb %f ub %f gap(%%) %.2f time %.3f node %lu optimal "
            "%d\n",
            instance.c_str(), lb, ub, gap, heuristic_time + wall_time,
            node_explored, is_proven_optimal);

    validate(best, lb);

    return 0;
}
