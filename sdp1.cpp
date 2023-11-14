#include <bits/stdc++.h>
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

int write_prob(char *fname, int n, int k, struct blockmatrix C,
	       double *a, struct constraintmatrix *constraints);

#ifdef __cplusplus
}
#endif

int n;
int m;
vector<vector<double>> mat;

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

void compute_ub_sdp() {
    struct blockmatrix C;
    double *b;
    struct constraintmatrix *constraints;

    struct blockmatrix X, Z;
    double *y;
    double pobj, dobj;
    struct sparseblock *blockptr;
    int ret;

    C.nblocks = 1;
    C.blocks = (struct blockrec *)malloc(2 * sizeof(struct blockrec));
    C.blocks[1].blockcategory = MATRIX;
    C.blocks[1].blocksize = n + 1;
    C.blocks[1].data.mat = (double *)malloc((n + 1) * (n + 1) * sizeof(double));

    for (int i = 1; i <= n + 1; i++) {
        C.blocks[1].data.mat[ijtok(1, i, n + 1)] = 0.0;
        C.blocks[1].data.mat[ijtok(i, 1, n + 1)] = 0.0;
    }
    for (int i = 0; i < n; i++) {
        C.blocks[1].data.mat[ijtok(i + 2, i + 2, n + 1)] = 0.0;
        for (int j = i + 1; j < n; j++) {
            C.blocks[1].data.mat[ijtok(i + 2, j + 2, n + 1)] = 0.5 * mat[i][j];
            C.blocks[1].data.mat[ijtok(j + 2, i + 2, n + 1)] = 0.5 * mat[i][j];
        }
    }

    b = (double *)malloc((1 + 1 + 3 * n) * sizeof(double));
    b[1] = 1.0;
    for (int i = 1; i <= n; i++) {
        b[1 + i] = 0.0;
        b[1 + n + i] = 0.0;
        b[1 + 2 * n + i] = m;
    }

    constraints = (struct constraintmatrix *)malloc(
        (1 + 1 + 3 * n) * sizeof(struct constraintmatrix));

    constraints[1].blocks = NULL;
    blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
    blockptr->blocknum = 1;
    blockptr->blocksize = n + 1;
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

    for (int i = 1; i <= n; i++) {
        constraints[1 + i].blocks = NULL;
        blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
        blockptr->blocknum = 1;
        blockptr->blocksize = n + 1;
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

    for (int i = 1; i <= n; i++) {
        constraints[1 + n + i].blocks = NULL;
        blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
        blockptr->blocknum = 1;
        blockptr->blocksize = n + 1;
        blockptr->constraintnum = 1 + n + i;
        blockptr->next = NULL;
        blockptr->nextbyblock = NULL;
        blockptr->entries = (double *)malloc((1 + n) * sizeof(double));
        blockptr->iindices = (int *)malloc((1 + n) * sizeof(int));
        blockptr->jindices = (int *)malloc((1 + n) * sizeof(int));

        blockptr->numentries = n;

        for (int j = 1; j <= n; j++) {
            blockptr->iindices[j] = 1 + min(i, j);
            blockptr->jindices[j] = 1 + max(i, j);
            if (i == j) {
                blockptr->entries[j] = 1.0 - m;
            } else {
                blockptr->entries[j] = 0.5;
            }
        }

        blockptr->next = constraints[1 + n + i].blocks;
        constraints[1 + n + i].blocks = blockptr;
    }

    for (int i = 1; i <= n; i++) {
        constraints[1 + 2 * n + i].blocks = NULL;
        blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
        blockptr->blocknum = 1;
        blockptr->blocksize = n + 1;
        blockptr->constraintnum = 1 + 2 * n + i;
        blockptr->next = NULL;
        blockptr->nextbyblock = NULL;
        blockptr->entries = (double *)malloc((1 + 2 * n - 1) * sizeof(double));
        blockptr->iindices = (int *)malloc((1 + 2 * n - 1) * sizeof(int));
        blockptr->jindices = (int *)malloc((1 + 2 * n - 1) * sizeof(int));

        int count = 0;
        blockptr->numentries = 2 * n - 1;
        blockptr->iindices[1 + count] = 1 + i;
        blockptr->jindices[1 + count] = 1 + i;
        blockptr->entries[1 + count] = m;
        count++;

        for (int j = 1; j <= n; j++) {
            if (j == i) continue;
            blockptr->iindices[1 + count] = 1 + j;
            blockptr->jindices[1 + count] = 1 + j;
            blockptr->entries[1 + count] = 1.0;
            count++;
        }

        for (int j = 1; j <= n; j++) {
            if (j == i) continue;
            blockptr->iindices[1 + count] = 1 + min(i, j);
            blockptr->jindices[1 + count] = 1 + max(i, j);
            blockptr->entries[1 + count] = -0.5;
            count++;
        }

        blockptr->next = constraints[1 + 2 * n + i].blocks;
        constraints[1 + 2 * n + i].blocks = blockptr;
    }

    write_prob("prob.tmp.txt", n + 1, 1 + 3 * n, C, b, constraints);

    initsoln(n + 1, 1 + 3 * n, C, b, constraints, &X, &y, &Z);

    ret = easy_sdp(n + 1, 1 + 3 * n, C, b, constraints, 0.0, &X, &y, &Z, &pobj,
                   &dobj);

    if (ret == 0)
        printf("The objective value is %.7e \n", (dobj + pobj) / 2);
    else
        printf("SDP failed.\n");

    free_prob(n + 1, 1 + 3 * n, C, b, constraints, X, y, Z);
}

// 读取一个问题，计算其上界
int main(int argc, char **argv) {
    string path;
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

    compute_ub_sdp();

    return 0;
}
