/*
   An example showing how to call the easy_sdp() interface to CSDP.  In
   this example, we solve the problem

      max tr(C*X)
          tr(A1*X)=1
          tr(A2*X)=2
          X >= 0       (X is PSD)

   where

    C=[2 1
       1 2
           3 0 1
           0 2 0
           1 0 3
                 0
                   0]

   A1=[3 1
       1 3
           0 0 0
           0 0 0
           0 0 0
                 1
                   0]

   A2=[0 0
       0 0
           3 0 1
           0 4 0
           1 0 5
                 0
                   1]

  Notice that all of the matrices have block diagonal structure.  The first
  block is of size 2x2.  The second block is of size 3x3.  The third block
  is a diagonal block of size 2.

 */

/*
 * These standard declarations for the C library are needed.
 */

#include <stdio.h>
#include <stdlib.h>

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

#ifdef __cplusplus
}
#endif

/*
 * The main program.  Setup data structures with the problem data, write
 * the problem out in SDPA sparse format, and then solve the problem.
 */

int main() {
    /*
     * The problem and solution data.
     */

    struct blockmatrix C;
    double *b;
    struct constraintmatrix *constraints;

    /*
     * Storage for the initial and final solutions.
     */

    struct blockmatrix X, Z;
    double *y;
    double pobj, dobj;

    /*
     * blockptr will be used to point to blocks in constraint matrices.
     */

    struct sparseblock *blockptr;

    /*
     * A return code for the call to easy_sdp().
     */

    int ret;

    /*
     * The first major task is to setup the C matrix and right hand side b.
     */

    /*
     * First, allocate storage for the C matrix.  We have three blocks, but
     * because C starts arrays with index 0, we have to allocate space for
     * four blocks- we'll waste the 0th block.  Notice that we check to
     * make sure that the malloc succeeded.
     */

    C.nblocks = 1;
    C.blocks = (struct blockrec *)malloc(2 * sizeof(struct blockrec));
    if (C.blocks == NULL) {
        printf("Couldn't allocate storage for C!\n");
        exit(1);
    };

    /*
     * Setup the first block.
     */

    C.blocks[1].blockcategory = MATRIX;
    C.blocks[1].blocksize = 7;
    C.blocks[1].data.mat = (double *)malloc(7 * 7 * sizeof(double));
    if (C.blocks[1].data.mat == NULL) {
        printf("Couldn't allocate storage for C!\n");
        exit(1);
    };

    for (int i = 0; i < 7 * 7; i++) {
        C.blocks[1].data.mat[i] = 0.0;
    }

    /*
     * Put the entries into the first block.
     */

    C.blocks[1].data.mat[ijtok(1, 1, 7)] = 2.0;
    C.blocks[1].data.mat[ijtok(1, 2, 7)] = 1.0;
    C.blocks[1].data.mat[ijtok(2, 1, 7)] = 1.0;
    C.blocks[1].data.mat[ijtok(2, 2, 7)] = 2.0;

    C.blocks[1].data.mat[ijtok(3, 3, 7)] = 3.0;
    C.blocks[1].data.mat[ijtok(3, 5, 7)] = 1.0;
    C.blocks[1].data.mat[ijtok(4, 4, 7)] = 2.0;
    C.blocks[1].data.mat[ijtok(5, 3, 7)] = 1.0;
    C.blocks[1].data.mat[ijtok(5, 5, 7)] = 3.0;

    /*
     * Allocate storage for the right hand side, b.
     */

    b = (double *)malloc((2 + 1) * sizeof(double));
    if (b == NULL) {
        printf("Failed to allocate storage for a!\n");
        exit(1);
    };

    /*
     * Fill in the entries in b.
     */

    b[1] = 1.0;
    b[2] = 2.0;

    /*
     * The next major step is to setup the two constraint matrices A1 and A2.
     * Again, because C indexing starts with 0, we have to allocate space for
     * one more constraint.  constraints[0] is not used.
     */

    constraints = (struct constraintmatrix *)malloc(
        (2 + 1) * sizeof(struct constraintmatrix));
    if (constraints == NULL) {
        printf("Failed to allocate storage for constraints!\n");
        exit(1);
    };

    /*
     * Setup the A1 matrix.  Note that we start with block 3 of A1 and then
     * do block 1 of A1.  We do this in this order because the blocks will
     * be inserted into the linked list of A1 blocks in reverse order.
     */

    /*
     * Terminate the linked list with a NULL pointer.
     */

    constraints[1].blocks = NULL;

    /*
     * Now, we handle block 3 of A1.
     */

    /*
     * Allocate space for block 3 of A1.
     */

    blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
    if (blockptr == NULL) {
        printf("Allocation of constraint block failed!\n");
        exit(1);
    };

    /*
     * Initialize block 3.
     */

    blockptr->blocknum = 1;
    blockptr->blocksize = 7;
    blockptr->constraintnum = 1;
    blockptr->next = NULL;
    blockptr->nextbyblock = NULL;
    blockptr->entries = (double *)malloc((1 + 4) * sizeof(double));
    if (blockptr->entries == NULL) {
        printf("Allocation of constraint block failed!\n");
        exit(1);
    };
    blockptr->iindices = (int *)malloc((1 + 4) * sizeof(int));
    if (blockptr->iindices == NULL) {
        printf("Allocation of constraint block failed!\n");
        exit(1);
    };
    blockptr->jindices = (int *)malloc((1 + 4) * sizeof(int));
    if (blockptr->jindices == NULL) {
        printf("Allocation of constraint block failed!\n");
        exit(1);
    };

    blockptr->numentries = 4;

    blockptr->iindices[1] = 1;
    blockptr->jindices[1] = 1;
    blockptr->entries[1] = 3.0;
    blockptr->iindices[2] = 1;
    blockptr->jindices[2] = 2;
    blockptr->entries[2] = 1.0;
    blockptr->iindices[3] = 2;
    blockptr->jindices[3] = 2;
    blockptr->entries[3] = 3.0;
    blockptr->iindices[4] = 6;
    blockptr->jindices[4] = 6;
    blockptr->entries[4] = 1.0;

    blockptr->next = constraints[1].blocks;
    constraints[1].blocks = blockptr;

    constraints[2].blocks = NULL;

    blockptr = (struct sparseblock *)malloc(sizeof(struct sparseblock));
    if (blockptr == NULL) {
        printf("Allocation of constraint block failed!\n");
        exit(1);
    };

    blockptr->blocknum = 1;
    blockptr->blocksize = 7;
    blockptr->constraintnum = 2;
    blockptr->next = NULL;
    blockptr->nextbyblock = NULL;
    blockptr->entries = (double *)malloc((1 + 5) * sizeof(double));
    if (blockptr->entries == NULL) {
        printf("Allocation of constraint block failed!\n");
        exit(1);
    };
    blockptr->iindices = (int *)malloc((1 + 5) * sizeof(int));
    if (blockptr->iindices == NULL) {
        printf("Allocation of constraint block failed!\n");
        exit(1);
    };
    blockptr->jindices = (int *)malloc((1 + 5) * sizeof(int));
    if (blockptr->jindices == NULL) {
        printf("Allocation of constraint block failed!\n");
        exit(1);
    };

    blockptr->numentries = 5;

    blockptr->iindices[1] = 3;
    blockptr->jindices[1] = 3;
    blockptr->entries[1] = 3.0;
    blockptr->iindices[2] = 3;
    blockptr->jindices[2] = 5;
    blockptr->entries[2] = 1.0;
    blockptr->iindices[3] = 4;
    blockptr->jindices[3] = 4;
    blockptr->entries[3] = 4.0;
    blockptr->iindices[4] = 5;
    blockptr->jindices[4] = 5;
    blockptr->entries[4] = 5.0;
    blockptr->iindices[5] = 7;
    blockptr->jindices[5] = 7;
    blockptr->entries[5] = 1.0;

    blockptr->next = constraints[2].blocks;
    constraints[2].blocks = blockptr;

    /*
     * At this point, we have all of the problem data setup.
     */

    /*
     * Write the problem out in SDPA sparse format.
     */

    // write_prob("prob.dat-s",7,2,C,b,constraints);

    /*
     * Create an initial solution.  This allocates space for X, y, and Z,
     * and sets initial values.
     */

    initsoln(7, 2, C, b, constraints, &X, &y, &Z);

    /*
     * Solve the problem.
     */

    ret = easy_sdp(7, 2, C, b, constraints, 0.0, &X, &y, &Z, &pobj, &dobj);

    if (ret == 0)
        printf("The objective value is %.7e \n", (dobj + pobj) / 2);
    else
        printf("SDP failed.\n");

    /*
     * Write out the problem solution.
     */

    // write_sol("prob.sol",7,2,X,y,Z);

    /*
     * Free storage allocated for the problem and return.
     */

    free_prob(7, 2, C, b, constraints, X, y, Z);
    exit(0);
}
