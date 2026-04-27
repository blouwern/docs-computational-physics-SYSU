#include <omp.h>
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>
#include <mkl.h>

double fRand(double fMin, double fMax);

int main(int argc, char* argv[])
{
    int i, j, ndim;
    double sum_mat_vec, ts, te;
    double* vecA, * vecB, ** mat;

    // Set number of OpenMP threads
    omp_set_num_threads(16);

    // Read matrix dimension from user input
    printf("Enter the matrix dimension (ndim): ");
    scanf_s("%d", &ndim);

    // Allocate memory for vectors and matrix
    vecA = (double*)malloc(ndim * sizeof(double));
    vecB = (double*)malloc(ndim * sizeof(double));

    mat = (double**)malloc(ndim * sizeof(double*));
    mat[0] = (double*)malloc(ndim * ndim * sizeof(double));
    for (i = 1; i < ndim; i++) {
        mat[i] = mat[i - 1] + ndim;
    }

    // Initialize matrix and vector A with random values
    for (i = 0; i < ndim; i++) {
        vecA[i] = fRand(0.0, 1.0);
        vecB[i] = 0.0;
        for (j = 0; j < ndim; j++) {
            mat[i][j] = fRand(0.0, 1.0);
        }
    }

    // Perform matrix-vector multiplication using OpenMP
    ts = omp_get_wtime();
    #pragma omp parallel for private(i, j)
    for (i = 0; i < ndim; i++) {
        double tmp = 0.0;
        for (j = 0; j < ndim; j++) {
            tmp += mat[i][j] * vecA[j];
        }
        vecB[i] = tmp;
    }
    te = omp_get_wtime();
    printf("Matrix-vector multiplication (OpenMP) took %f seconds\n", te - ts);

    // Perform matrix-vector multiplication using MKL's cblas_dgemv
    double alpha = 1.0, beta = 0.0;
    ts = omp_get_wtime();
	//mat[0] is the pointer to the first element of the matrix, and the matrix is stored in row-major order
    cblas_dgemv(CblasRowMajor, CblasNoTrans, ndim, ndim, alpha, mat[0], ndim, vecA, 1, beta, vecB, 1);
    te = omp_get_wtime();
    printf("Matrix-vector multiplication (MKL) took %f seconds\n", te - ts);

    // Free allocated memory
    free(vecA);
    free(vecB);
    free(mat[0]);
    free(mat);

    return 0;
}

double fRand(double fMin, double fMax)
{
    double f = (double)rand() / ((double)RAND_MAX + 1.0);
    return fMin + f * (fMax - fMin);
}

