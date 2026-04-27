#include "mpi.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

double fRand(double fMin, double fMax) {
    return fMin + (rand() / (double)RAND_MAX) * (fMax - fMin);
}

int main(int argc, char* argv[]) {
    int nprc, myid, ndim = 10000;
    double swtime, ewtime;
    double* vec_input, * vec_result, * worker_row;
    double** mat;
    MPI_Status status;

    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &nprc);
    MPI_Comm_rank(MPI_COMM_WORLD, &myid);
    swtime = MPI_Wtime();

    // Seed random number generator
    srand(time(NULL) + myid);

    // Allocate and initialize input vector
    vec_input = (double*)malloc(ndim * sizeof(double));
    if (!vec_input) { // If vec_input is a null pointer, !vec_input evaluates to true
        MPI_Abort(MPI_COMM_WORLD, -1);
    }

    // Master generates and broadcasts input vector
    if (myid == 0) {
        for (int i = 0; i < ndim; i++) {
            vec_input[i] = fRand(0.0, 1.0);
        }
    }
    MPI_Bcast(vec_input, ndim, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    if (myid == 0) {  // Master process
        // Allocate and initialize full matrix
        mat = (double**)malloc(ndim * sizeof(double*));
        mat[0] = (double*)malloc(ndim * ndim * sizeof(double));
        for (int i = 1; i < ndim; i++) {
            mat[i] = mat[0] + i * ndim;
        }
        for (int i = 0; i < ndim; i++) {
            for (int j = 0; j < ndim; j++) {
                mat[i][j] = fRand(0.0, 1.0);
            }
        }

        vec_result = (double*)malloc(ndim * sizeof(double));

        // Distribute initial work to slaves
        int active_workers = 0;
        for (int i = 1; i < nprc && i <= ndim; i++) {
            MPI_Send(mat[i - 1], ndim, MPI_DOUBLE, i, i, MPI_COMM_WORLD);
            active_workers++;
        }

        // Manage work distribution and collection
        int rows_completed = active_workers;
        double result;

        while (active_workers > 0) {
            MPI_Recv(&result, 1, MPI_DOUBLE, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &status);
            int row_index = status.MPI_TAG - 1;
            vec_result[row_index] = result;

            // Send new work if available
            if (rows_completed < ndim) {
                MPI_Send(mat[rows_completed], ndim, MPI_DOUBLE, status.MPI_SOURCE, rows_completed + 1, MPI_COMM_WORLD);
                rows_completed++;
            }
            else {
                // Send termination signal (tag 0)
                MPI_Send(mat[0], 0, MPI_DOUBLE, status.MPI_SOURCE, 0, MPI_COMM_WORLD);
                active_workers--;
            }
        }

        // Print results
        printf("Result vector (first 5 elements):\n");
        for (int i = 0; i < 5 && i < ndim; i++) {
            printf("%8.6f  ", vec_result[i]);
        }
        printf("\n");

        ewtime = MPI_Wtime();
        printf("Total time: %f seconds\n", ewtime - swtime);

        // Cleanup
        free(mat[0]);
        free(mat);
        free(vec_result);
    }
    else {  // Slave processes
        worker_row = (double*)malloc(ndim * sizeof(double));
        double local_result;

        while (1) {
            MPI_Recv(worker_row, ndim, MPI_DOUBLE, 0, MPI_ANY_TAG, MPI_COMM_WORLD, &status);

            if (status.MPI_TAG == 0) break;  // Termination signal

            local_result = 0.0;
            for (int i = 0; i < ndim; i++) {
                local_result += worker_row[i] * vec_input[i];
            }

            MPI_Send(&local_result, 1, MPI_DOUBLE, 0, status.MPI_TAG, MPI_COMM_WORLD);
        }

        free(worker_row);
    }

    free(vec_input);
    MPI_Finalize();
    return 0;
}