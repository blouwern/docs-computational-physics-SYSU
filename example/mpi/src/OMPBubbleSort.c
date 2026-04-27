#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <limits.h>

double fRand(double fMin, double fMax);
void bubbleSort_s(double *arr, int n);
void bubbleSort_p(double* arr, int n);

int main(int argc, char* argv[])
{
    int i, m = 30000;
    double* arr1, * arr2;
    double ts, te;

    srand(123);
    arr1 = (double*)malloc(m * sizeof(double));
    arr2 = (double*)malloc(m * sizeof(double));
    for (i = 0; i < m; i++) {
        arr1[i] = fRand(0.0, 1.0);
        arr2[i] = arr1[1];
    }

    ts = omp_get_wtime();
    bubbleSort_s(arr1, m);
    te = omp_get_wtime();
    printf("%d\t%f\n", m, te - ts);

    ts = omp_get_wtime();
    bubbleSort_p(arr2, m);
    te = omp_get_wtime();
    printf("%d\t%f\n", m, te - ts);

    //for (i = 0; i < m; i++) {
    //    printf("%d\t%f\n", i, arr[i]);
    //}

    free(arr1);
    free(arr2);

}

void bubbleSort_s(double *arr, int n)
{
    double temp;
    int len, i;

    for (len = n; len >= 2; len--)
        for (i = 0; i < len - 1; i++) { 
            if (arr[i] > arr[i + 1]) {
                temp = arr[i];
                arr[i] = arr[i + 1];
                arr[i + 1] = temp;
            }
        }
}

void bubbleSort_p(double *arr, int n){
    double temp;
    int k, i;
    #pragma omp parallel num_threads(4) \
    default(none) shared(arr, n) private(i, k, temp)
    for (k = 0; k < n; k++) {
        if (k % 2 == 0)
            #pragma omp for /*该指令不创建任何线程*/
            for (i = 1; i < n; i += 2) {
                if (arr[i - 1] > arr[i]) {
                    temp = arr[i - 1];
                    arr[i - 1] = arr[i];
                    arr[i] = temp;
                }
            }
        else
            #pragma omp for /*该指令不创建任何线程*/
            for (i = 1; i < n - 1; i += 2) {
                if (arr[i] > arr[i + 1]) {
                    temp = arr[i + 1];
                    arr[i + 1] = arr[i];
                    arr[i] = temp;
                }
            }
    }
}

double fRand(double fMin, double fMax)
{
    double f = (double)rand() / ((double)RAND_MAX + 1.0);
    return fMin + f * (fMax - fMin);
}