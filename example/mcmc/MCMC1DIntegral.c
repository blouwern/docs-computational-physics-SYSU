#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#define PI 3.14159265358979323846

// Function to generate a random number between fMin and fMax
double fRand(double fMin, double fMax)
{
    double f = (double)rand() / ((double)RAND_MAX + 1.0);
    return fMin + f * (fMax - fMin);
}

double gGaussian(double mean, double stdDev) {
    static double spare;
    static int hasSpare = 0;

    if (hasSpare) {
        hasSpare = 0;
        return spare * stdDev + mean;
    }
    else {
        double u, v, s;
        do {
            u = (rand() / ((double)RAND_MAX)) * 2.0 - 1.0;
            v = (rand() / ((double)RAND_MAX)) * 2.0 - 1.0;
            s = u * u + v * v;
        } while (s >= 1.0 || s == 0.0);
        s = sqrt(-2.0 * log(s) / s);
        spare = v * s;
        hasSpare = 1;
        return mean + stdDev * u * s;
    }
}

// Importance sampling probability density function
double pxfunc(double x) {
    return exp(-x * x / 2); // / sqrt(2 * PI * pow(sigma, 2));
}

// Weight function
double gxfunc(double x) {
    return sqrt(2 * PI) * (2.0 + x * x);
}

double jackknife(double* data, int n) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        double sum_jk = 0.0;
        for (int j = 0; j < n; j++) {
            if (j != i) {
                sum_jk += data[j];
            }
        }
        sum += pow(sum_jk / (n - 1) - (sum_jk + data[i]) / n, 2);
    }
    return sqrt(sum * (n - 1) / n);
}

int main() {

    double x = 0.0, xp = 0.0, xstep = 1.0;
    double sigma = 1.0, mu = 0.0;
    int i, j, k;
    int nwarm = 2000;   // Number of warm-up iterations
    int nbin = 200;     // Number of bins for result storage
    int nsweep = 200000; // Number of sweeps per bin
    int nskip = 20;     // Number of iterations to skip between samples
    int nacc = 0;       // Number of accepted moves
    int neff = 0, ntot = 0;       // Number of effective samples
    double rmean = 0.0, rvar = 0.0, rerr = 0.0;
    FILE* fp;

    double *rbin = (double*)malloc(nbin * sizeof(double));

    srand(time(NULL));

    x = 0.0;
    fopen_s(&fp, "binvalues.txt", "w");
    // Main loop over bins
    for (k = 0; k < nbin; k++) {
        double sum = 0;  // Reset the sum for integral estimation
        neff = 0;        // Reset effective sample count
        // Loop over sweeps
        for (i = 0; i < nsweep; i++) {
            double xp = x + fRand(-1.0, 1.0) * xstep; // Generate candidate point
            double alpha = pxfunc(xp) / pxfunc(x); // Calculate acceptance probability
            if (fRand(0.0, 1.0) <= alpha) { // Accept or reject the move
                x = xp;
                nacc++;
            }
            //x = gGaussian(0.0, 1.0);
            if (i % nskip == 0) {
                sum += gxfunc(x); // Accumulate integral estimate
                rmean += gxfunc(x);
                rvar += pow(gxfunc(x), 2);
                neff++;
                ntot++;
            }
        }
        rbin[k] = sum / (double)(neff);
        // Write bin results to file
        fprintf(fp, "%d\t%f\n", k, rbin[k]);
    }
    fclose(fp);

    rerr = jackknife(rbin, nbin);

    // Print acceptance ratio
    printf("Accepted ratio: %f\n", (double)nacc / (nbin * nsweep));
    printf("The result of the 1D integral: %f\t%f\t%f\n", rmean / (double)ntot, \
          sqrt(((rvar / (double)ntot) - pow(rmean / (double)ntot, 2))/(ntot - 1.0)), rerr);

    free(rbin);

    return 0;
}
