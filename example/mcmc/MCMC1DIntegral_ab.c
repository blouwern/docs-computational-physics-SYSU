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

// Importance sampling probability density function
double pxfunc(double x) {
    return exp(-x * x / 2); // / sqrt(2 * PI * pow(sigma, 2));
}

double pxinvfunc(double x) {
    return exp(x * x / 2); 
}

// Weight function
double gxfunc(double x) {
    return (2.0 + x * x); //sqrt(2.0 * PI)* (2.0 + x * x);
}

// Function to calculate mean and error using Jackknife method
void jackknife(double* data, int n, double* rmean, double* rerr) {
    // Calculate the total sum of the original data
    double total = 0.0;
    for (int i = 0; i < n; i++) {
        total += data[i];
    }
    // Calculate the mean of the original data
    double mean = total / n;
    *rmean = mean;

    // Calculate the error using the Jackknife method
    double sum_sq = 0.0;
    for (int i = 0; i < n; i++) {
        // Remove the i-th data point and calculate the sum of the remaining data
        double sum_jk = total - data[i];
        // Calculate the mean of the remaining data
        double mean_jk = sum_jk / (n - 1);
        // Calculate the square of the deviation
        double deviation = mean_jk - mean;
        sum_sq += deviation * deviation;
    }

    // Calculate the error using the Jackknife formula
    double error = sqrt(sum_sq * (n - 1) / n);
    *rerr = error;
}

int main() {

    double x = 0.0, xp = 0.0, xstep = 0.1;
    double xl = -1.0, xu = 1.0, area = 0.0;;
    double rmean = 0.0, rerr = 0.0;
    double sum = 0.0, rnorm = 0.0, alpha = 0.0;
    int i, k;
    int nwarm = 2000;   // Number of warm-up iterations
    int nbin = 100;     // Number of bins for result storage
    int nsweep = 200000; // Number of sweeps per bin
    int nskip = 10;     // Number of iterations to skip between samples
    int nacc = 0;       // Number of accepted moves
    int neff = 0;       // Number of effective samples
    FILE* fp;

    double* rbin = (double*)malloc(nbin * sizeof(double));

    srand(time(NULL));

    area = xu - xl;

    x = 0.0;
    fopen_s(&fp, "binvalues.txt", "w");
    // Main loop over bins
    for (k = 0; k < nbin; k++) {
        sum = 0.0;    // Reset the sum for integral estimation
        rnorm = 0.0;  // Reset the sum for normalization of p(x)
        neff = 0;     // Reset effective sample count
        // Loop over sweeps
        for (i = 0; i < nsweep; i++) {
            xp = x + fRand(-1.0, 1.0) * xstep; // Generate candidate point
            //if (xp < xl) xp = 2.0 + xp;
            //if (xp > xu) xp = xp - 2.0;
            alpha = pxfunc(xp) / pxfunc(x); // Calculate acceptance probability
            if (xp >= xl && xp <= xu && fRand(0.0, 1.0) <= alpha) { // Accept or reject the move
            //if (fRand(0.0, 1.0) <= alpha) {
                x = xp;
                nacc++;
            }
            if (i % nskip == 0) {
                sum += gxfunc(x); // Accumulate integral estimate
                rnorm += pxinvfunc(x); // Normalize the p(x) using MC
                neff++;
            }
        }
        rnorm = rnorm / (double)(neff);
        rbin[k] = (area / rnorm) * sum / (double)(neff);
        // Write bin results to file
        fprintf(fp, "%d\t%f\n", k, rbin[k]);

    }
    fclose(fp);

    jackknife(rbin, nbin, &rmean, &rerr);

    // Print acceptance ratio
    printf("Accepted ratio: %f\n", (double)nacc / (nbin * nsweep));
    printf("The result of the 1D integral: %f\t%f\n", rmean, rerr);

    free(rbin);

    return 0;
}



