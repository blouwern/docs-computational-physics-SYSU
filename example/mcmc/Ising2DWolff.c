#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdbool.h>
#include <time.h>

/* ---------- Simulation control ---------- */
// Set to 1 to use local Metropolis updates; set to 0 to use Wolff cluster updates.
#define USE_LOCAL_UPDATE 0

/* ---------- Global parameters ---------- */
double J = +1.0;               // ferromagnetic coupling
double Prob;                   // cluster addition probability (used only in cluster update)
double T;                      // temperature
int Lx, Ly;                    // lattice dimensions
int Ns;                        // total number of spins = Lx * Ly
int** S;                       // spin matrix (+1 or -1)
int Nw;                        // thermalization sweeps
int Nb;                        // number of bins for averaging
int Np;                        // measurements per bin
int N0;                        // measurement stride
bool** Cluster;                // marks spins already in the growing cluster (used only in cluster update)

/* ---------- Observables ---------- */
double magSum;                 // sum of |M|
double chiSum;                 // sum of M^2
double engSum;                 // sum of energy
double engSqSum;               // sum of energy^2
int nAvg;                      // number of measurements in current bin

double* Engy;                  // bin energies
double* Cv;                    // bin specific heats
double* Mz;                    // bin magnetizations
double* Xu;                    // bin susceptibilities

/* ---------- Function prototypes ---------- */
void initializeSpin(void);
void initializeCluster(void);
void growCluster(int i, int j, int CSpin);
void tryAdd(int i, int j, int CSpin);
void singleClusterUpdate(void);
void localUpdate(void);                     // Local Metropolis update (single spin flip)
void initializeObservables(void);
void measureObservables(void);
void storeObservables(int i);
void computeAverageError(double vBin[], double* vMean, double* vError);
void freeMemory(void);

/* ---------- Main program ---------- */
int main(void) {
    srand(time(NULL));          // seed random number generator

    // Simulation parameters
    Lx = 16;
    Ly = Lx;
    Ns = Lx * Ly;
    Nw = 2000 + USE_LOCAL_UPDATE * 4000;                  // thermalization sweeps
    Nb = 20;                    // number of bins
    Np = 20000;                 // measurements per bin
    N0 = 10 + USE_LOCAL_UPDATE * 10;                    // measure every N0 steps

    double avgEngy, errEngy, avgMz, errMz, avgCv, errCv, avgXu, errXu;

    // Loop over temperatures
    for (int k = 0; k < 100; k++) {
        T = 0.1 + 0.1 * k;      // temperature from 0.1 to 10.0

        initializeSpin();       // random initial configuration
        initializeCluster();    // allocate cluster matrix and bin arrays

        // Thermalization: perform Nw updates (type chosen by USE_LOCAL_UPDATE)
        for (int i = 0; i < Nw; i++) {
#if USE_LOCAL_UPDATE
            localUpdate();
#else
            singleClusterUpdate();
#endif
        }

        // Data collection over Nb bins
        for (int i = 0; i < Nb; i++) {
            initializeObservables();
            for (int j = 0; j < Np; j++) {
#if USE_LOCAL_UPDATE
                localUpdate();
#else
                singleClusterUpdate();
#endif
                if (j % N0 == 0)
                    measureObservables();
            }
            storeObservables(i);
        }

        // Compute averages and errors across bins
        computeAverageError(Engy, &avgEngy, &errEngy);
        computeAverageError(Cv, &avgCv, &errCv);
        computeAverageError(Mz, &avgMz, &errMz);
        computeAverageError(Xu, &avgXu, &errXu);

        // Append results to file
        FILE* fp = fopen("results.txt", "a");
        if (fp) {
            fprintf(fp, "%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\n",
                T, avgEngy, errEngy, avgMz, errMz, avgCv, errCv, avgXu, errXu);
            fclose(fp);
        }

        freeMemory();           // free dynamically allocated arrays
    }
    return 0;
}

/* ---------- Initialize spin configuration randomly ---------- */
void initializeSpin(void) {
    S = (int**)malloc(Lx * sizeof(int*));
    for (int i = 0; i < Lx; i++)
        S[i] = (int*)malloc(Ly * sizeof(int));

    for (int i = 0; i < Lx; i++)
        for (int j = 0; j < Ly; j++)
            S[i][j] = (rand() / (double)RAND_MAX < 0.5) ? +1 : -1;
}

/* ---------- Allocate cluster marker matrix and bin storage ---------- */
void initializeCluster(void) {
    Cluster = (bool**)malloc(Lx * sizeof(bool*));
    for (int i = 0; i < Lx; i++) {
        Cluster[i] = (bool*)malloc(Ly * sizeof(bool));
        for (int j = 0; j < Ly; j++)
            Cluster[i][j] = false;
    }

    // Wolff cluster addition probability (only used when USE_LOCAL_UPDATE == 0)
    Prob = 1.0 - exp(-2.0 * J / T);

    // Allocate bin arrays
    Engy = (double*)malloc(Nb * sizeof(double));
    Cv = (double*)malloc(Nb * sizeof(double));
    Mz = (double*)malloc(Nb * sizeof(double));
    Xu = (double*)malloc(Nb * sizeof(double));
    for (int i = 0; i < Nb; i++) {
        Engy[i] = 0.0;
        Cv[i] = 0.0;
        Mz[i] = 0.0;
        Xu[i] = 0.0;
    }
}

/* ---------- Grow the Wolff cluster from site (i,j) ---------- */
void growCluster(int i, int j, int CSpin) {
    Cluster[i][j] = true;
    S[i][j] = -S[i][j];          // flip spin inside the cluster

    // Periodic boundary neighbors
    int iPrev = (i == 0) ? Lx - 1 : i - 1;
    int iNext = (i == Lx - 1) ? 0 : i + 1;
    int jPrev = (j == 0) ? Ly - 1 : j - 1;
    int jNext = (j == Ly - 1) ? 0 : j + 1;

    // Try to add neighboring spins with same orientation
    if (!Cluster[iPrev][j]) tryAdd(iPrev, j, CSpin);
    if (!Cluster[iNext][j]) tryAdd(iNext, j, CSpin);
    if (!Cluster[i][jPrev]) tryAdd(i, jPrev, CSpin);
    if (!Cluster[i][jNext]) tryAdd(i, jNext, CSpin);
}

/* ---------- Attempt to add a neighboring spin to the cluster ---------- */
void tryAdd(int i, int j, int CSpin) {
    if (S[i][j] == CSpin && (double)rand() / RAND_MAX < Prob)
        growCluster(i, j, CSpin);
}

/* ---------- Perform one Wolff single-cluster update ---------- */
void singleClusterUpdate(void) {
    // Reset cluster markers
    for (int i = 0; i < Lx; i++)
        for (int j = 0; j < Ly; j++)
            Cluster[i][j] = false;

    // Pick a random seed spin
    int i = rand() % Lx;
    int j = rand() % Ly;
    growCluster(i, j, S[i][j]);
}

/* ---------- Local Metropolis update (single spin flip) ---------- */
void localUpdate(void) {
    // Choose a random lattice site
    int i = rand() % Lx;
    int j = rand() % Ly;

    // Neighbors with periodic boundary conditions
    int iPrev = (i == 0) ? Lx - 1 : i - 1;
    int iNext = (i == Lx - 1) ? 0 : i + 1;
    int jPrev = (j == 0) ? Ly - 1 : j - 1;
    int jNext = (j == Ly - 1) ? 0 : j + 1;

    // Energy change if spin (i,j) is flipped
    double dE = 2.0 * J * S[i][j] *
        (S[iPrev][j] + S[iNext][j] + S[i][jPrev] + S[i][jNext]);

    // Metropolis acceptance probability
    if (dE <= 0.0 || (double)rand() / RAND_MAX < exp(-dE / T))
        S[i][j] = -S[i][j];
}

/* ---------- Reset accumulators for a new bin ---------- */
void initializeObservables(void) {
    magSum = 0.0;
    chiSum = 0.0;
    engSum = 0.0;
    engSqSum = 0.0;
    nAvg = 0;
}

/* ---------- Measure energy and magnetization ---------- */
void measureObservables(void) {
    // Magnetization
    int M = 0;
    for (int i = 0; i < Lx; i++)
        for (int j = 0; j < Ly; j++)
            M += S[i][j];
    magSum += abs(M);
    chiSum += M * M;

    // Energy (nearest-neighbor bonds counted once per horizontal/vertical pair)
    double eng = 0.0;
    for (int i = 0; i < Lx; i++) {
        for (int j = 0; j < Ly; j++) {
            int iPrev = (i == 0) ? Lx - 1 : i - 1;
            int jPrev = (j == 0) ? Ly - 1 : j - 1;
            eng += -J * S[i][j] * S[iPrev][j]   // vertical bond
                - J * S[i][j] * S[i][jPrev];  // horizontal bond
        }
    }
    engSum += eng;
    engSqSum += eng * eng;
    nAvg++;
}

/* ---------- Store bin averages ---------- */
void storeObservables(int i) {
    Engy[i] = engSum / nAvg;
    Mz[i] = magSum / nAvg;
    // Specific heat per spin
    Cv[i] = (engSqSum / nAvg - Engy[i] * Engy[i]) / (Ns * T * T);
    // Susceptibility per spin
    Xu[i] = (chiSum / nAvg - Mz[i] * Mz[i]) / (Ns * T);
    // Normalize to per‑spin values
    Engy[i] /= Ns;
    Mz[i] /= Ns;
}

/* ---------- Jackknife average and error estimation ---------- */
void computeAverageError(double vBin[], double* vMean, double* vError) {
    double sum = 0.0;
    for (int i = 0; i < Nb; i++)
        sum += vBin[i];
    *vMean = sum / Nb;

    double err = 0.0;
    for (int i = 0; i < Nb; i++) {
        // Jackknife mean with bin i removed
        double avg = (Nb * (*vMean) - vBin[i]) / (Nb - 1);
        err += (avg - *vMean) * (avg - *vMean);
    }
    *vError = sqrt((Nb - 1) * err / Nb);
}

/* ---------- Free all dynamically allocated memory ---------- */
void freeMemory(void) {
    for (int i = 0; i < Lx; i++) {
        free(S[i]);
        free(Cluster[i]);
    }
    free(S);
    free(Cluster);
    free(Engy);
    free(Cv);
    free(Mz);
    free(Xu);
}