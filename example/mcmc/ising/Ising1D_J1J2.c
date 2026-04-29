#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

/*========================
  PCG32 random generator
========================*/
static uint64_t pcg_state = 0x853c49e6748fea9bULL;
static uint64_t pcg_inc = 0xda3e39cb94b95bdbULL;

uint32_t pcg32_random()
{
    uint64_t oldstate;
    uint32_t xorshifted, rot;

    oldstate = pcg_state;
    pcg_state = oldstate * 6364136223846793005ULL + (pcg_inc | 1ULL);

    xorshifted = (uint32_t)(((oldstate >> 18u) ^ oldstate) >> 27u);
    rot = (uint32_t)(oldstate >> 59u);

    return (xorshifted >> rot) | (xorshifted << ((~rot + 1u) & 31u));
}

void pcg32_srandom(uint64_t initstate, uint64_t initseq)
{
    pcg_state = 0U;
    pcg_inc = (initseq << 1u) | 1u;
    pcg32_random();
    pcg_state += initstate;
    pcg32_random();
}

/* uniform random number in [0,1) */
double rand01()
{
    return ldexp((double)pcg32_random(), -32);
}

/* uniform integer in [0, bound-1], unbiased */
int rand_int(int bound)
{
    uint32_t threshold, r;
    uint32_t ubound;

    ubound = (uint32_t)bound;
    threshold = (~ubound + 1u) % ubound;

    for (;;) {
        r = pcg32_random();
        if (r >= threshold) {
            return (int)(r % ubound);
        }
    }
}

/*========================
  Parameters
========================*/
#define Lx 16
#define Nw 20000
#define Np 200000
#define Nb 100
#define N0 10

double J1 = 1.0;
double J2 = 1.0;
double T = 2.0;

/* fac = 1.0  -> S = +-1
   fac = 0.5  -> S = +-1/2 */
double fac = 1.0;

/*========================
  Utilities
========================*/
int pbc(int i)
{
    while (i < 0)  i += Lx;
    while (i >= Lx) i -= Lx;
    return i;
}

double sign_stag(int j)
{
    if (j % 2 == 0) return 1.0;
    else return -1.0;
}

double sign_p4_even(int j)
{
    /* j = 0,2,4,6,... -> (-1)^(j/2) */
    if ((j / 2) % 2 == 0) return 1.0;
    else return -1.0;
}

double sign_p4_odd(int j)
{
    /* j = 1,3,5,7,... -> (-1)^((j-1)/2) */
    if (((j - 1) / 2) % 2 == 0) return 1.0;
    else return -1.0;
}

/*========================
  Initialization
========================*/
void initialize(int spin[])
{
    int i;
    for (i = 0; i < Lx; i++) {
        spin[i] = (rand01() < 0.5) ? 1 : -1;
    }
}

/*========================
  Total energy
  Standard J1-J2 chain:
  H = sum_i [ J1*S_i*S_{i+1} + J2*S_i*S_{i+2} ]
  with S_i = fac * spin[i], spin[i] = +-1
========================*/
double total_energy(int spin[])
{
    int i, nn, nnn;
    double etot = 0.0;
    double ff = fac * fac;

    for (i = 0; i < Lx; i++) {
        nn = pbc(i + 1);
        nnn = pbc(i + 2);

        etot += J1 * ff * spin[i] * spin[nn];
        etot += J2 * ff * spin[i] * spin[nnn];
    }

    return etot;
}

/*========================
  Delta E for flipping spin[ip]
========================*/
double delta_energy(int spin[], int ip)
{
    int nn1, nn2, nnn1, nnn2;
    double ff, local_sum, dE;

    nn1 = pbc(ip - 1);
    nn2 = pbc(ip + 1);
    nnn1 = pbc(ip - 2);
    nnn2 = pbc(ip + 2);

    ff = fac * fac;

    local_sum = J1 * (spin[nn1] + spin[nn2])
        + J2 * (spin[nnn1] + spin[nnn2]);

    dE = -2.0 * ff * spin[ip] * local_sum;

    return dE;
}

/*========================
  One Metropolis move
========================*/
void mcmove(int spin[], double* energy)
{
    int ip;
    double dE, r;

    ip = rand_int(Lx);
    dE = delta_energy(spin, ip);
    r = rand01();

    if (dE <= 0.0 || r < exp(-dE / T)) {
        spin[ip] = -spin[ip];
        *energy += dE;
    }
}

/*========================
  Observables
========================*/
double magnetization_uniform(int spin[])
{
    int i;
    double mz = 0.0;

    for (i = 0; i < Lx; i++) {
        mz += fac * spin[i];
    }

    return mz / (double)Lx;
}

double magnetization_neel(int spin[])
{
    int i;
    double ms1 = 0.0;

    for (i = 0; i < Lx; i++) {
        ms1 += sign_stag(i) * fac * spin[i];
    }

    return fabs(ms1) / (double)Lx;
}

double magnetization_period4(int spin[])
{
    int i;
    double me = 0.0;
    double mo = 0.0;

    for (i = 0; i < Lx; i++) {
        if (i % 2 == 0) {
            me += sign_p4_even(i) * fac * spin[i];
        }
        else {
            mo += sign_p4_odd(i) * fac * spin[i];
        }
    }

    return (fabs(me) + fabs(mo)) / (double)Lx;
}

/*========================
  Jackknife over bins
========================*/
void computeAverageError(double vBin[], double* vMean, double* vError)
{
    int i;
    double sum, avg, err;

    sum = 0.0;
    for (i = 0; i < Nb; i++) {
        sum += vBin[i];
    }
    *vMean = sum / (double)Nb;

    err = 0.0;
    for (i = 0; i < Nb; i++) {
        avg = (Nb * (*vMean) - vBin[i]) / (double)(Nb - 1);
        err += (avg - (*vMean)) * (avg - (*vMean));
    }

    *vError = sqrt((Nb - 1.0) * err / (double)Nb);
}

/*========================
  Main
========================*/
int main(int argc, char* argv[])
{
    int i, k, m;
    int spin[Lx];
    int nmeas;

    double Etot;

    double Engy[Nb];
    double Cv[Nb];
    double Ms1[Nb];
    double Ms2[Nb];
    double Mz[Nb];
    double Chi[Nb];

    double sumE, sumE2, sumM, sumM2, sumMs1, sumMs2;
    double aveE, aveE2, aveM, aveM2;

    double avgEngy, errEngy;
    double avgCv, errCv;
    double avgMz, errMz;
    double avgMs1, errMs1;
    double avgMs2, errMs2;
    double avgChi, errChi;

    FILE* fp;

    /* seed PCG */
    pcg32_srandom((uint64_t)time(NULL), ((uint64_t)clock() << 1) | 1ULL);

    if (fopen_s(&fp, "results.txt", "w") != 0) {
        printf("Error: cannot open results.txt for writing.\n");
        return 1;
    }

    fprintf(fp, "# Lx=%d Nw=%d Np=%d Nb=%d N0=%d fac=%g\n", Lx, Nw, Np, Nb, N0, fac);
    fprintf(fp, "# T\tJ1\tJ2\tE\tE_err\tCv\tCv_err\tMz\tMz_err\tMs1\tMs1_err\tMs2\tMs2_err\tChi\tChi_err\n");
    fclose(fp);

    for (m = 0; m <= 100; m++) {
        T = 0.02 + 0.02 * m;

        for (i = 0; i < Nb; i++) {
            Engy[i] = 0.0;
            Cv[i] = 0.0;
            Ms1[i] = 0.0;
            Ms2[i] = 0.0;
            Mz[i] = 0.0;
            Chi[i] = 0.0;
        }

        initialize(spin);
        Etot = total_energy(spin);

        /* Warm-up */
        for (i = 0; i < Nw; i++) {
            mcmove(spin, &Etot);
        }

        /* Binning */
        for (k = 0; k < Nb; k++) {
            sumE = 0.0;
            sumE2 = 0.0;
            sumM = 0.0;
            sumM2 = 0.0;
            sumMs1 = 0.0;
            sumMs2 = 0.0;
            nmeas = 0;

            for (i = 1; i <= Np; i++) {
                mcmove(spin, &Etot);

                if (i % N0 == 0) {
                    double mz, ms1, ms2;

                    mz = magnetization_uniform(spin);
                    ms1 = magnetization_neel(spin);
                    ms2 = magnetization_period4(spin);

                    sumE += Etot;
                    sumE2 += Etot * Etot;
                    sumM += mz;
                    sumM2 += mz * mz;
                    sumMs1 += ms1;
                    sumMs2 += ms2;

                    nmeas++;
                }
            }

            aveE = sumE / (double)nmeas;
            aveE2 = sumE2 / (double)nmeas;
            aveM = sumM / (double)nmeas;
            aveM2 = sumM2 / (double)nmeas;

            Engy[k] = aveE / (double)Lx;
            Cv[k] = (aveE2 - aveE * aveE) / ((double)Lx * T * T);
            Mz[k] = fabs(aveM);
            Chi[k] = (double)Lx * (aveM2 - aveM * aveM) / T;
            Ms1[k] = sumMs1 / (double)nmeas;
            Ms2[k] = sumMs2 / (double)nmeas;
        }

        computeAverageError(Engy, &avgEngy, &errEngy);
        computeAverageError(Cv, &avgCv, &errCv);
        computeAverageError(Mz, &avgMz, &errMz);
        computeAverageError(Ms1, &avgMs1, &errMs1);
        computeAverageError(Ms2, &avgMs2, &errMs2);
        computeAverageError(Chi, &avgChi, &errChi);

        if (fopen_s(&fp, "results.txt", "a") != 0) {
            printf("Error: cannot open results.txt for append.\n");
            return 1;
        }

        fprintf(fp,
            "%12.8f\t%12.8f\t%12.8f\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\n",
            T, J1, J2,
            avgEngy, errEngy,
            avgCv, errCv,
            avgMz, errMz,
            avgMs1, errMs1,
            avgMs2, errMs2,
            avgChi, errChi);
        fclose(fp);

        printf("T = %8.4f finished : E = %12.8f  Cv = %12.8f  Ms1 = %12.8f  Ms2 = %12.8f\n",
            T, avgEngy, avgCv, avgMs1, avgMs2);
    }

    return 0;
}