#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#define PI 3.14159265358979323846

double normal(double x, double mu, double sigma) {
    return exp(-pow(x - mu, 2) / (2 * pow(sigma, 2))); // / sqrt(2 * PI * pow(sigma, 2));
}

int main() {

    double x = 0.0;
    double sigma = 1.0;
    double mu = 0.0;
    double step = 3.0;
    int n = 10000;
    int nacc = 0;
    FILE* fp;

    srand(time(NULL));

    fopen_s(&fp, "output.txt", "w");
    double sum = 0;
    for (int i = 0; i < n; i++) {
        double y = x + 2.0 * (rand() / (double)RAND_MAX - 0.5) * step;
        double alpha = fmin(1, normal(y, mu, sigma) / normal(x, mu, sigma));
        if ((rand() / (double)RAND_MAX) < alpha) {
            x = y;
            nacc++;
        }
        sum += pow(x - mu, 2);
        fprintf(fp, "%d\t%f\t%f\n", i, x, sum / (double)(i+1));
    }
    fclose(fp);
    printf("Accepted ratio: %f\n", (double)nacc / n);

    return 0;
}
