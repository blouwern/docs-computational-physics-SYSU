#include <omp.h>
#include <stdio.h>
#include <math.h>
#include <time.h>

double f(long int i) {
	long int j, start = i * (i + 1) / 2, finish = start + i;
	double return_val = 0.0;
	for (j = start; j <= finish; j++) {
		return_val += sin(j);
	}
	return return_val;
}

int main(int argc, char* argv[])
{
	int k, nth, m = 30000;
	long int i;
	double sum, ts, te;

	for (k = 0; k <= 12; k++) {
		nth = k * 2;
		if (k == 0) nth = 1;
		omp_set_num_threads(nth);

		ts = omp_get_wtime();
		sum = 0.0;

		omp_set_num_threads(4);
        #pragma omp parallel for reduction(+:sum) private(i) \
		schedule(guided)
		for (i = 0; i < 20; i++) {
			sum += f(i);
		}
		te = omp_get_wtime();

		printf("%d\t%f\t%f\n", k, te - ts, sum);
	}
}