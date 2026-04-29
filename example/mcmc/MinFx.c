#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <float.h>

#define MAX_TEMP 1000.0     // Initial temperature
#define MIN_TEMP 0.0001     // Termination temperature
#define COOLING_FACTOR 0.95 // Cooling rate
#define SWAPS_PER_TEMP 200  // Iterations per temperature
#define NUM_RUNS 20         // Number of independent runs
#define SEARCH_RANGE 100.0  // Search domain [0, 100]

// Objective function (cosine summation)
double func(double x) {
    return cos(x) + cos(sqrt(2.0) * x) + cos(sqrt(3.0) * x) + 3.0;
}

// Enhanced simulated annealing algorithm
double simulated_annealing(double initial_x, double a, double b) {
    double temperature = MAX_TEMP;
    double current_x = initial_x;
    double best_x = current_x;
    double current_val = func(current_x);
    double best_val = current_val;
    double max_step = 10.0;  // Initial maximum step size

    while (temperature > MIN_TEMP) {
        for (int i = 0; i < SWAPS_PER_TEMP; i++) {
            // Generate neighbor solution with boundary handling
            double new_x = current_x + (2.0 * rand() / RAND_MAX - 1.0) * max_step;

            // Periodic boundary conditions
            if (new_x > b) new_x = a + fmod(new_x - a, b - a);
            if (new_x < a) new_x = b - fmod(a - new_x, b - a);

            double new_val = func(new_x);
            double delta = new_val - current_val;

            // Metropolis acceptance criterion
            if (delta < 0 || exp(-delta / temperature) > (double)rand() / RAND_MAX) {
                current_x = new_x;
                current_val = new_val;

                // Update historical best solution
                if (current_val < best_val) {
                    best_val = current_val;
                    best_x = current_x;
                }
            }
        }

        // Adaptive step size reduction
        max_step *= 0.99;
        temperature *= COOLING_FACTOR;
    }

    return best_x;  // Return best solution found
}

int main() {
    srand(time(NULL));
    double global_min = DBL_MAX;
    double global_min_x = 0;

    // Multiple independent optimization runs
    for (int run = 0; run < NUM_RUNS; ++run) {
        // Random initial position
        double initial_x = SEARCH_RANGE * (double)rand() / RAND_MAX;

        // Execute annealing process
        double found_x = simulated_annealing(initial_x, 0, SEARCH_RANGE);
        double found_val = func(found_x);

        // Track global minimum
        if (found_val < global_min) {
            global_min = found_val;
            global_min_x = found_x;
        }

        // Print run results
        printf("Run %2d: x=%-12.8f f(x)=%-12.8f\n",
            run + 1, found_x, found_val);
    }

    // Final results output
    printf("\nGlobal minimum found at:\nx = %.12f\nf(x) = %.12f\n",
        global_min_x, global_min);

    return 0;
}