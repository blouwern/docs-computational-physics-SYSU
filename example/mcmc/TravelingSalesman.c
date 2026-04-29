#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#define NUM_CITIES 20  // Number of cities
#define MAX_TEMP 1000.0  // Initial temperature
#define MIN_TEMP 0.0001  // Minimum temperature
#define COOLING_FACTOR 0.95  // Cooling factor
#define SWAPS_PER_TEMP 100  // Number of swaps per temperature

// Function to calculate the distance between two cities (Assuming Euclidean distance)
double distance(int city1, int city2, double cities[NUM_CITIES][2]) {
    double x1 = cities[city1][0];
    double y1 = cities[city1][1];
    double x2 = cities[city2][0];
    double y2 = cities[city2][1];
    return sqrt(pow(x2 - x1, 2) + pow(y2 - y1, 2));
}

// Function to calculate the total distance of a path
double total_distance(int path[], double cities[NUM_CITIES][2]) {
    double total = 0.0;
    for (int i = 0; i < NUM_CITIES - 1; i++) {
        total += distance(path[i], path[i + 1], cities);
    }
    total += distance(path[NUM_CITIES - 1], path[0], cities); // Return to the starting city
    return total;
}

// Function to generate a random initial path
void generate_initial_path(int path[]) {
    for (int i = 0; i < NUM_CITIES; i++) {
        path[i] = i;
    }
    // Shuffle the path using Fisher-Yates shuffle(Ï´ÅÆ) algorithm
    for (int i = NUM_CITIES - 1; i > 0; i--) {
        int j = rand() % (i + 1);
        int temp = path[i];
        path[i] = path[j];
        path[j] = temp;
    }
}

// Simulated Annealing algorithm
void simulated_annealing(double cities[NUM_CITIES][2]) {
    int current_path[NUM_CITIES];
    int new_path[NUM_CITIES];
    int ncout;
    double current_distance, new_distance;
    double temperature = MAX_TEMP;

    // Generate initial random path
    generate_initial_path(current_path);
    current_distance = total_distance(current_path, cities);

    ncout = 0;
    while (temperature > MIN_TEMP) {
        for (int i = 0; i < SWAPS_PER_TEMP; i++) {
            // Generate a new random neighboring path
            int rand_city1 = rand() % NUM_CITIES;
            int rand_city2 = rand() % NUM_CITIES;
            while (rand_city1 == rand_city2) {
                rand_city2 = rand() % NUM_CITIES;
            }
            for (int j = 0; j < NUM_CITIES; j++) {
                new_path[j] = current_path[j];
            }
            // Swap two random cities
            int temp = new_path[rand_city1];
            new_path[rand_city1] = new_path[rand_city2];
            new_path[rand_city2] = temp;

            // Calculate distances
            new_distance = total_distance(new_path, cities);
            double delta = new_distance - current_distance;

            // If the new path is better or accepted by the probability, update the current path
            if (delta < 0 || exp(-delta / temperature) >((double)rand() / RAND_MAX)) {
                for (int j = 0; j < NUM_CITIES; j++) {
                    current_path[j] = new_path[j];
                }
                current_distance = new_distance;
            }
            
        }
        ncout += 1;
        if(ncout < 10000) printf("%d\t%f\t%f\n", ncout, temperature, current_distance);
        // Cooling the temperature
        temperature *= COOLING_FACTOR;
    }

    // Print the best path found
    printf("Best path found:\n");
    for (int i = 0; i < NUM_CITIES; i++) {
        printf("%d ", current_path[i]);
    }
    printf("\nTotal distance: %f\n", current_distance);
}

int main() {
    double cities[NUM_CITIES][2];

    // Generate random coordinates for cities
    srand(time(NULL));
    for (int i = 0; i < NUM_CITIES; i++) {
        cities[i][0] = (double)rand() / RAND_MAX * 200.0; // x-coordinate (0 to 100)
        cities[i][1] = (double)rand() / RAND_MAX * 200.0; // y-coordinate (0 to 100)
    }

    simulated_annealing(cities);

    return 0;
}