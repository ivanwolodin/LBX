#include <iostream>
#include "profiler.h"
using std::cout;
using std::endl;

#include "constants.h"
#include "output.h"
#include "lbm.h"
#include "initial_distribution.h"
LBMProfiler profiler;

int main() {
    cout << "Lattice Boltzmann Equation: D2Q9 Model Simulation" << endl;

    initial_distribution();
    dump_initial_params();
    profiler.reserve(steps_number);
    for (int step_time = 1; step_time < steps_number + 1; ++step_time) {
        take_step(profiler);

        output_fields(step_time);
        // cout << step_time << endl;
    }
    profiler.save(".");

    cout << "Simulation stopped" << endl;
    cout << "And you are nice" << endl;
}
