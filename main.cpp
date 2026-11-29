#include <iostream>

#include "constants.h"
#include "output.h"
#include "lbm.h"
#include "initial_distribution.h"

using std::cout;
using std::endl;


int main() {
    cout << "Lattice Boltzmann Equation: D2Q9 Model Simulation" << endl;
    cout << "Flow in a channel" << endl << endl << endl;

    initial_distribution();
    for (int step_time = 1; step_time < steps_number + 1; ++step_time) {
        take_step();

        output_fields(step_time);
        cout << step_time << endl;
    }

    cout << "Simulation stopped" << endl;
}
