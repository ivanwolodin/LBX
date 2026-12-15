#include <iostream>

using std::cout;
using std::endl;

#include "constants.h"
#include "output.h"
#include "lbm.h"
#include "initial_distribution.h"


int main() {
    cout << "Lattice Boltzmann Equation: D2Q9 (D2Q5-temperature) Model Simulation. MRT REV-model for heat transfer in porous media" << endl;

    initial_distribution();
    dump_initial_params();
    output_field(1, "k");
    output_field(1, "eps");
    for (int step_time = 1; step_time < steps_number; ++step_time) {
        // cout << step_time << endl;
        take_step();

        output_fields(step_time);

        if ((is_converged() or step_time > 9000000) and step_time > 3000000){
            break;
        }
        else{
            save_previous_fields();
        }
    }
    dump_all_fields(911);
    cout << "Simulation stopped" << endl;
}
