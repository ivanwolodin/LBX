#include <iostream>

#include "constants.h"
#include "fields.h"
#include "initial_distribution.h"
#include "lbm.h"
#include "output.h"

using std::cout;
using std::endl;

int main() {
    cout << "Lattice Boltzmann Equation: D2Q9 (D2Q5-temperature) Model Simulation. "
            "MRT REV-model for heat transfer in porous media"
         << endl;

    // prepare_output_directory();
    initial_distribution();
    dump_initial_params();
    output_fields(0);
    output_field(1, "eps");

    for (int step_time = 1; step_time < steps_number; ++step_time) {
        take_step();
        if (pressure_normalization_period > 0 && step_time % pressure_normalization_period == 0) {
            normalize_mean_pressure();
        }
        output_fields(step_time);

        // Невязки считаются на каждом шаге: они пишутся в файлы eps_*.txt
        // (в output_fields -- значения, посчитанные на предыдущем шаге).
        const bool converged = is_converged();
        if (step_time > min_steps_before_stop && (converged || step_time > force_stop_step)) {
            break;
        }
        save_previous_fields();
    }

    dump_all_fields(final_dump_tag);
    cout << "Simulation stopped" << endl;
}
