#pragma once

#include <cmath>
#include <iostream>
#include <stdlib.h>
#include "constants.h"
#include "velocity.h"
#include "temperature.h"


using std::endl;
using std::cout;
using std::sqrt;


void compute_total_force(){
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            if (eps[i][j] == 1.0){
                F_eps = 0;
                module_velocity = 0.0; // not important if F_eps = 0
            }
            else {
                F_eps = 1*(1.75) / (sqrt(150.0 * eps[i][j] * eps[i][j] * eps[i][j]));
                module_velocity = sqrt((u[i][j][0] * u[i][j][0]) + (u[i][j][1] * u[i][j][1]));
            }

            total_force[i][j][0] = -((eps[i][j] * viscosity) / permeability_x) * u[i][j][0] -
                                   ((eps[i][j] * F_eps) / sqrt(permeability_x)) * module_velocity * u[i][j][0] +
                                   eps[i][j] * body_force[i][j][0];

            total_force[i][j][1] = -((eps[i][j] * viscosity) / permeability_y) * u[i][j][1] -
            ((eps[i][j] * F_eps) / sqrt(permeability_y)) * module_velocity * u[i][j][1] +
            eps[i][j] * body_force[i][j][1];

        }
    }
}


// void compute_density() {
//     #pragma omp parallel for  
//     for (int i = 0; i <= Nx - 1; i++) {
//         for (int j = 0; j <= Ny - 1; j++) {
//             temporary_var_for_rho = 0.0;
//             for (int k = 0; k < Nc; k++) {
//                 temporary_var_for_rho += f[i][j][k];
//             }
//             rho[i][j] = temporary_var_for_rho;
//             inversed_rho[i][j] = 1.0 / rho[i][j];
//         }
//     }
// //    for (int j = 0; j <= Ny - 1; j++) {
// //        rho[0][j] = ((1) / (1 - u_x0)) *
// //                    (f[0][j][0] + f[0][j][2] + f[0][j][4] + 2 * (f[0][j][3] + f[0][j][6] + f[0][j][7]));
// //    }
// }



void pressure_grad(){
    double pressure = 0.00001;
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            f[i][j][1] += pressure;
            f[i][j][5] += pressure;
            f[i][j][8] += pressure;

            f[i][j][6] -= pressure;
            f[i][j][3] -= pressure;
            f[i][j][7] -= pressure;
        }
    }
}

void integral_params() {
    total_velocity = 0.0;
    total_density = 0.0;
    total_temperature = 0.0;
    #pragma omp parallel for collapse(2)
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            total_velocity += sqrt(u[i][j][0] * u[i][j][0] + u[i][j][1] * u[i][j][1]);
            total_density += rho[i][j];
            total_pressure += pressure[i][j];
            total_temperature += temperature[i][j];
        }
    }
    total_temperature /= (Nx * Ny);
    total_density /= (Nx * Ny);
    total_velocity /= (Nx * Ny);
    total_pressure /= (Nx * Ny);

}

void output_integral_params() {
    cout<<"total_velocity = "<< total_velocity  <<endl;
    cout<<"total_temperature = "<< total_temperature  <<endl;
    cout<<"total_pressure = "<< total_pressure  <<endl;
    cout<<"total_density = "<< total_density  <<endl;
    cout<<"Nu_averaged_bottom = "<< Nu_averaged_bottom <<endl;
    cout<<"Nu_averaged_upper = "<< Nu_averaged_upper <<endl;
    cout<<"eps_x = "<< eps_x_current <<endl;
    cout<<"eps_y = "<< eps_y_current <<endl;
    cout<<"eps_T = "<< eps_T_current <<endl;
    
}


bool check_if_nan(){
    if (total_velocity != total_velocity or total_density != total_density){
        return true;
    }
    if (abs(total_velocity) > 100000 or abs(total_temperature) > 100000){
        return true;
    }
    return false;
}

bool is_converged() {
    double numerator_x = 0.0, denominator_x = 0.0;
    double numerator_y = 0.0, denominator_y = 0.0;
    double numerator_T = 0.0, denominator_T = 0.0;

    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {
            // скорость по x и y
            numerator_x += pow(u[i][j][0] - u_previous[i][j][0], 2);
            denominator_x += pow(u_previous[i][j][0], 2);

            numerator_y += pow(u[i][j][1] - u_previous[i][j][1], 2);
            denominator_y += pow(u_previous[i][j][1], 2);

            // температура
            numerator_T += pow(temperature[i][j] - temperature_previous[i][j], 2);
            denominator_T += pow(temperature_previous[i][j], 2);

        }
    }

    eps_x_current = sqrt(numerator_x / (denominator_x + 1e-16));
    eps_y_current = sqrt(numerator_y / (denominator_y + 1e-16));
    eps_T_current = sqrt(numerator_T / (denominator_T + 1e-16));

    return (eps_x_current <= convergence_criterion) &&
           (eps_y_current <= convergence_criterion) &&
           (eps_T_current <= convergence_criterion);
}

void save_previous_velocity(){
    #pragma omp parallel for collapse(2)
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            u_previous[i][j][0] = u[i][j][0];
            u_previous[i][j][1] = u[i][j][1];
        }
    }
}

void save_previous_temperature(){
    #pragma omp parallel for collapse(2)
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            temperature_previous[i][j] = temperature[i][j];
        }
    }
}


void save_previous_fields(){
    save_previous_velocity();
    save_previous_temperature();
}


void compute_body_force(){
    #pragma omp parallel for collapse(2)
    
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            double temp_term = g_beta_t * (temperature[i][j] - temperature_ref);
            body_force[i][j][0] = rho[i][j] * (- temp_term) * 0.0;
            body_force[i][j][1] = -rho[i][j] * (- temp_term);
        }
    }
}


void compute_pressure(){
    #pragma omp parallel for 
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            temp_var = 0.0;
            for (int k = 1; k < Nc; k++) {
               temp_var += f[i][j][k];
            }
            pressure[i][j] = (sound_speed_squared / (eps[i][j] * (1.0 - w[0]))) * (temp_var);
        }
    }
}

void compute_nusselt() {
    
    sum_bottom = 0.0;
    dTdx_bottom = 0.0;
    sum_upper = 0.0;
    dTdx_upper = 0.0;
    // for (int j = 0; j < Ny; ++j) {
    //     dTdx = (temperature[0][j] - temperature[1][j]); 
    //     sum += dTdx;
    // }

    for (int i = 0; i < Nx; ++i) {
        dTdx_bottom = (temperature[i][0] - temperature[i][1]); 
        // dTdx = (- 3 * temperature[i][0] + 4 * temperature[i][1] - temperature[i][2]) / 2.0;
        sum_bottom += dTdx_bottom;

        dTdx_upper = (temperature[i][Ny - 2] - temperature[i][Ny - 1]); 
        sum_upper += dTdx_upper;
    }
    Nu_averaged_bottom = sum_bottom;
    Nu_averaged_upper = sum_upper;
    // Nu_averaged = sum / aspect_ratio;
}


void take_step() {
    compute_temperature();

    compute_pressure();

    compute_temp_velocity();
    compute_real_velocity();

    compute_body_force(); 
    compute_total_force();

    compute_source_term();

    evolution_momentum_df();
    
    evolution_temperature_df();
    
    integral_params();
    compute_nusselt();
    output_integral_params();
    if (check_if_nan()) {
        exit(132);
    }

}

