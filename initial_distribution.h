#pragma once

// ===========================================================================
// Начальные условия и запись параметров расчёта.
// ===========================================================================

#include <fstream>
#include <iostream>

#include "constants.h"
#include "fields.h"

void initial_distribution() {
    constexpr double Nyy = Ny - 1;

    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            u[i][j] = {0.0, 0.0};
            V_temp[i][j] = {0.0, 0.0};

            rho[i][j] = 1.0;
            inversed_rho[i][j] = 1.0 / rho[i][j];
            pressure[i][j] = sound_speed_squared * rho[i][j];

            // eps = 1 -- чистая жидкость. Для пористой среды задать eps = porosity
            // в нужной области:
            //     for (int i = Nx / 2; i < Nx; ++i) for (int j = 0; j < Ny; ++j) eps[i][j] = porosity;
            eps[i][j] = porosity;
            temperature[i][j] = 0.0;

            // начальное равновесие: f = rho * w, theta = T * w_theta
            for (int k = 0; k < Nc; ++k) {
                f[i][j][k] = rho[i][j] * w[k];
                source_term[i][j][k] = 0.0;
            }
            for (int k = 0; k < N_theta; ++k) {
                theta[i][j][k] = temperature[i][j] * w_theta[k];
            }
        }
    }
}

void dump_initial_params() {
    std::ofstream out("initial_params.txt");
    if (!out) {
        std::cerr << "Cannot open initial_params.txt" << std::endl;
        return;
    }

    out << "Nx= " << Nx << "\n";
    out << "Ny= " << Ny << "\n";
    out << "temperature_wall_left= " << temperature_wall_left << "\n";
    out << "temperature_wall_right= " << temperature_wall_right << "\n";
    out << "init_temperature_linear_in_x= " << init_temperature_linear_in_x << "\n";
    out << "temperature_init_bottom= " << temperature_init_bottom << "\n";
    out << "temperature_init_top= " << temperature_init_top << "\n";
    out << "tau_f= " << tau << "\n";
    out << "tau_theta= " << tau_theta << "\n";
    out << "viscosity= " << viscosity << "\n";
    out << "tau_theta_article= " << tau_theta_article << "\n";
    out << "tau_article= " << tau_article << "\n";

    out << "\n\n";
    out << "zeta= " << zeta << "\n";
    out << "permeability_x= " << permeability_x << "\n";
    out << "permeability_y= " << permeability_y << "\n";
    out << "alpha= " << alpha << "\n";

    out << "\n\n";
    out << "Darcy_number= " << Darcy_number << "\n";
    out << "porosity= " << porosity << "\n";
    out << "Prandtl_number= " << Prandtl_number << "\n";
    out << "Rayleigh_number= " << Rayleigh_number << "\n";
    out << "g_beta_t= " << g_beta_t << "\n";
    out << "characteristic_velocity= " << characteristic_velocity << "\n";
    out << "Mach_number= " << Mach_number << "\n";

    out << "_________________________________\n";
    for (int k = 0; k < Nc; ++k) {
        out << "S [ " << k << " ] = " << S[k] << "\n";
    }
    out << "_________________________________\n";
    for (int k = 0; k < N_theta; ++k) {
        out << "S_theta [ " << k << " ] = " << S_temperature[k] << "\n";
    }
}
