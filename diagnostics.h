#pragma once

// ===========================================================================
// Диагностика: интегральные величины, число Нуссельта, критерий сходимости,
// проверка на расходимость.
// ===========================================================================

#include <cmath>
#include <iostream>

#include "constants.h"
#include "fields.h"

inline double sqr(double x) { return x * x; }

// Средние по области: |u|, rho, p, T
void integral_params() {
    double velocity_sum = 0.0;
    double density_sum = 0.0;
    double pressure_sum = 0.0;
    double temperature_sum = 0.0;

    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            velocity_sum += std::sqrt(u[i][j][0] * u[i][j][0] + u[i][j][1] * u[i][j][1]);
            density_sum += rho[i][j];
            pressure_sum += pressure[i][j];
            temperature_sum += temperature[i][j];
        }
    }

    constexpr double n_cells = static_cast<double>(Nx) * Ny;
    total_velocity = velocity_sum / n_cells;
    total_density = density_sum / n_cells;
    total_pressure = pressure_sum / n_cells;
    total_temperature = temperature_sum / n_cells;
}

// Средний поток тепла через левую (горячую) стенку
void compute_nusselt() {
    double sum_left = 0.0;
    for (int j = 0; j < Ny; ++j) {
        sum_left += temperature[0][j] - temperature[1][j];
    }
    Nu_averaged_left = sum_left / aspect_ratio;
}

// Относительное изменение полей за один шаг (L2-норма).
// Побочный эффект: обновляет eps_x_current, eps_y_current, eps_T_current,
// которые затем пишутся в файлы eps_*.txt.
bool is_converged() {
    double numerator_x = 0.0, denominator_x = 0.0;
    double numerator_y = 0.0, denominator_y = 0.0;
    double numerator_T = 0.0, denominator_T = 0.0;

    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            numerator_x += sqr(u[i][j][0] - u_previous[i][j][0]);
            denominator_x += sqr(u_previous[i][j][0]);

            numerator_y += sqr(u[i][j][1] - u_previous[i][j][1]);
            denominator_y += sqr(u_previous[i][j][1]);

            numerator_T += sqr(temperature[i][j] - temperature_previous[i][j]);
            denominator_T += sqr(temperature_previous[i][j]);
        }
    }

    eps_x_current = std::sqrt(numerator_x / (denominator_x + 1e-16));
    eps_y_current = std::sqrt(numerator_y / (denominator_y + 1e-16));
    eps_T_current = std::sqrt(numerator_T / (denominator_T + 1e-16));

    return (eps_x_current <= convergence_criterion) &&
           (eps_y_current <= convergence_criterion) &&
           (eps_T_current <= convergence_criterion);
}

void save_previous_fields() {
    u_previous = u;
    temperature_previous = temperature;
}

// Расчёт разошёлся? Использует интегральные величины, поэтому актуальна
// настолько, насколько давно вызывалась integral_params().
// При срабатывании пишет в stderr причину.
bool check_if_nan() {
    if (std::isnan(total_velocity) || std::isnan(total_density) || std::isnan(total_temperature)) {
        std::cerr << "Diverged: NaN in integral quantities (total_velocity = " << total_velocity
                  << ", total_temperature = " << total_temperature << ")" << std::endl;
        return true;
    }
    if (std::fabs(total_velocity) > 100000 || std::fabs(total_temperature) > 100000) {
        std::cerr << "Diverged: |total_velocity| or |total_temperature| > 1e5" << std::endl;
        return true;
    }
    return false;
}
