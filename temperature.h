#pragma once

// ===========================================================================
// Поле температуры: MRT D2Q5.
// ===========================================================================

#include <array>

#include "constants.h"
#include "fields.h"

// Температура -- нулевой момент: сумма функций распределения
void compute_temperature() {
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            const auto& th = theta[i][j];
            double sum = 0.0;
            for (int k = 0; k < N_theta; ++k) {
                sum += th[k];
            }
            temperature[i][j] = sum;
        }
    }
}

// ===========================================================================
// Столкновение (MRT) -- моменты живут только внутри ячейки
// ===========================================================================

using ThetaPopulations = std::array<double, N_theta>;  // тот же тип, что и theta[i][j]

void collision_step_for_temperature() {
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            const auto& th = theta[i][j];
            const double T = temperature[i][j];
            const double ux = u[i][j][0];
            const double uy = u[i][j][1];

            // n = N * theta
            ThetaPopulations n;
            for (int k = 0; k < N_theta; ++k) {
                double sum = 0.0;
                for (int l = 0; l < N_theta; ++l) {
                    sum += N[k][l] * th[l];
                }
                n[k] = sum;
            }

            // равновесные моменты
            const ThetaPopulations n_eq = {
                T,
                (ux * T) / sigma_t,
                (uy * T) / sigma_t,
                w_strange * T,
                0.0,
            };

            // релаксация
            for (int k = 0; k < N_theta; ++k) {
                n[k] = n[k] * (1 - S_temperature[k] * dt) + S_temperature[k] * dt * n_eq[k];
            }

            // theta = N^-1 * n
            auto& th_new = theta[i][j];
            for (int k = 0; k < N_theta; ++k) {
                double sum = 0.0;
                for (int l = 0; l < N_theta; ++l) {
                    sum += N_reversed[k][l] * n[l];
                }
                th_new[k] = sum;
            }
        }
    }
}

// ===========================================================================
// Перенос (streaming) и граничные условия
// ===========================================================================

// Перенос "на месте", два прохода по столбцам x (см. комментарий к streaming() в velocity.h):
//   1) x по убыванию:   направление 1 из столбца x-1; направление 2 внутри столбца;
//   2) x по возрастанию: направление 3 из столбца x+1; направление 4 внутри столбца.
void streaming_temperature() {
    for (int x = Nx - 1; x >= 0; --x) {
        auto& col = theta[x];

        for (int y = Ny - 1; y >= 1; --y) col[y][2] = col[y - 1][2];

        if (x >= 1) {
            const auto& prev = theta[x - 1];
            for (int y = 0; y <= Ny - 1; ++y) col[y][1] = prev[y][1];
        }
    }

    for (int x = 0; x <= Nx - 1; ++x) {
        auto& col = theta[x];

        for (int y = 0; y <= Ny - 2; ++y) col[y][4] = col[y + 1][4];

        if (x <= Nx - 2) {
            const auto& next = theta[x + 1];
            for (int y = 0; y <= Ny - 1; ++y) col[y][3] = next[y][3];
        }
    }
}

// Левая и правая стенки -- заданная температура (anti-bounce-back),
// верх и низ -- адиабатические (копия соседнего слоя).
void boundary_temperature() {
    for (int i = 1; i < Nx - 1; ++i) {
        theta[i][0] = theta[i][1];
        theta[i][Ny - 1] = theta[i][Ny - 2];
    }

    constexpr double w_wall = w_theta[1] + w_theta[3];
    for (int j = 1; j < Ny - 1; ++j) {
        theta[0][j][1] = temperature_wall_left * w_wall - theta[0][j][3];
        theta[Nx - 1][j][3] = temperature_wall_right * w_wall - theta[Nx - 1][j][1];
    }
}

void evolution_temperature_df() {
    collision_step_for_temperature();
    streaming_temperature();
    boundary_temperature();
}
