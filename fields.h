#pragma once

// ===========================================================================
// Глобальные поля расчёта.
//
// Раньше это были vector<vector<vector<double>>>: каждая ячейка (i, j) --
// отдельная аллокация в куче. Сейчас -- std::array: одна непрерывная область
// памяти, индексация f[i][j][k] осталась прежней.
// Размеры берутся из controlling_params.h (Nx, Ny -- constexpr).
// ===========================================================================

#include <array>

#include "controlling_params.h"

using ScalarField = std::array<std::array<double, Ny>, Nx>;

template <int Q>
using MultiField = std::array<std::array<std::array<double, Q>, Ny>, Nx>;

// ---------------------------------------------------------------------------
// Поле скорости (D2Q9)
// ---------------------------------------------------------------------------
MultiField<Nc> f;            // функции распределения
MultiField<Nc> source_term;  // источник (в пространстве моментов)

MultiField<2> u;            // реальная скорость (ux, uy)
MultiField<2> V_temp;       // промежуточная скорость (до учёта сил сопротивления)
MultiField<2> body_force;   // сила плавучести
MultiField<2> total_force;  // суммарная сила (плавучесть + Дарси + Форхгеймер)

ScalarField rho;
ScalarField inversed_rho;
ScalarField eps;  // пористость; eps == 1 -- чистая жидкость
ScalarField pressure;

// ---------------------------------------------------------------------------
// Поле температуры (D2Q5)
// ---------------------------------------------------------------------------
MultiField<N_theta> theta;  // функции распределения температуры
ScalarField temperature;

// ---------------------------------------------------------------------------
// Предыдущий шаг (для критерия сходимости)
// ---------------------------------------------------------------------------
MultiField<2> u_previous;
ScalarField temperature_previous;

// ---------------------------------------------------------------------------
// Интегральные величины и невязки (обновляются в diagnostics.h)
// ---------------------------------------------------------------------------
double total_velocity = 0.0;
double total_density = 0.0;
double total_pressure = 0.0;
double total_temperature = 0.0;

double eps_x_current = 0.0;
double eps_y_current = 0.0;
double eps_T_current = 0.0;

double Nu_averaged_left = 0.0;
