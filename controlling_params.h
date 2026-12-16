#pragma once

// ===========================================================================
// Управляющие параметры расчёта: сетка, безразмерные числа, времена
// релаксации, граничные условия, критерии остановки.
// Всё, что обычно правится между запусками, находится здесь.
// ===========================================================================

#include <cmath>
#include <string>

// ---------------------------------------------------------------------------
// Сетка и решётки
// (constexpr: размеры известны на этапе компиляции -> компилятор разворачивает
//  циклы по k и размещает массивы одним непрерывным блоком памяти)
// ---------------------------------------------------------------------------
constexpr int Nx = 200;
constexpr int Ny = 200;

constexpr int Nc = 9;       // D2Q9 -- поле скорости
constexpr int N_theta = 5;  // D2Q5 -- поле температуры

constexpr double sound_speed_squared = 1.0 / 3.0;  // c_s^2 для D2Q9
constexpr double sound_speed_squared_theta = 0.2;  // c_s^2 для D2Q5
constexpr double sigma_t = 1.0;

constexpr double aspect_ratio = static_cast<double>(Ny) / Nx;

// ---------------------------------------------------------------------------
// Безразмерные числа и времена релаксации
// ---------------------------------------------------------------------------
constexpr double Prandtl_number = 1.0;
constexpr double Rayleigh_number = 100000.0;

constexpr double tau = 0.580;  // время релаксации по скорости
constexpr double viscosity = sound_speed_squared * (tau - 0.5);
constexpr double alpha = viscosity / Prandtl_number;  // температуропроводность
constexpr double tau_theta =
    (alpha * (1.0 / (sigma_t * sound_speed_squared_theta))) + 0.5;  // время релаксации по температуре

// ---------------------------------------------------------------------------
// Температурные граничные условия
// ---------------------------------------------------------------------------
// Левая / правая стенки -- Дирихле, верх / низ -- адиабатические (см. boundary_temperature)
constexpr double temperature_wall_left = 1.0;
constexpr double temperature_wall_right = 0.0;
constexpr double grad_T = temperature_wall_left - temperature_wall_right;

// Опорная температура для приближения Буссинеска
constexpr double temperature_ref = 0.5 * (temperature_wall_left + temperature_wall_right);

// Начальное поле температуры.
//   false -- линейный профиль по y от низа (temperature_init_bottom) к верху (temperature_init_top);
//   true  -- линейный по x между левой и правой стенками (согласован с граничными условиями:
//            нет начального температурного скачка у стенок и неустойчивой стратификации,
//            стационарное состояние достигается заметно быстрее).
constexpr bool init_temperature_linear_in_x = false;
constexpr double temperature_init_bottom = 1.0;
constexpr double temperature_init_top = 0.0;

// ---------------------------------------------------------------------------
// Пористая среда (используется только в ячейках, где eps != 1)
// ---------------------------------------------------------------------------
constexpr double porosity = 0.6;
constexpr double zeta = 1.0;  // параметр анизотропии проницаемости
constexpr double permeability_y = 4.0;
constexpr double permeability_x = permeability_y / zeta;
constexpr double Darcy_number = permeability_x / (Ny * Ny);

// Проницаемость "чистой жидкости" (eps == 1): очень большое значение
constexpr double infinite_permeability = permeability_y * 10000000;

// ---------------------------------------------------------------------------
// Сила плавучести: g*beta_t выбирается так, чтобы получить заданное Ra
// ---------------------------------------------------------------------------
constexpr double length = Nx - 1;
constexpr double g_beta_t =
    (alpha * viscosity * Rayleigh_number) / (grad_T * length * length * length);

// Диагностика (пишется в initial_params.txt). Число Маха должно быть << 1 (~< 0.1)
const double characteristic_velocity = std::sqrt(g_beta_t * grad_T * Nx);
const double Mach_number = std::sqrt(3.0) * characteristic_velocity;
const double tau_article = 0.5 + Mach_number * std::sqrt((3.0 * Prandtl_number) / Rayleigh_number);
constexpr double tau_theta_article = 0.5 + (5.0 * (tau - 0.5)) / (3.0 * Prandtl_number);

// ---------------------------------------------------------------------------
// Частоты релаксации MRT
// ---------------------------------------------------------------------------
// D2Q9, порядок моментов: rho, e, eps, jx, qx, jy, qy, pxx, pxy
// (S[7] = S[8] = 1/tau определяют вязкость)
constexpr double S[Nc] = {
    1.0,
    1.1,
    1.1,
    1.0,
    1.2,
    1.0,
    1.2,
    1.0 / tau,
    1.0 / tau,
};

// D2Q5, порядок моментов: T, jx, jy, e, pxx
// (S_temperature[1] = S_temperature[2] = 1/tau_theta определяют температуропроводность)
constexpr double S_temperature[N_theta] = {
    1.0,
    1.0 / tau_theta,
    1.0 / tau_theta,
    1.5,
    1.5,
};

constexpr double dt = 1.0;

// ---------------------------------------------------------------------------
// Управление расчётом
// ---------------------------------------------------------------------------
constexpr int steps_number = 10000000;
constexpr int min_steps_before_stop = 3000000;  // раньше этого шага останов не проверяется
constexpr int force_stop_step = 9000000;        // после него останов принудительный
constexpr double convergence_criterion = 1.0e-10;

// Каждые N шагов возвращать среднее давление к cs^2 (0 -- не делать). Давление определено с
// точностью до константы, а баланс масс на стенках неидеален: без этого среднее p дрейфует
// примерно на -3e-8 за шаг (за 10^7 шагов -- почти до нуля).
constexpr int pressure_normalization_period = 1000;

constexpr int final_dump_tag = 911;  // номер в именах файлов финального дампа (u_911.txt, ...)
constexpr bool write_vtk = false;    // писать ли .vti/.pvd (ParaView) вместе с текстовыми полями

const std::string output_dir = "res/";
