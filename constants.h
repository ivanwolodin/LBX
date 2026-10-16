#ifndef LATTICE_BOLTZMANN_METHOD_CONSTANTS_H
#define LATTICE_BOLTZMANN_METHOD_CONSTANTS_H

// Размеры сетки известны на этапе компиляции -> статические массивы.
constexpr int Nx = 1000;
constexpr int Ny = 1000;
constexpr int Nc = 9;

// Раскладка SoA: сначала номер направления / компоненты, потом x, потом y.
// y меняется быстрее всего -> вдоль y данные лежат подряд (SIMD, memcpy).
//   f[k][x][y]    k = 0..8  - функции распределения
//   feq[k][x][y]  нужен только для initial_distribution
//   u[0][x][y] = ux,  u[1][x][y] = uy
alignas(64) static double f[9][Nx][Ny];
alignas(64) static double feq[9][Nx][Ny];
alignas(64) static double u[2][Nx][Ny];
alignas(64) static double rho[Nx][Ny];
[[maybe_unused]] alignas(64) static double inversed_rho[Nx][Ny];   // в коде не используется, оставлен на случай обращения из других файлов
alignas(64) static double streamline[Nx][Ny];

constexpr double w[9] = {
        16 / 36.0,
        4 / 36.0, 4 / 36.0, 4 / 36.0, 4 / 36.0,
        1 / 36.0, 1 / 36.0, 1 / 36.0, 1 / 36.0
};

constexpr double c[9][2] = {
        {0,  0},
        {1,  0}, {0,  1}, {-1, 0}, {0,  -1},
        {1,  1}, {-1, 1}, {-1, -1}, {1,  -1}
};

constexpr int steps_number = 2000000;
int output_frequency = steps_number / 200;

constexpr double tau = 0.603;
constexpr double u_wall = 0.1;
constexpr double dt = 1.0;

// константы для шага столкновения
constexpr double time_step_divided_by_tau = dt / tau;
constexpr double time_term = 1 - time_step_divided_by_tau;

constexpr double sound_speed_squared = 1.0 / 3.0;

// коэффициенты разложения feq
constexpr double first_term_expansion = 1.0 / sound_speed_squared;
constexpr double second_term_expansion = 1.0 / (2 * sound_speed_squared * sound_speed_squared);
constexpr double third_term_expansion = 1.0 / (2 * sound_speed_squared);

#endif