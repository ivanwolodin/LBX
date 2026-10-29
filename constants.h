#ifndef LATTICE_BOLTZMANN_METHOD_CONSTANTS_H
#define LATTICE_BOLTZMANN_METHOD_CONSTANTS_H

// ==============================================================================
// ==============================================================================
// static
// Для статических элементов выделение памяти происходит только один раз 
// и существуют эти элементы до завершения программы. 
// Хранятся все эти элементы не в heap и не на stack, 
// а в специальных сегментах памяти
// ==============================================================================
// ==============================================================================

// ==============================================================================
// ==============================================================================
// alignas(64) выравнивает начало всего массива на 64-байтовую границу.
// Начало каждой строки тоже будет выровнено на 64 байта, только если
// размер строки в байтах кратен 64.
// возможна потенциально SIMD-векторизация

// ХОТЯ alignas(64) не гарантирует выравнивание каждой строки. 
// Например, при Ny = 500 размер строки (если записать без пробела: double[Ny]) 
// составляет \(500 \times 8 = 4000\) байт, что не кратно 64. 
// Поэтому адрес начала каждой следующей строки может иметь другое выравнивание.
// ==============================================================================
// ==============================================================================

// Размеры сетки известны на этапе компиляции -> статические массивы.
constexpr int Nx = 2000;
constexpr int Ny = 2000;
constexpr int Nc = 9;

// Раскладка SoA: сначала номер направления / компоненты, потом x, потом y.
// игрек меняется быстрее всего -> вдоль y данные лежат подряд (SIMD, memcpy).
// Такое организация данных очень важна, так как С - язык row-major order,
// в отличие от Fortran, который column-major order
alignas(64) static double f[9][Nx][Ny];
alignas(64) static double feq[9][Nx][Ny];


//   u[0][x][y] = ux,  u[1][x][y] = uy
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
// int output_frequency = 1;

constexpr double tau = 0.603;
constexpr double u_wall = 0.1;
constexpr double dt = 1.0;

constexpr double u_0 = 0.0001;

// константы для шага столкновения
constexpr double time_step_divided_by_tau = dt / tau;
constexpr double time_term = 1 - time_step_divided_by_tau;

constexpr double sound_speed_squared = 1.0 / 3.0;

// коэффициенты разложения feq
constexpr double first_term_expansion = 1.0 / sound_speed_squared;
constexpr double second_term_expansion = 1.0 / (2 * sound_speed_squared * sound_speed_squared);
constexpr double third_term_expansion = 1.0 / (2 * sound_speed_squared);

#endif