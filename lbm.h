#ifndef LATTICE_BOLTZMANN_METHOD_LBM_H
#define LATTICE_BOLTZMANN_METHOD_LBM_H

#include <array>
#include <cstring>


// Потоковый шаг (на месте). В раскладке f[k][x][y] каждое направление - отдельный
// массив, а y лежит подряд, поэтому сдвиги превращаются в memcpy / memmove.
// Направления друг от друга не зависят -> распараллелено по k.
// Порядок обхода по x внутри одного направления менять нельзя (сдвиг на месте).
void streaming_step() {
    constexpr std::size_t row   = Ny * sizeof(double);        // строка целиком
    constexpr std::size_t row_1 = (Ny - 1) * sizeof(double);  // строка без одного узла

    // std::memmove - функция сдвига
    // std::memmove(куда, откуда, насколько байт)
    // нужно использовать, если данные перекрываются. 
    // 
    // std::memcpy - 
    // ...


    //#pragma omp for без parallel. 
    // Параллельный вызов открыт снаружи, в take_step(). 
    // Все потоки уже созданы и входят в streaming_step() одновременно, 
    // а omp for просто делит между ними итерации цикла. 
    // Такой подход (один parallel на весь шаг) экономит накладные расходы: 
    // потоки не создаются и не уничтожаются на каждой стадии.

    // schedule(static, 1): при 4 потоках каждому достаётся одно осевое и одно диагональное направление
    // В schedule(static, 1) порция равна 1: 
    // поток берёт одну итерацию, потом следующая достается другому потоку и так по кругу
    #pragma omp for schedule(static, 1)
    for (int k = 1; k <= 8; k++) {
        switch (k) {
            /*
             * ПРИМЕР для направления 1. 
             * АНАЛОГИЯ в одномерном массиве
             * до:     [a0 a1 a2 a3]
             * memmove(&f[1], &f[0], 3 элемента)
             * после:  [a0 a0 a1 a2]     // a3 пропало (ушло за границу), a0 в узле 0 — «протухшее» значение
             */
            case 1:  // (1,0): весь блок сдвигается на одну строку по x
                // строки 0..Nx-2  →  строки 1..Nx-1
                // ВАЖНО!
                // все элементы строки по \(y\) и все следующие строки расположены подряд в памяти. 
                // memmove копирует весь этот участок за один вызов. 
                // поэтому нет цикла по игрек
                // f[1][x][y] <-- f[1][x-1][y]
                std::memmove(&f[1][1][0], &f[1][0][0], (Nx - 1) * row);
                break;
            case 2:  // (0,1): сдвиг внутри каждой строки (области перекрываются -> memmove)
                for (int x = 0; x < Nx; x++)
                    std::memmove(&f[2][x][1], &f[2][x][0], row_1);
                break;
            case 3:  // (-1,0)
                // так как данные лежат условно "по строкам", то направления 1 и 3 сдвигать легче всего. 
                // Строки целиком уезжают на соседнее место
                std::memmove(&f[3][0][0], &f[3][1][0], (Nx - 1) * row);
                break;
            case 4:  // (0,-1)
                for (int x = 0; x < Nx; x++)
                    std::memmove(&f[4][x][0], &f[4][x][1], row_1);
                break;
            case 5:  // (1,1): x вниз
                for (int x = Nx - 1; x >= 1; x--)
                    std::memcpy(&f[5][x][1], &f[5][x - 1][0], row_1);
                break;
            case 6:  // (-1,1): x вверх
                for (int x = 0; x <= Nx - 2; x++)
                    std::memcpy(&f[6][x][1], &f[6][x + 1][0], row_1);
                break;
            case 7:  // (-1,-1): x вверх
                for (int x = 0; x <= Nx - 2; x++)
                    std::memcpy(&f[7][x][0], &f[7][x + 1][1], row_1);
                break;
            case 8:  // (1,-1): x вниз
                for (int x = Nx - 1; x >= 1; x--)
                    std::memcpy(&f[8][x][0], &f[8][x - 1][1], row_1);
                break;
        }
    }   // неявный барьер: стриминг закончен у всех потоков. Неяв. барьер создается самой #pragma omp for
    
}

// Плотность на движущейся крышке (krueger et al p. 180).
// ВНИМАНИЕ: здесь используются f4, f8, f7 - это неизвестные популяции на верхней стенке.
// Для верхней стенки по Крюгеру должно быть: 2 * (f2 + f5 + f6) + f0 + f1 + f3.
// Оставлено как в исходной версии, чтобы результаты совпадали; менять нужно только здесь.
static inline double lid_density(int i) {
    const int j = Ny - 1;
    return 2 * (f[4][i][j] + f[8][i][j] + f[7][i][j])
             + f[1][i][j] + f[3][i][j] + f[0][i][j];
}

// Граничные условия - O(Nx + Ny) работы: параллелить нет смысла (накладные расходы
// больше выигрыша), поэтому выполняет один поток; остальные ждут на барьере.
void boundary_conditions() {

    // #pragma omp single в OpenMP означает: 
    // следующий блок кода выполняет только один поток из всей команды потоков.
    #pragma omp single
    {
        //periodic
        for (int i = 0; i <= Nx - 1; i++) {
            f[2][i][0] = f[2][i][Ny - 1];
            f[5][i][0] = f[5][i][Ny - 1];
            f[6][i][0] = f[6][i][Ny - 1];

            f[4][i][Ny - 1] = f[4][i][0];
            f[7][i][Ny - 1] = f[7][i][0];
            f[8][i][Ny - 1] = f[8][i][0];
        }

        for (int j = 0; j <= Ny - 1; j++) {
            f[8][0][j] = f[8][Nx - 1][j];
            f[1][0][j] = f[1][Nx - 1][j];
            f[5][0][j] = f[5][Nx - 1][j];
            
            f[6][Nx - 1][j] = f[6][0][j];
            f[3][Nx - 1][j] = f[3][0][j];
            f[7][Nx - 1][j] = f[7][0][j];
        }
        
        // // no-slip at the bottom
        // for (int i = 0; i <= Nx - 1; i++) {
        //     f[2][i][0] = f[4][i][0];
        //     f[5][i][0] = f[7][i][0];
        //     f[6][i][0] = f[8][i][0];
        // }

        // // no-slip walls (x = 0 и x = Nx-1 - строки, лежащие подряд в памяти)
        // for (int j = 0; j <= Ny - 1; j++) {
        //     f[8][0][j] = f[6][0][j];
        //     f[1][0][j] = f[3][0][j];
        //     f[5][0][j] = f[7][0][j];

        //     f[3][Nx - 1][j] = f[1][Nx - 1][j];
        //     f[7][Nx - 1][j] = f[5][Nx - 1][j];
        //     f[6][Nx - 1][j] = f[8][Nx - 1][j];
        // }

        // // upper lid driven, krueger et al p. 180
        // const int j = Ny - 1;
        // for (int i = 1; i <= Nx - 2; i++) {
        //     const double r = lid_density(i);
        //     rho[i][j] = r;

        //     const double shift = (1.0 * r * u_wall) / (6.0 * sound_speed_squared);
        //     const double tang  = 0.5 * (f[1][i][j] - f[3][i][j]);

        //     f[4][i][j] = f[2][i][j];                 // normal velocity is zero
        //     f[7][i][j] = f[5][i][j] - shift + tang;
        //     f[8][i][j] = f[6][i][j] + shift - tang;
        // }
    }   // неявный барьер
}

// Оставлено для initial_distribution (в take_step больше не вызывается).
// Вызывается вне параллельной области, поэтому последовательная.
void compute_feq() {
    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {

            const double ux = u[0][i][j];
            const double uy = u[1][i][j];
            const double r = rho[i][j];
            const double u2 = ux * ux + uy * uy;

            for (int k = 0; k < Nc; k++) {
                const double cu = ux * c[k][0] + uy * c[k][1];

                feq[k][i][j] = r * w[k] *
                    (1.0 + first_term_expansion * cu
                         + second_term_expansion * cu * cu
                         - third_term_expansion * u2);
            }
        }
    }
}

// Столкновение с feq "на лету". Узлы независимы -> параллельно по x.
// Внутренний цикл идёт по y и векторизуется (SIMD).
void collision_step() {
    constexpr double omega = time_step_divided_by_tau;
    constexpr double keep  = time_term;

    #pragma omp for schedule(static)
    for (int i = 0; i < Nx; i++) {
        const double* __restrict ux_ = u[0][i];
        const double* __restrict uy_ = u[1][i];
        const double* __restrict rh_ = rho[i];

        double* __restrict f0 = f[0][i];
        double* __restrict f1 = f[1][i];
        double* __restrict f2 = f[2][i];
        double* __restrict f3 = f[3][i];
        double* __restrict f4 = f[4][i];
        double* __restrict f5 = f[5][i];
        double* __restrict f6 = f[6][i];
        double* __restrict f7 = f[7][i];
        double* __restrict f8 = f[8][i];

        for (int j = 0; j < Ny; j++) {
            const double ux = ux_[j];
            const double uy = uy_[j];
            const double r  = rh_[j];

            const double u2 = third_term_expansion * (ux * ux + uy * uy);   // 1.5 * |u|^2
            const double s  = ux + uy;
            const double d  = ux - uy;

            const double ax = 1.0 + second_term_expansion * ux * ux - u2;
            const double ay = 1.0 + second_term_expansion * uy * uy - u2;
            const double as = 1.0 + second_term_expansion * s * s - u2;
            const double ad = 1.0 + second_term_expansion * d * d - u2;

            const double bx = first_term_expansion * ux;
            const double by = first_term_expansion * uy;
            const double bs = first_term_expansion * s;
            const double bd = first_term_expansion * d;

            const double r0 = r * w[0];
            const double r1 = r * w[1];
            const double r5 = r * w[5];

            f0[j] = f0[j] * keep + omega * (r0 * (1.0 - u2));
            f1[j] = f1[j] * keep + omega * (r1 * (ax + bx));
            f2[j] = f2[j] * keep + omega * (r1 * (ay + by));
            f3[j] = f3[j] * keep + omega * (r1 * (ax - bx));
            f4[j] = f4[j] * keep + omega * (r1 * (ay - by));
            f5[j] = f5[j] * keep + omega * (r5 * (as + bs));
            f6[j] = f6[j] * keep + omega * (r5 * (ad - bd));
            f7[j] = f7[j] * keep + omega * (r5 * (as - bs));
            f8[j] = f8[j] * keep + omega * (r5 * (ad + bd));
        }
    }   // неявный барьер: u и rho в следующих шагах читаются уже после записи
}

// Макроскопические величины. Параллельно по x. Поправка для крышки сделана внутри
// той же итерации (строка i целиком принадлежит одному потоку) - отдельный барьер не нужен.
void compute_macroscopic_values() {
    #pragma omp for schedule(static)
    for (int i = 0; i < Nx; i++) {
        const double* __restrict f0 = f[0][i];
        const double* __restrict f1 = f[1][i];
        const double* __restrict f2 = f[2][i];
        const double* __restrict f3 = f[3][i];
        const double* __restrict f4 = f[4][i];
        const double* __restrict f5 = f[5][i];
        const double* __restrict f6 = f[6][i];
        const double* __restrict f7 = f[7][i];
        const double* __restrict f8 = f[8][i];

        double* __restrict rh_ = rho[i];
        double* __restrict ux_ = u[0][i];
        double* __restrict uy_ = u[1][i];

        for (int j = 0; j < Ny; j++) {
            const double r  = f0[j] + f1[j] + f2[j] + f3[j] + f4[j] + f5[j] + f6[j] + f7[j] + f8[j];
            const double ux = f1[j] - f3[j] + f5[j] - f6[j] - f7[j] + f8[j];
            const double uy = f2[j] - f4[j] + f5[j] + f6[j] - f7[j] - f8[j];
            const double inv_r = 1.0 / r;

            rh_[j] = r;
            ux_[j] = ux * inv_r;
            uy_[j] = uy * inv_r;
        }

        // Поправка плотности на движущейся верхней стенке (перезаписывает узел (i, Ny-1))
        // if (i >= 1 && i <= Nx - 2) {
        //     const int jt = Ny - 1;
        //     const double ux = f[1][i][jt] - f[3][i][jt] + f[5][i][jt] - f[6][i][jt] - f[7][i][jt] + f[8][i][jt];
        //     const double uy = f[2][i][jt] - f[4][i][jt] + f[5][i][jt] + f[6][i][jt] - f[7][i][jt] - f[8][i][jt];

        //     const double r = lid_density(i);
        //     const double inv_r = 1.0 / r;

        //     rho[i][jt]  = r;
        //     u[0][i][jt] = ux * inv_r;
        //     u[1][i][jt] = uy * inv_r;
        // }
    }   // неявный барьер
}

// Функция тока: интегрирование по x (первый столбец) последовательное,
// дальше каждая строка x интегрируется по y независимо -> параллельно по x.
inline void streamline_calculations(){
    #pragma omp single
    {
        streamline[0][0] = 0.0;

        for (int x = 1; x < Nx; x++) {
            double v_prev = u[1][x - 1][0];
            double v_curr = u[1][x][0];
            streamline[x][0] = streamline[x - 1][0] - 0.5 * (v_prev + v_curr);
        }
    }   // неявный барьер: столбец y = 0 готов

    #pragma omp for schedule(static)
    for (int x = 0; x < Nx; x++) {
        for (int y = 1; y < Ny; y++) {
            double u_prev = u[0][x][y - 1];
            double u_curr = u[0][x][y];
            streamline[x][y] = streamline[x][y - 1] + 0.5 * (u_prev + u_curr);
        }
    }   // неявный барьер
}

// Одна параллельная область на шаг (а не по одной на каждую стадию) - так дешевле.
// Всё общение с профайлером идёт только из главного потока (omp master): стадия
// заканчивается барьером, поэтому elapsed_ms после неё измеряет время всей стадии.
void take_step(LBMProfiler &profiler) {
    std::array<double, LBMProfiler::STAGE_COUNT> times{};   // FEQ остаётся 0: он влит в COLLISION
    auto t = profiler.start();

    #pragma omp parallel
    {
        collision_step();               // feq + столкновение
        #pragma omp master
        {
            times[LBMProfiler::COLLISION] = profiler.elapsed_ms(t);
            profiler.add(LBMProfiler::COLLISION, times[LBMProfiler::COLLISION]);
            t = profiler.start();
        }

        streaming_step();
        #pragma omp master
        {
            times[LBMProfiler::STREAMING] = profiler.elapsed_ms(t);
            profiler.add(LBMProfiler::STREAMING, times[LBMProfiler::STREAMING]);
            t = profiler.start();
        }

        boundary_conditions();
        #pragma omp master
        {
            times[LBMProfiler::BOUNDARY] = profiler.elapsed_ms(t);
            profiler.add(LBMProfiler::BOUNDARY, times[LBMProfiler::BOUNDARY]);
            t = profiler.start();
        }

        compute_macroscopic_values();
        #pragma omp master
        {
            times[LBMProfiler::MACROSCOPIC] = profiler.elapsed_ms(t);
            profiler.add(LBMProfiler::MACROSCOPIC, times[LBMProfiler::MACROSCOPIC]);
            t = profiler.start();
        }

        // streamline_calculations();
        // #pragma omp master
        // {
        //     times[LBMProfiler::STREAMLINE] = profiler.elapsed_ms(t);
        //     profiler.add(LBMProfiler::STREAMLINE, times[LBMProfiler::STREAMLINE]);
        // }
    }

    profiler.finish_iteration(times);
}

#endif //LATTICE_BOLTZMANN_METHOD_LBM_H