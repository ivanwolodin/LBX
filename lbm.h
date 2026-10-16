#ifndef LATTICE_BOLTZMANN_METHOD_LBM_H
#define LATTICE_BOLTZMANN_METHOD_LBM_H

// Потоковый шаг: 8 проходов -> 4.
// Для каждого направления порядок обхода выбирается так, чтобы источник
// ещё не был перезаписан. Направления с одинаковым порядком объединены.
void streaming_step() {
    // x вниз, y вниз: k = 5 (1,1) и k = 1 (1,0)
    for (int x = Nx - 1; x >= 1; x--) {
        for (int y = Ny - 1; y >= 1; y--) {
            f[x][y][5] = f[x - 1][y - 1][5];
            f[x][y][1] = f[x - 1][y][1];
        }
        f[x][0][1] = f[x - 1][0][1];
    }

    // x вверх, y вниз: k = 6 (-1,1) и k = 2 (0,1)
    for (int x = 0; x <= Nx - 2; x++) {
        for (int y = Ny - 1; y >= 1; y--) {
            f[x][y][6] = f[x + 1][y - 1][6];
            f[x][y][2] = f[x][y - 1][2];
        }
    }
    for (int y = Ny - 1; y >= 1; y--) f[Nx - 1][y][2] = f[Nx - 1][y - 1][2];

    // x вверх, y вверх: k = 7 (-1,-1) и k = 3 (-1,0)
    for (int x = 0; x <= Nx - 2; x++) {
        for (int y = 0; y <= Ny - 2; y++) {
            f[x][y][7] = f[x + 1][y + 1][7];
            f[x][y][3] = f[x + 1][y][3];
        }
        f[x][Ny - 1][3] = f[x + 1][Ny - 1][3];
    }

    // x вниз, y вверх: k = 8 (1,-1) и k = 4 (0,-1)
    for (int x = Nx - 1; x >= 1; x--) {
        for (int y = 0; y <= Ny - 2; y++) {
            f[x][y][8] = f[x - 1][y + 1][8];
            f[x][y][4] = f[x][y + 1][4];
        }
    }
    for (int y = 0; y <= Ny - 2; y++) f[0][y][4] = f[0][y + 1][4];
}

void boundary_conditions() {

    // no-slip at the bottom
    for (int i = 0; i <= Nx - 1; i++) {
        f[i][0][2] = f[i][0][4];
        f[i][0][5] = f[i][0][7];
        f[i][0][6] = f[i][0][8];
    }

    // no-slip walls
    for (int j = 0; j <= Ny - 1; j++) {
        f[0][j][8] = f[0][j][6];
        f[0][j][1] = f[0][j][3];
        f[0][j][5] = f[0][j][7];

        f[Nx - 1][j][3] = f[Nx - 1][j][1];
        f[Nx - 1][j][7] = f[Nx - 1][j][5];
        f[Nx - 1][j][6] = f[Nx - 1][j][8];
    }

    // upper lid driven, krueger et al p. 180
    for (int i = 1; i <= Nx - 2; i++) {
        double* fl = f[i][Ny - 1];

        const double r = 2 * (fl[4] + fl[8] + fl[7]) + fl[1] + fl[3] + fl[0];
        rho[i][Ny - 1] = r;

        const double shift = (1.0 * r * u_wall) / (6.0 * sound_speed_squared);
        const double tang  = 0.5 * (fl[1] - fl[3]);

        fl[4] = fl[2];              // normal velocity is zero
        fl[7] = fl[5] - shift + tang;
        fl[8] = fl[6] + shift - tang;
    }
}

// Оставлено для initial_distribution (в take_step больше не вызывается)
void compute_feq() {
    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {

            const double ux = u[i][j][0];
            const double uy = u[i][j][1];
            const double r = rho[i][j];
            const double u2 = ux * ux + uy * uy;

            for (int k = 0; k < Nc; k++) {
                const double cu = ux * c[k][0] + uy * c[k][1];

                feq[i][j][k] = r * w[k] *
                    (1.0 + first_term_expansion * cu
                         + second_term_expansion * cu * cu
                         - third_term_expansion * u2);
            }
        }
    }
}

// feq считается "на лету" прямо в столкновении: нет записи/чтения массива feq.
// Равновесие расписано явно с учётом симметрии решётки (c[k] = 0, ±1).
void collision_step() {
    constexpr double omega = time_step_divided_by_tau;
    constexpr double keep  = time_term;

    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {

            const double ux = u[i][j][0];
            const double uy = u[i][j][1];
            const double r  = rho[i][j];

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

            double* fk = f[i][j];

            fk[0] = fk[0] * keep + omega * (r0 * (1.0 - u2));
            fk[1] = fk[1] * keep + omega * (r1 * (ax + bx));
            fk[2] = fk[2] * keep + omega * (r1 * (ay + by));
            fk[3] = fk[3] * keep + omega * (r1 * (ax - bx));
            fk[4] = fk[4] * keep + omega * (r1 * (ay - by));
            fk[5] = fk[5] * keep + omega * (r5 * (as + bs));
            fk[6] = fk[6] * keep + omega * (r5 * (ad - bd));
            fk[7] = fk[7] * keep + omega * (r5 * (as - bs));
            fk[8] = fk[8] * keep + omega * (r5 * (ad + bd));
        }
    }
}

// c[k] известны заранее, поэтому суммы расписаны явно; одно деление вместо двух.
static inline void macro_node(int i, int j) {
    const double* fk = f[i][j];

    const double r  = fk[0] + fk[1] + fk[2] + fk[3] + fk[4] + fk[5] + fk[6] + fk[7] + fk[8];
    const double ux = fk[1] - fk[3] + fk[5] - fk[6] - fk[7] + fk[8];
    const double uy = fk[2] - fk[4] + fk[5] + fk[6] - fk[7] - fk[8];
    const double inv_r = 1.0 / r;

    rho[i][j] = r;
    u[i][j][0] = ux * inv_r;
    u[i][j][1] = uy * inv_r;
}

void compute_macroscopic_values() {
    // всё, кроме верхней строки: без ветвлений во внутреннем цикле
    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny - 1; j++) {
            macro_node(i, j);
        }
    }

    // верхняя строка (движущаяся крышка)
    macro_node(0, Ny - 1);
    macro_node(Nx - 1, Ny - 1);
    for (int i = 1; i <= Nx - 2; i++) {
        const double* fk = f[i][Ny - 1];

        const double ux = fk[1] - fk[3] + fk[5] - fk[6] - fk[7] + fk[8];
        const double uy = fk[2] - fk[4] + fk[5] + fk[6] - fk[7] - fk[8];

        // Поправка плотности на движущейся верхней стенке
        const double r = 2.0 * (fk[4] + fk[8] + fk[7]) + fk[1] + fk[3] + fk[0];
        const double inv_r = 1.0 / r;

        rho[i][Ny - 1] = r;
        u[i][Ny - 1][0] = ux * inv_r;
        u[i][Ny - 1][1] = uy * inv_r;
    }
}

inline void streamline_calculations(){
    streamline[0][0] = 0.0;

    for (int x = 1; x < Nx; x++) {
        double v_prev = u[x - 1][0][1];
        double v_curr = u[x][0][1];
        streamline[x][0] = streamline[x - 1][0] - 0.5 * (v_prev + v_curr);
    }

    for (int x = 0; x < Nx; x++) {
        for (int y = 1; y < Ny; y++) {
            double u_prev = u[x][y - 1][0];
            double u_curr = u[x][y][0];
            streamline[x][y] = streamline[x][y - 1] + 0.5 * (u_prev + u_curr);
        }
    }
}

void take_step(LBMProfiler &profiler) {
    std::array<double, LBMProfiler::STAGE_COUNT> times{};   // FEQ остаётся 0: он влит в COLLISION

    auto t = profiler.start();
    collision_step();               // feq + столкновение
    times[LBMProfiler::COLLISION] = profiler.elapsed_ms(t);
    profiler.add(LBMProfiler::COLLISION, times[LBMProfiler::COLLISION]);

    t = profiler.start();
    streaming_step();
    times[LBMProfiler::STREAMING] = profiler.elapsed_ms(t);
    profiler.add(LBMProfiler::STREAMING, times[LBMProfiler::STREAMING]);

    t = profiler.start();
    boundary_conditions();
    times[LBMProfiler::BOUNDARY] = profiler.elapsed_ms(t);
    profiler.add(LBMProfiler::BOUNDARY, times[LBMProfiler::BOUNDARY]);

    t = profiler.start();
    compute_macroscopic_values();
    times[LBMProfiler::MACROSCOPIC] = profiler.elapsed_ms(t);
    profiler.add(LBMProfiler::MACROSCOPIC, times[LBMProfiler::MACROSCOPIC]);

    t = profiler.start();
    streamline_calculations();
    times[LBMProfiler::STREAMLINE] = profiler.elapsed_ms(t);
    profiler.add(LBMProfiler::STREAMLINE, times[LBMProfiler::STREAMLINE]);

    profiler.finish_iteration(times);
}

#endif //LATTICE_BOLTZMANN_METHOD_LBM_H