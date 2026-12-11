// Бенчмарк: каверна при Re = 100 против таблицы Ghia, Ghia & Shin (1982).
// Сетка 129x129 (узлы совпадают с точками Ghia). Время счёта ~1 минута.
//   ./go.sh tests/ghia_cavity_re100.cpp runs
#include <cmath>
#include <cstdio>
#include <vector>

#include "lbm/lbm.h"

using namespace lbm;

// u/U на вертикальной оси x = 0.5 в точках y = j/128
static const int    J[15] = {125, 124, 123, 122, 109, 94, 79, 64, 58, 36, 22, 13, 9, 8, 7};
static const double G[15] = {0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641, -0.20581,
                             -0.21090, -0.15662, -0.10150, -0.06434, -0.04775, -0.04192, -0.03717};

static void run(const char* name, bool zou_he) {
    const int N = 129, steps = 30000;
    const double u_wall = 0.1, Re = 100.0;
    const double nu = u_wall * (N - 1) / Re;

    Flow flow(D2Q9(), N, N);
    set_srt(flow, tau_from_nu(flow, nu));
    for (int i = 1; i <= N - 2; i++) flow.ux(i, N - 1) = u_wall;
    init_equilibrium(flow);
    update_macroscopic(flow);

    for (int t = 1; t <= steps; t++) {
        collide(flow);
        stream(flow);
        bounce_back(flow, Face::XMin);
        bounce_back(flow, Face::XMax);
        bounce_back(flow, Face::YMin);
        if (zou_he) zou_he_velocity(flow, Face::YMax, u_wall, 0.0);
        else        moving_wall(flow, Face::YMax, u_wall, 0.0);
        update_macroscopic(flow);
    }

    std::printf("\n%s   (tau = %.3f)\n   y        LBM      Ghia\n", name, flow.collision.tau);
    double err = 0;
    for (int k = 0; k < 15; k++) {
        const double u = flow.ux(N / 2, J[k]) / u_wall;
        err = std::max(err, std::fabs(u - G[k]));
        std::printf("%7.4f  %8.5f  %8.5f\n", J[k] / 128.0, u, G[k]);
    }
    std::printf("max |LBM - Ghia| = %.4f   дрейф массы = %.2f%%\n", err,
                100.0 * (total_mass(flow) / (N * N) - 1.0));
}

int main() {
    run("SRT, крышка Zou-He (как в исходной программе)", true);
    run("SRT, крышка moving_wall (универсальная, работает и в 3D)", false);
}
