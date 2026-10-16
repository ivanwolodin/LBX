#ifndef LATTICE_BOLTZMANN_METHOD_LBM_H
#define LATTICE_BOLTZMANN_METHOD_LBM_H



void streaming_step() {

    for (int x = Nx - 1; x >= 1; x--) {
        for (int y = Ny - 1; y >= 0; y--) {
            f[x][y][1] = f[x - 1][y][1];
        }
    }

    for (int x = Nx - 1; x >= 0; x--) {
        for (int y = Ny - 1; y >= 1; y--) {
            f[x][y][2] = f[x][y - 1][2];
        }
    }

    for (int x = 0; x <= Nx - 2; x++) {
        for (int y = 0; y <= Ny - 1; y++) {
            f[x][y][3] = f[x + 1][y][3];
        }
    }

    for (int x = 0; x <= Nx - 1; x++) {
        for (int y = 0; y <= Ny - 2; y++) {
            f[x][y][4] = f[x][y + 1][4];
        }
    }

    for (int x = Nx - 1; x >= 1; x--) {
        for (int y = Ny - 1; y >= 1; y--) {
            f[x][y][5] = f[x - 1][y - 1][5];
        }
    }

    for (int x = 0; x <= Nx - 2; x++) {
        for (int y = Ny - 1; y >= 1; y--) {
            f[x][y][6] = f[x + 1][y - 1][6];
        }
    }

    for (int x = 0; x <= Nx - 2; x++) {
        for (int y = 0; y <= Ny - 2; y++) {
            f[x][y][7] = f[x + 1][y + 1][7];
        }
    }

    for (int x = Nx - 1; x >= 1; x--) {
        for (int y = 0; y <= Ny - 2; y++) {
            f[x][y][8] = f[x - 1][y + 1][8];
        }
    }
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

    // upper lid driven
    // krueger et al p. 180
    for (int i = 1; i <= Nx - 2; i++) {
        rho[i][Ny - 1] = 2 * (f[i][Ny - 1][4] + f[i][Ny - 1][8] + f[i][Ny - 1][7])
                         + f[i][Ny - 1][1] + f[i][Ny - 1][3] + f[i][Ny - 1][0];
    }

    //  krueger et al p. 180
    for (int i = 1; i <= Nx - 2; i++) {
        f[i][Ny - 1][4] = f[i][Ny - 1][2]; // normal velocity is zero

        f[i][Ny - 1][7] = f[i][Ny - 1][5] - (1.0 * rho[i][Ny - 1] * u_wall) / (6.0 * sound_speed_squared) +
                          0.5 * (f[i][Ny - 1][1] - f[i][Ny - 1][3]);

        f[i][Ny - 1][8] = f[i][Ny - 1][6] + (1.0 * rho[i][Ny - 1] * u_wall) / (6.0 * sound_speed_squared) -
                          0.5 * (f[i][Ny - 1][1] - f[i][Ny - 1][3]);
    }

}

// void compute_feq() {
//     for (int i = 0; i <= Nx - 1; i++) {
//         for (int j = 0; j <= Ny - 1; j++) {
//             velocity_squared = u[i][j][0] * u[i][j][0] + u[i][j][1] * u[i][j][1];
//             for (int k = 0; k < Nc; k++) {
//                 local_velocity = u[i][j][0] * c[k][0] + u[i][j][1] * c[k][1];
//                 feq[i][j][k] = rho[i][j] * w[k] * (1 + first_term_expansion * local_velocity +
//                                                    second_term_expansion * local_velocity * local_velocity -
//                                                    third_term_expansion * velocity_squared);
//             }

//         }
//     }
// }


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


// void compute_macroscopic_values() {
//     // rho
//     for (int i = 0; i <= Nx - 1; i++) {
//         for (int j = 0; j <= Ny - 1; j++) {
//             temporary_var_for_rho = 0.0;
//             // integrate over f by velocity
//             for (int k = 0; k < Nc; k++) {
//                 temporary_var_for_rho += f[i][j][k];
//             }
//             rho[i][j] = temporary_var_for_rho;
//             inversed_rho[i][j] = 1.0 / rho[i][j];
//         }
//     }

//     for (int i = 1; i <= Nx - 2; i++) {
//         rho[i][Ny - 1] = 2 * (f[i][Ny - 1][4] + f[i][Ny - 1][8] + f[i][Ny - 1][7])
//                          + f[i][Ny - 1][1] + f[i][Ny - 1][3] + f[i][Ny - 1][0];
//     }

//     // velocity
//     for (int i = 0; i <= Nx - 1; i++) {
//         for (int j = 0; j <= Ny - 1; j++) {
//             temporary_var_for_u = 0.0;
//             temporary_var_for_v = 0.0;

//             // integrate over (f * velocity) by velocity
//             for (int k = 0; k < Nc; k++) {
//                 temporary_var_for_u += (f[i][j][k] * c[k][0]);
//                 temporary_var_for_v += (f[i][j][k] * c[k][1]);
//             }
//             u[i][j][0] = temporary_var_for_u / rho[i][j];
//             u[i][j][1] = temporary_var_for_v / rho[i][j];

//         }
//     }

//     double sum_rho = 0.0;
//     for (int i = 0; i <= Nx - 1; i++) {
//         for (int j = 0; j <= Ny - 1; j++) {
//             sum_rho += rho[i][j];
//         }
//     }

//     // cout << "sum_rho = " << sum_rho << endl << endl;
// //    getchar();

// }


void compute_macroscopic_values() {
    double sum_rho = 0.0;

    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {

            double r = 0.0;
            double ux = 0.0;
            double uy = 0.0;

            for (int k = 0; k < Nc; k++) {
                double fk = f[i][j][k];

                r  += fk;
                ux += fk * c[k][0];
                uy += fk * c[k][1];
            }

            // Поправка плотности на движущейся верхней стенке
            if (j == Ny - 1 && i >= 1 && i <= Nx - 2) {
                r = 2.0 * (f[i][j][4] + f[i][j][8] + f[i][j][7])
                    + f[i][j][1] + f[i][j][3] + f[i][j][0];
            }

            rho[i][j] = r;
            // inversed_rho[i][j] = 1.0 / r;

            u[i][j][0] = ux / r;
            u[i][j][1] = uy / r;

            sum_rho += r;
        }
    }

    // Включай только при необходимости диагностики
    // cout << "sum_rho = " << sum_rho << '\n';
}


void collision_step() {
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            for (int k = 0; k < Nc; k++) {
                f[i][j][k] = f[i][j][k] * time_term + feq[i][j][k] * time_step_divided_by_tau;
            }
        }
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


// void take_step() {
//     compute_feq();
//     collision_step();
//     streaming_step();
//     boundary_conditions();
//     compute_macroscopic_values();

//     streamline_calculations();
// }



void take_step(LBMProfiler &profiler) {
    std::array<double, LBMProfiler::STAGE_COUNT> times{};

    auto t = profiler.start();
    compute_feq();
    times[LBMProfiler::FEQ] = profiler.elapsed_ms(t);
    profiler.add(LBMProfiler::FEQ, times[LBMProfiler::FEQ]);

    t = profiler.start();
    collision_step();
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
