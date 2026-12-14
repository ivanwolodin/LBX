
#pragma once
#include "constants.h"


void streaming() {
    #pragma omp parallel for collapse(2)
    for (int x = Nx - 1; x >= 1; x--) {
        for (int y = Ny - 1; y >= 0; y--) {
            f[x][y][1] = f[x - 1][y][1];
        }
    }

    #pragma omp parallel for collapse(2)
    for (int x = Nx - 1; x >= 0; x--) {
        for (int y = Ny - 1; y >= 1; y--) {
            f[x][y][2] = f[x][y - 1][2];
        }
    }

    #pragma omp parallel for collapse(2)
    for (int x = 0; x <= Nx - 2; x++) {
        for (int y = 0; y <= Ny - 1; y++) {
            f[x][y][3] = f[x + 1][y][3];
        }
    }

    #pragma omp parallel for collapse(2)
    for (int x = 0; x <= Nx - 1; x++) {
        for (int y = 0; y <= Ny - 2; y++) {
            f[x][y][4] = f[x][y + 1][4];
        }
    }

    #pragma omp parallel for collapse(2)
    for (int x = Nx - 1; x >= 1; x--) {

        for (int y = Ny - 1; y >= 1; y--) {
            f[x][y][5] = f[x - 1][y - 1][5];
        }
    }

    #pragma omp parallel for collapse(2)
    for (int x = 0; x <= Nx - 2; x++) {
        for (int y = Ny - 1; y >= 1; y--) {
            f[x][y][6] = f[x + 1][y - 1][6];
        }
    }

    #pragma omp parallel for collapse(2)
    for (int x = 0; x <= Nx - 2; x++) {
        for (int y = 0; y <= Ny - 2; y++) {
            f[x][y][7] = f[x + 1][y + 1][7];
        }
    }

    #pragma omp parallel for collapse(2)
    for (int x = Nx - 1; x >= 1; x--) {
        for (int y = 0; y <= Ny - 2; y++) {
            f[x][y][8] = f[x - 1][y + 1][8];
        }
    }
}

void boundary() {
    // // right no-slip
    // for (int j = 1; j < Ny - 1; j++) {
    //     f[Nx - 1][j][6] = f[Nx - 1][j][8];
    //     f[Nx - 1][j][3] = f[Nx - 1][j][1];
    //     f[Nx - 1][j][7] = f[Nx - 1][j][5];
    // }

    // // left no-slip
    // for (int j = 1; j < Ny - 1; j++) {
    //     f[0][j][8] = f[0][j][6];
    //     f[0][j][1] = f[0][j][3];
    //     f[0][j][5] = f[0][j][7];
    // }

    // right periodic
    for (int j = 0; j <= Ny - 1; j++) {
        f[Nx - 1][j][6] = f[0][j][6];
        f[Nx - 1][j][3] = f[0][j][3];
        f[Nx - 1][j][7] = f[0][j][7];
    }

    // left periodic
    for (int j = 0; j <= Ny - 1; j++) {
        f[0][j][8] = f[Nx - 1][j][8];
        f[0][j][1] = f[Nx - 1][j][1];
        f[0][j][5] = f[Nx - 1][j][5];
    }

    // // free slip upper
    // for (int i = 0; i <= Nx - 1; i++) {
    //     f[i][Ny - 1][4] = f[i][Ny - 1][2];
    //     f[i][Ny - 1][7] = f[i][Ny - 1][6];
    //     f[i][Ny - 1][8] = f[i][Ny - 1][5];
    // }
    
    // //  no-slip bottom
    for (int i = 1; i < Nx - 1; i++) {
        f[i][0][2] = f[i][0][4];
        f[i][0][6] = f[i][0][8];
        f[i][0][5] = f[i][0][7];
    }
    // //  free slip bottom
    // for (int i = 1; i < Nx - 1; i++) {
    //     f[i][0][2] = f[i][0][4];
    //     f[i][0][6] = f[i][0][7];
    //     f[i][0][5] = f[i][0][8];
    // }

    // // no slip upper
    for (int i = 0; i <= Nx - 1; i++) {
        f[i][Ny - 1][4] = f[i][Ny - 1][2];
        f[i][Ny - 1][7] = f[i][Ny - 1][5];
        f[i][Ny - 1][8] = f[i][Ny - 1][6];
    }

}


void compute_feq() {
    #pragma omp parallel for  
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            velocity_squared = u[i][j][0] * u[i][j][0] + u[i][j][1] * u[i][j][1];
            for (int k = 0; k < Nc; k++) {
                if (local_velocity != local_velocity){
                    //cout<<"local_velocity = "<<i<<"  "<<j<<"  "<< local_velocity<<endl;
                    getchar();
                }
                if (velocity_squared != velocity_squared){
                    //cout<<"velocity_squared = "<<i<<"  "<<j<<"  "<<  velocity_squared<<endl;
                    getchar();
                }

                local_velocity = u[i][j][0] * cx[k] + u[i][j][1] * cy[k];
                feq[i][j][k] = rho[i][j] * w[k] * (1 + first_term_expansion * local_velocity +
                                                   second_term_expansion * local_velocity * local_velocity -
                                                   third_term_expansion * velocity_squared);
            }

        }
    }
}



void compute_source_term() {
    #pragma omp parallel for collapse(2)
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            source_term_0 = 0.0;
            source_term_1 =  (6.0 * rho[i][j] * (total_force[i][j][0] * u[i][j][0] + total_force[i][j][1] * u[i][j][1])) / eps[i][j];
            source_term_2 = -(6.0 * rho[i][j] * (total_force[i][j][0] * u[i][j][0] + total_force[i][j][1] * u[i][j][1])) / eps[i][j];
            source_term_3 =  rho[i][j] * total_force[i][j][0];
            source_term_4 = -rho[i][j] * total_force[i][j][0];
            source_term_5 =  rho[i][j] * total_force[i][j][1];
            source_term_6 = -rho[i][j] * total_force[i][j][1];
            source_term_7 = (2.0 * rho[i][j] * (total_force[i][j][0] * u[i][j][0] - total_force[i][j][1] * u[i][j][1])) / eps[i][j];
            source_term_8 = (1.0 * rho[i][j] * (total_force[i][j][1] * u[i][j][0] + total_force[i][j][0] * u[i][j][1])) / eps[i][j];

            source_term[i][j][0] = source_term_0;
            source_term[i][j][1] = source_term_1;
            source_term[i][j][2] = source_term_2;
            source_term[i][j][3] = source_term_3;
            source_term[i][j][4] = source_term_4;
            source_term[i][j][5] = source_term_5;
            source_term[i][j][6] = source_term_6;
            source_term[i][j][7] = source_term_7;
            source_term[i][j][8] = source_term_8;

            // for (int k = 0; k < Nc; k++) {
            //     // source_term[i][j][k] = rho[i][j] * w[k] * time_source_term * (
            //     //         (cx[k] * total_force[i][j][0] + cy[k] * total_force[i][j][1]) / (sound_speed_squared) +
            //     //         ((u[i][j][0] * cx[k] + u[i][j][1] * cy[k]) * (total_force[i][j][0] * cx[k] + total_force[i][j][1] * cy[k])) / (eps[i][j] * sound_speed_squared * sound_speed_squared) -
            //     //         (u[i][j][0] * total_force[i][j][0] + u[i][j][1] * total_force[i][j][1]) / (eps[i][j] * sound_speed_squared)
            //     // );

            // }
        }
    }
}


void compute_temp_velocity() {
    #pragma omp parallel for 
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            temporary_var_for_u = 0.0;
            temporary_var_for_v = 0.0;

            for (int k = 0; k < Nc; k++) {
                temporary_var_for_u += (f[i][j][k] * cx[k]);
                temporary_var_for_v += (f[i][j][k] * cy[k]);
            }
            V_temp[i][j][0] = temporary_var_for_u * inversed_rho[i][j] + 0.5 * eps[i][j] * body_force[i][j][0];
            V_temp[i][j][1] = temporary_var_for_v * inversed_rho[i][j] + 0.5 * eps[i][j] * body_force[i][j][1];
            // if (j == 0){
                
            //     V_temp[i][j][0] = temporary_var_for_u * inversed_rho[i][j] + 0.0 * eps[i][j] * body_force[i][j][0];
            //     V_temp[i][j][1] = temporary_var_for_v * inversed_rho[i][j] + 0.0 * eps[i][j] * body_force[i][j][1];
            
            // }
            // else {
            //     V_temp[i][j][0] = temporary_var_for_u * inversed_rho[i][j] + 0.5 * eps[i][j] * body_force[i][j][0];
            //     V_temp[i][j][1] = temporary_var_for_v * inversed_rho[i][j] + 0.5 * eps[i][j] * body_force[i][j][1];
            // }
        }
    }
}

// void compute_real_velocity() {
//     for (int i = 0; i <= Nx - 1; i++) {
//         for (int j = 0; j <= Ny - 1; j++) {
//             if (eps[i][j] == 1.0){
//                 L0 = 0.5;
//                 F_eps = 0;
//                 L1 = 0;
//             }
//             else {
//                 L0 = 0.5 * (1.0 + (eps[i][j] * 0.5 * viscosity) / k[i][j] );
//                 F_eps = (1.75) / (sqrt(150.0 * eps[i][j] * eps[i][j] * eps[i][j]));
//                 L1 = (eps[i][j] * 0.5 * F_eps) / (sqrt(k[i][j]));
//             }

//             temporary_var_for_real_velocity = L0 +
//                     sqrt(L0 * L0 + L1 * sqrt(V_temp[i][j][0] * V_temp[i][j][0] + V_temp[i][j][1] * V_temp[i][j][1]));

//             u[i][j][0] = (V_temp[i][j][0]) / (temporary_var_for_real_velocity);
//             u[i][j][1] = (V_temp[i][j][1]) / (temporary_var_for_real_velocity);
//         }
//     }
// }
// 

void compute_real_velocity() {
    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {
            if (eps[i][j] == 1.0) {
                // Pure fluid
                u[i][j][0] = V_temp[i][j][0];
                u[i][j][1] = V_temp[i][j][1];
            }
            else {
                // Forchheimer coefficient
                double F_eps =
                    1*1.75 /
                    sqrt(150.0 *
                            eps[i][j] *
                            eps[i][j] *
                            eps[i][j]);

                // Magnitude of temporal velocity |v|
                double V_module =
                    sqrt(V_temp[i][j][0] * V_temp[i][j][0] +
                            V_temp[i][j][1] * V_temp[i][j][1]);

                // ============================
                // X direction
                // ============================
                double L0_x =
                    0.5 *
                    (1.0 +
                        (eps[i][j] * 0.5 * viscosity) /
                        permeability_x);
                double L1_x =
                    (eps[i][j] * 0.5 * F_eps) /
                    sqrt(permeability_x);
                double denominator_x =
                    L0_x +
                    sqrt(L0_x * L0_x +
                            L1_x * V_module);
            
                // ============================
                // Y direction
                // ============================
                double L0_y =
                    0.5 *
                    (1.0 +
                        (eps[i][j] * 0.5 * viscosity) /
                        permeability_y);

                double L1_y =
                    (eps[i][j] * 0.5 * F_eps) /
                    sqrt(permeability_y);

                double denominator_y =
                    L0_y +
                    sqrt(L0_y * L0_y +
                            L1_y * V_module);
                // ============================
                // Real velocity
                // ============================
                u[i][j][0] =
                    V_temp[i][j][0] /
                    denominator_x;

                u[i][j][1] =
                    V_temp[i][j][1] /
                    denominator_y;
            }
        }
    }
}

void compute_m_eq() {
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            module_velocity = sqrt((u[i][j][0] * u[i][j][0]) + (u[i][j][1] * u[i][j][1]));

            m_eq[i][j][0] = rho[i][j];
            m_eq[i][j][1] = - 4.0 * rho[i][j] + 6.0 * eps[i][j] * pressure[i][j] + (3.0 * rho[i][j] * module_velocity * module_velocity) / (eps[i][j]);
            m_eq[i][j][2] =   4.0 * rho[i][j] - 9.0 * eps[i][j] * pressure[i][j] - (3.0 * rho[i][j] * module_velocity * module_velocity) / (eps[i][j]);
            m_eq[i][j][3] = rho[i][j] * u[i][j][0];

            m_eq[i][j][4] = -rho[i][j] * u[i][j][0];


            m_eq[i][j][5] = rho[i][j] * u[i][j][1];
            m_eq[i][j][6] = -rho[i][j] * u[i][j][1];


            m_eq[i][j][7] = (rho[i][j] * (u[i][j][0] * u[i][j][0] - u[i][j][1] * u[i][j][1])) / (eps[i][j]);
            m_eq[i][j][8] = (rho[i][j] * u[i][j][0] * u[i][j][1]) / (eps[i][j]);
        }
    }
}


void compute_m() {
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            for (int k = 0; k < Nc; k++) {
                temp_var = 0.0;
                for (int l = 0; l <= 8; l++) {
                    temp_var += (M[k][l] * f[i][j][l]);
                }
                m[i][j][k] = temp_var;
            }
        }
    }
}

void compute_f() {
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            for (int k = 0; k < Nc; k++) {
                temp_var = 0.0;
                for (int l = 0; l <= 8; l++) {
                    temp_var += (M_reversed[k][l] * m[i][j][l]);
                }
                f[i][j][k] = temp_var;
            }
        }
    }
}

void collide_m() {
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            for (int k = 0; k < Nc; k++) {
                m[i][j][k] = (m[i][j][k] * (1 - S[k] * dt) + S[k] * dt * m_eq[i][j][k])
                             + (1 - 0.5 * S[k] * dt) * source_term[i][j][k];
            }
        }
    }
}



void collision_step_for_momentum() {
    // SRT ---> initial_collision

    // need to perform the following steps:
    // 1) compute m_eq
    // 2) compute m = M * f
    // 4) m_after_collision = m - S * (m - m_eq) * dt // colision
    // 5) M^-1 * m_after_collision which returns to f-space
    // and then streaming and bc
    // and compute macroscopic variables

    compute_m();
    compute_m_eq();
    collide_m();
    compute_f();
}

void evolution_momentum_df(){
    collision_step_for_momentum();
    streaming();
    boundary();
}

// void collision() {
//     #pragma omp parallel for  
//     for (int i = 0; i <= Nx - 1; i++) {
//         for (int j = 0; j <= Ny - 1; j++) {
//             for (int k = 0; k < Nc; k++) {
//                 f[i][j][k] = f[i][j][k] * time_term + feq[i][j][k] * time_step_divided_by_tau + source_term[i][j][k];
//             }
//         }
//     }
// }