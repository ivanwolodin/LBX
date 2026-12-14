#pragma once
#include "constants.h"


void compute_temperature() {
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            temporary_var_for_temperature = 0.0;
            for (int k = 0; k < N_theta; k++) {
                temporary_var_for_temperature += theta[i][j][k];
            }
            temperature[i][j] = temporary_var_for_temperature;
        }
    }
}

void boundary_temperature(){
    // // adiabatic top and bottom
    // for (int i = 1; i < Nx - 1; i++) {
    //     for (int k = 0; k < N_theta; k++) {
    //         theta[i][0][k] = theta[i][1][k];
    //         theta[i][Ny - 1][k] = theta[i][Ny - 2][k];
    //     }
    // }

    // // left temperature_wall_left = 1.0
    // for (int j = 1; j < Ny - 1; j++) {
    //     theta[0][j][1] = temperature_wall_left * (w_theta[1] + w_theta[3]) - theta[0][j][3];
    // }

    // // right temperature_wall_left = 0.0
    // for (int j = 1; j < Ny - 1; j++) {
    //     theta[Nx - 1][j][3] = temperature_wall_right * (w_theta[3] + w_theta[1]) - theta[Nx - 1][j][1];
    // }

    // vertical gradient
    for (int i = 0; i <= Nx - 1; i++) {
        theta[i][0][2] = temperature_wall_bottom * (w_theta[2] + w_theta[4]) - theta[i][0][4];
        theta[i][Ny - 1][4] = temperature_wall_top * (w_theta[4] + w_theta[2]) - theta[i][Ny - 1][2];
    }
    // periodic left and right
    for (int j = 0; j <= Ny - 1; j++) {
        theta[0][j][3] = theta[Nx - 1][j][3];
        theta[Nx - 1][j][1] = theta[0][j][1];
    }
    
    
    // for (int i = 0; i <= Nx - 1; i++) {
    //     theta[i][0][2] = temperature_wall_bottom * (w_theta[2] + w_theta[4]) - theta[i][0][4];
    //     theta[i][Ny - 1][4] = T_boundary_upper_wall[i] * (w_theta[4] + w_theta[2]) - theta[i][Ny - 1][2];
    // }

    // // adiabatic left and right
    // for (int j = 0; j <= Ny - 1; j++) {
    //     for (int k = 0; k < N_theta; k++) {
    //         theta[0][j][k] = theta[1][j][k];
    //         theta[Nx - 1][j][k] = theta[Nx - 2][j][k];
    //     }
    // }

    

}

void streaming_temperature(){
    for (int x = Nx - 1; x >= 1; x--) {
        for (int y = Ny - 1; y >= 0; y--) {
            theta[x][y][1] = theta[x - 1][y][1];
        }
    }

    for (int x = Nx - 1; x >= 0; x--) {
        for (int y = Ny - 1; y >= 1; y--) {
            theta[x][y][2] = theta[x][y - 1][2];
        }
    }

    for (int x = 0; x <= Nx - 2; x++) {
        for (int y = 0; y <= Ny - 1; y++) {
            theta[x][y][3] = theta[x + 1][y][3];
        }
    }

    for (int x = 0; x <= Nx - 1; x++) {
        for (int y = 0; y <= Ny - 2; y++) {
            theta[x][y][4] = theta[x][y + 1][4];
        }
    }
}

void compute_n(){
    for (int i = 0; i <= Nx - 1; i++) {
            for (int j = 0; j <= Ny - 1; j++) {
                for (int k = 0; k < N_theta; k++) {
                    temp_var = 0.0;
                    for (int l = 0; l <= 4; l++) {
                        temp_var += (N[k][l] * theta[i][j][l]);
                    }
                    // в пространстве М для функции распределения температуры
                    nm[i][j][k] = temp_var;
                }
            }
        }
}

void compute_n_eq(){
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            nm_eq[i][j][0] = temperature[i][j];
            nm_eq[i][j][1] = (u[i][j][0] * temperature[i][j]) / sigma_t;
            nm_eq[i][j][2] = (u[i][j][1] * temperature[i][j]) / sigma_t;
            nm_eq[i][j][3] = w_strange * temperature[i][j];
            nm_eq[i][j][4] = 0.0;
        }
    }
}

void collide_n(){
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            for (int k = 0; k < N_theta; k++) {
                nm[i][j][k] = (nm[i][j][k] * (1 - S_temperature[k] * dt) + 
                                S_temperature[k] * dt * nm_eq[i][j][k]);
            }
        }
    }
}

void compute_theta(){
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            for (int k = 0; k < N_theta; k++) {
                temp_var = 0.0;
                for (int l = 0; l <= 4; l++) {
                    temp_var += (N_reversed[k][l] * nm[i][j][l]);
                }
                theta[i][j][k] = temp_var;
            }
        }
    }
}

void collision_step_for_temperature(){
    compute_n();
    compute_n_eq();
    collide_n();
    compute_theta();
}

void evolution_temperature_df() {
    collision_step_for_temperature();
    streaming_temperature();
    boundary_temperature();
}
