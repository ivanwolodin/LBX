
#ifndef LATTICE_BOLTZMANN_METHOD_INITIAL_DISTRIBUTION_H
#define LATTICE_BOLTZMANN_METHOD_INITIAL_DISTRIBUTION_H

void initial_distribution() {
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            u[i][j][0] = 0.0;
            u[i][j][1] = 0.0;

            rho[i][j] = 1.000;
            inversed_rho[i][j] = 1.0 / rho[i][j];
        }
    }

    for (int i = 1; i <= Nx - 2; i++) {
        u[i][Ny - 1][0] = u_wall;
    }

    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            for (int k = 0; k <= Nc; k++) {
                f[i][j][k] = 0.0;
            }
        }
    }
    output_fields(0);

    compute_feq();
    collision_step();
    compute_macroscopic_values();
}

#endif //LATTICE_BOLTZMANN_METHOD_INITIAL_DISTRIBUTION_H
