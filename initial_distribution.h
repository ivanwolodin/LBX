
#ifndef LATTICE_BOLTZMANN_METHOD_INITIAL_DISTRIBUTION_H
#define LATTICE_BOLTZMANN_METHOD_INITIAL_DISTRIBUTION_H

void initial_distribution() {
    // for (int i = 0; i <= Nx - 1; i++) {
    //     for (int j = 0; j <= Ny - 1; j++) {
    //         // u[0][i][j] = 0.0;
    //         // u[1][i][j] = 0.0;

    //         rho[i][j] = 1.000;
    //         // inversed_rho[i][j] = 1.0 / rho[i][j];
    //     }
    // }

    // for (int i = 1; i <= Nx - 2; i++) {
        // u[0][i][Ny - 1] = u_wall;
    // }

    // Taylor-green vortex
    const double rho0 = 1.0;
    const double kx = 2.0 * M_PI / Nx;
    const double ky = 2.0 * M_PI / Ny;

    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {
            u[0][i][j] = u_0 * sin(kx * i) * cos(ky * j);
            u[1][i][j] = -u_0 * cos(kx * i) * sin(ky * j);

            rho[i][j] = rho0;
            inversed_rho[i][j] = 1.0 / rho0;
        }
    }
    
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            for (int k = 0; k < Nc; k++) {
                f[k][i][j] = 0;//feq[k][i][j];
            }
        }
    }
    compute_feq();
    output_fields(0);

    
    collision_step();
    compute_macroscopic_values();
}

#endif //LATTICE_BOLTZMANN_METHOD_INITIAL_DISTRIBUTION_H
