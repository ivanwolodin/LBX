#pragma once

void initial_distribution()
{
    double Nyy = Ny - 1;
    for (int i = 0; i <= Nx - 1; i++)
    {
        for (int j = 0; j <= Ny - 1; j++)
        {
            u[i][j][0] = 0.0;
            u[i][j][1] = 0.0;

            V_temp[i][j][0] = 0.0;
            V_temp[i][j][1] = 0.0;
            psi[i][j] = 0.0;
            rho[i][j] = 1.0;
            inversed_rho[i][j] = 1.0 / rho[i][j];

            eps[i][j] = 1.0;
            // k[i][j] = permeability * 1000000.0;

            pressure[i][j] = sound_speed_squared * rho[i][j];
            // temperature[i][j] = 0.0;
            temperature[i][j] = temperature_wall_bottom - (temperature_wall_bottom - temperature_wall_top) * (static_cast<double>(j) / (Nyy));
        }
    }

    // for (int i = 0; i <= Nx - 1; i++){
    //     for (int j = 0; j <= Ny - 1; j++){
    //         eps[i][j] = porosity;
    //         // k[i][j] = permeability;
    //     }
    // }

    for (int i = 0; i <= Nx - 1; i++)
    {
        for (int j = 0; j <= Ny - 1; j++)
        {
            for (int k = 0; k < Nc; k++)
            {
                feq[i][j][k] = rho[i][j] * w[k];
                source_term[i][j][k] = 0.0;
                f[i][j][k] = feq[i][j][k];
            }
            for (int k = 0; k < N_theta; k++)
            {
                theta[i][j][k] = temperature[i][j] * w_theta[k];
            }
        }
    }

    output_fields(0);

    //    compute_feq();
    compute_body_force();
    compute_total_force();
    compute_source_term();
    compute_m_eq();
    compute_n_eq();
    // compute_geq_brutal();

}

void dump_initial_params()
{
    ofstream filestr;

    string fileName = "initial_params.txt";

    filestr.open(fileName);
    filestr << "Nx= " << Nx << endl;
    filestr << "Ny= " << Ny << endl;
    filestr << "temperature_wall_bottom= " << temperature_wall_bottom << endl;
    filestr << "temperature_wall_top= " << temperature_wall_top << endl;
    filestr << "tau_f= " << tau << endl;
    filestr << "tau_theta= " << tau_theta << endl;
    filestr << "viscosity= " << viscosity << endl;
    filestr << "tau_theta_article= " << tau_theta_article << endl;
    filestr << "tau_article= " << tau_article << endl;
    // filestr << "g_beta_t_conv= " << g_beta_t_conv << endl;

    filestr << endl
            << endl;
    filestr << "zeta= " << zeta << endl;
    filestr << "permeability_x= " << permeability_x << endl;
    filestr << "permeability_y= " << permeability_y << endl;

    filestr << "alpha= " << alpha << endl;

    filestr << endl
            << endl;
    filestr << "Darcy_number= " << Darcy_number << endl;
    // filestr << "permeability= " << permeability << endl;
    filestr << "porosity= " << porosity << endl;

    filestr << "Re= " << (u_x0 * Ny) / (viscosity) << endl;
   
    filestr << "Prandtl_number= " << Prandtl_number << endl;
    filestr << "Rayleigh_number= " << Rayleigh_number << endl;

    filestr << "Rayleigh_number_ann= " << Rayleigh_number_ann << endl;

    filestr << "g_beta_t= " << g_beta_t << endl;

    filestr << "_________________________________" << endl;

    for (int k = 0; k <= Nc - 1; k++)
    {
        filestr << "S [ " << k << " ] = " << S[k] << endl;
    }
    filestr << "_________________________________" << endl;
    for (int k = 0; k <= N_theta - 1; k++)
    {
        filestr << "S_theta [ " << k << " ] = " << S_temperature[k] << endl;
    }

    filestr.close();
    if (filestr.is_open())
        cout << "The file has not been closed!" << endl;
}
