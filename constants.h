#pragma once

#include <vector>
#include <cmath>
#include "controlling_params.h"

using std::cos;
using std::sin;
using std::sqrt;
using std::vector;
// using std: M_PI;

// double Rayleigh_number = 0.0; // will be calculated later

// ===========================================================================
// ===========================================================================

vector<vector<vector<double>>> f(Nx, vector<vector<double>>(Ny, vector<double>(9)));
vector<vector<vector<double>>> u(Nx, vector<vector<double>>(Ny, vector<double>(2)));
vector<vector<vector<double>>> V_temp(Nx, vector<vector<double>>(Ny, vector<double>(2)));
vector<vector<vector<double>>> feq(Nx, vector<vector<double>>(Ny, vector<double>(9)));

vector<vector<vector<double>>> total_force(Nx, vector<vector<double>>(Ny, vector<double>(2)));
vector<vector<vector<double>>> body_force(Nx, vector<vector<double>>(Ny, vector<double>(2)));

double numerical_accuracy = 1.0 * pow(10, -10);
vector<vector<vector<double>>> u_previous(Nx, vector<vector<double>>(Ny, vector<double>(2)));

// vector<vector<vector<double> > > gravity(Nx, vector<vector<double> >(Ny, vector<double>(2)));
vector<vector<vector<double>>> source_term(Nx, vector<vector<double>>(Ny, vector<double>(9)));

vector<vector<double>> rho(Nx, vector<double>(Ny));
vector<vector<double>> pressure(Nx, vector<double>(Ny));
vector<vector<double>> inversed_rho(Nx, vector<double>(Ny));

vector<vector<double>> eps(Nx, vector<double>(Ny));
// vector<vector<double>> k(Nx, vector<double>(Ny));

vector<vector<double>> psi(Nx, vector<double>(Ny));

vector<vector<vector<double>>> m(Nx, vector<vector<double>>(Ny, vector<double>(Nc)));
vector<vector<vector<double>>> m_eq(Nx, vector<vector<double>>(Ny, vector<double>(Nc)));

vector<vector<double>> temperature(Nx, vector<double>(Ny));
vector<vector<double>> temperature_previous(Nx, vector<double>(Ny));
vector<vector<vector<double>>> nm(Nx, vector<vector<double>>(Ny, vector<double>(N_theta)));
vector<vector<vector<double>>> nm_eq(Nx, vector<vector<double>>(Ny, vector<double>(N_theta)));
// vector<vector<vector<double> > > theta_eq(Nx, vector<vector<double> >(Ny, vector<double>(N_theta)));
vector<vector<vector<double>>> theta(Nx, vector<vector<double>>(Ny, vector<double>(N_theta)));

vector<double> T_boundary_upper_wall(Nx);
double xi_bc;

const double w[9] = {
    16 / 36.0,
    4 / 36.0,
    4 / 36.0,
    4 / 36.0,
    4 / 36.0,
    1 / 36.0,
    1 / 36.0,
    1 / 36.0,
    1 / 36.0};

const double M[9][9] = {
    {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0},
    {-4.0, -1.0, -1.0, -1.0, -1.0, 2.0, 2.0, 2.0, 2.0},
    {4.0, -2.0, -2.0, -2.0, -2.0, 1.0, 1.0, 1.0, 1.0},
    {0.0, 1.0, 0.0, -1.0, 0.0, 1.0, -1.0, -1.0, 1.0},
    {0.0, -2.0, 0.0, 2.0, 0.0, 1.0, -1.0, -1.0, 1.0},
    {0.0, 0.0, 1.0, 0.0, -1.0, 1.0, 1.0, -1.0, -1.0},
    {0.0, 0.0, -2.0, 0.0, 2.0, 1.0, 1.0, -1.0, -1.0},
    {0.0, 1.0, -1.0, 1.0, -1.0, 0.0, 0.0, 0.0, 0.0},
    {0.0, 0.0, 0.0, 0.0, 0.0, 1.0, -1.0, 1.0, -1.0},
};

const double M_reversed[9][9] = {
    {1.0 / 9.0, -1.0 / 9.0, 1.0 / 9.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
    {1.0 / 9.0, -1.0 / 36.0, -1.0 / 18.0, 1.0 / 6.0, -1.0 / 6.0, 0.0, 0.0, 1.0 / 4.0, 0.0},
    {1.0 / 9.0, -1.0 / 36.0, -1.0 / 18.0, 0.0, 0.0, 1.0 / 6.0, -1.0 / 6.0, -1.0 / 4.0, 0.0},
    {1.0 / 9.0, -1.0 / 36.0, -1.0 / 18.0, -1.0 / 6.0, 1.0 / 6.0, 0, 0, 1.0 / 4.0, 0.0},
    {1.0 / 9.0, -1.0 / 36.0, -1.0 / 18.0, 0.0, 0.0, -1.0 / 6.0, 1.0 / 6.0, -1.0 / 4.0, 0.0},
    {1.0 / 9.0, 1.0 / 18.0, 1.0 / 36.0, 1.0 / 6.0, 1.0 / 12.0, 1.0 / 6.0, 1.0 / 12.0, 0.0, 1.0 / 4.0},
    {1.0 / 9.0, 1.0 / 18.0, 1.0 / 36.0, -1.0 / 6.0, -1.0 / 12.0, 1.0 / 6.0, 1.0 / 12.0, 0.0, -1.0 / 4.0},
    {1.0 / 9.0, 1.0 / 18.0, 1.0 / 36.0, -1.0 / 6.0, -1.0 / 12.0, -1.0 / 6.0, -1.0 / 12.0, 0.0, 1.0 / 4.0},
    {1.0 / 9.0, 1.0 / 18.0, 1.0 / 36.0, 1.0 / 6.0, 1.0 / 12.0, -1.0 / 6.0, -1.0 / 12.0, 0.0, -1.0 / 4.0},
};

const double N[5][5] = {
    {1.0, 1.0, 1.0, 1.0, 1.0},
    {0.0, 1.0, 0.0, -1.0, 0.0},
    {0.0, 0.0, 1.0, 0.0, -1.0},
    {-4.0, 1.0, 1.0, 1.0, 1.0},
    {0.0, 1.0, -1.0, 1.0, -1.0},
};

const double N_reversed[5][5] = {
    {0.2, -0.0, -0.0, -0.2, -0.0},
    {0.2, 0.5, 0.0, 0.05, 0.25},
    {0.2, -0.0, 0.5, 0.05, -0.25},
    {0.2, -0.5, -0.0, 0.05, 0.25},
    {0.2, -0.0, -0.5, 0.05, -0.25},
};

const double cx[9] = {0.0, 1.0, 0.0, -1.0, 0.0, 1.0, -1.0, -1.0, 1.0};
const double cy[9] = {0.0, 0.0, 1.0, 0.0, -1.0, 1.0, 1.0, -1.0, -1.0};

const double cx_theta[5] = {0.0, 1.0, 0.0, -1.0, 0.0};
const double cy_theta[5] = {0.0, 0.0, 1.0, 0.0, -1.0};

const double w_theta[5] = {
    3.0 / 5.0,
    1 / 10.0,
    1 / 10.0,
    1 / 10.0,
    1 / 10.0,
};

double w_strange = -2.0;

const int steps_number = 10000000;
int output_frequency = 1000;

// double tau_diffus = 0.52; // 0.5000045;
// double tau = Schmidt_number * (tau_diffus - 0.5) + 0.5;


double dt = 1.0;

// terms for efficiency in collision step
double time_step_divided_by_tau = dt / tau;
double time_term = 1 - time_step_divided_by_tau;

double local_velocity;   // u * cx + v * cy velocity at i, j
double velocity_squared; // u * u + v * v

// terms in expansion of feq
const double first_term_expansion = 1.0 / sound_speed_squared;
const double second_term_expansion = 1.0 / (2 * sound_speed_squared * sound_speed_squared);
const double third_term_expansion = 1.0 / (2 * sound_speed_squared);

double temporary_var_for_rho = 0.0;
double temporary_var_for_u = 0.0;
double temporary_var_for_v = 0.0;

double temporary_var_for_real_velocity = 0.0;

double L0 = 0.0;
double F_eps = 0.0;
double L1 = 0.0;

// aux term for source
double time_source_term = 1 - 0.5 / tau;

// integral velocity, density
double total_velocity = 0.0;
double total_density = 0.0;

double rho_in = 0.0;

double u_x0 = 1.0 * 0.01; // 0.004;
double u_y0 = 0.0;

double u_bottom = 0.0;
double v_bottom = 0.0;

int porosity_start_node = Nx / 2;
int porosity_end_node = Nx - 1;

double rho_upper = 0.0;
double rho_bottom = 0.0;

double module_velocity;

// double Re_LBM = (sin(alpha_d) * gravity_LBM * Ny * Ny * Ny) / (viscosity * viscosity);

double temp_var = 0.0;

double source_term_0 = 0.0;
double source_term_1 = 0.0;
double source_term_2 = 0.0;
double source_term_3 = 0.0;
double source_term_4 = 0.0;
double source_term_5 = 0.0;
double source_term_6 = 0.0;
double source_term_7 = 0.0;
double source_term_8 = 0.0;

double s_o_u = 0.0;

double numerator_x = 0.0;
double denominator_x = 0.0;

double eps_x_current;
double eps_y_current;
double eps_T_current;

double numerator_y = 0.0;
double denominator_y = 0.0;

double convergence_criterion = pow(10, -10);

double total_pressure = 0.0;

double velocity_square = 0.0;

double temporary_var_for_concentration = 0.0;

double total_concentration = 0.0;

double S_visco_eff = 0.0;

double S_diff_eff = 0.0;

double temporary_var_for_temperature = 0.0;
double total_temperature = 0.0;

// double Rayleigh_number = (gravity_LBM * beta_t * (temperature_wall_bottom - temperature_wall_top) * Nx * Nx * Nx) / (viscosity * diffusivity);


double rho_ij = 0.0;
double conc_term = 0.0;
double temp_term = 0.0;


double Nu_averaged_bottom;
double Nu_averaged_upper;
double sum_bottom = 0.0;
double dTdx_bottom = 0.0;
double sum_upper = 0.0;
double dTdx_upper = 0.0;

double Nu_averaged_left;


const double infinite_permeability = permeability_y * 10000000;