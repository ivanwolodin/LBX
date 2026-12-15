#pragma once

#include "constants.h"


int Ny = 200;
int Nx = 200;

int Nc = 9;
int N_theta = 5;



double sigma_t = 1.0; // ?

const double sound_speed_squared = 1.0 / 3.0;

const double sound_speed_squared_theta = 0.2;


// ===========================================================================
// ===================== DIMENSIONLESS CONSTANTS =============================
// ===========================================================================

double Prandtl_number = 0.71;//7.01;
// double Darcy_number = pow(10, -2);
// double Darcy_number_bottom = pow(10, -4);


double aspect_ratio = Ny / Nx;

// double permeability = Darcy_number * Ny * Ny;
double porosity = 0.5;


double tau1 = 0.580;
double viscosity = sound_speed_squared * (tau1 - 0.5);

double tau_theta1 = ((viscosity / Prandtl_number) * (1.0 / (sigma_t * sound_speed_squared_theta))) + 0.5;

double alpha = viscosity / Prandtl_number; // thermal diffusivity

// temperature boundary conditions
double temperature_wall_left = 1.0; // 1.0 / 2.0;
double temperature_wall_right = 0.0;

double temperature_ref = temperature_wall_left / 2;
double temperature_initial = 0.0;


// classical approach

double temperature_wall_top = 0.0;
double temperature_wall_bottom = 1.0;
double grad_T = temperature_wall_left - temperature_wall_right;
// double temperature_wall_bottom = (alpha * viscosity * Rayleigh_number) / (g_beta_t * Nx * permeability_y);
// double grad_T = temperature_wall_bottom - temperature_wall_top;
// double g_beta_t = (alpha * viscosity * Rayleigh_number) / (grad_T * Nx * Nx * Nx);

// ================================================================
// DOI:10.17072/1994-3598-2024-4-55-63
// ================================================================
// Anisotropy parameter
double zeta = 1;

// Permeability tensor
double permeability_y = 1;
double permeability_x = permeability_y / zeta;



double Rayleigh_number_ann = 50;//(g_beta_t * grad_T * permeability_y * Ny) / (alpha * viscosity);
double Rayleigh_number = 100000;
double length = Nx - 1;
double g_beta_t = (alpha * viscosity * Rayleigh_number) / (grad_T * length * length * length);
// double g_beta_t = (Rayleigh_number_ann * (alpha * viscosity)) / (grad_T * permeability_y * Ny);
// double Rayleigh_number = Rayleigh_number_ann * (Ny*Ny / permeability_y);
// double permeability_y = (alpha * viscosity * Rayleigh_number) / (grad_T * Nx);
// double permeability_x = permeability_y / zeta;
double Darcy_number = permeability_x / (Ny * Ny);
// ================================================================

double characteristic_velocity = sqrt(g_beta_t * grad_T * Nx);
double Mach_number = sqrt(3.0) * characteristic_velocity;

// double tau = 0.5 + Mach_number * sqrt ((3.0 * Prandtl_number) / Rayleigh_number);
// double tau_theta = 0.5 + (5.0 * (tau - 0.5)) / (3.0 * Prandtl_number);
double tau = tau1;
double tau_theta = tau_theta1;

double tau_article = 0.5 + Mach_number * sqrt ((3.0 * Prandtl_number) / Rayleigh_number);
double tau_theta_article = 0.5 + (5.0 * (tau - 0.5)) / (3.0 * Prandtl_number);

// ===========================================================================
// ================== FREQUENCY RELAXATION VECTORS ===========================
// ===========================================================================


double s7 = 1.0 / tau;
double s8 = s7;

double s0 = 1.9;
double s1 = 1.9;
double s2 = s1;
double s3 = s0;
double s4 = 1.2;
double s5 = s0;
double s6 = s4;

const double S[9] = {
    // s0,
    // s1,
    // s2,
    // s3,
    // s4,
    // s5,
    // s6,
    // s7,
    // s8,
    // 0.8,
    // 1.1,
    // 1.1,
    // 0.8,
    // 1.2,
    // 0.8,
    // 1.2,
    // 1.0 / tau,
    // 1.0 / tau,
    1.0,
    1.1,
    1.1,
    1.0,
    1.2,
    1.0,
    1.2,
    1.0 / tau,
    1.0 / tau,
};

double ksi_0 = 1.0;
double ksi_1 = 1.0 / tau_theta;
double ksi_2 = 1.0 / tau_theta;
double ksi_3 = 1.5;
double ksi_4 = 1.5;

const double S_temperature[5] = {
    ksi_0,
    ksi_1,
    ksi_2,
    ksi_3,
    ksi_4,
};