#include <vector>
using std::vector;

int Nx = 100;
int Ny = 100;
int Nc = 9;

vector<vector<vector<double> > > f(Nx, vector<vector<double> >(Ny, vector<double>(9)));
vector<vector<vector<double> > > u(Nx, vector<vector<double> >(Ny, vector<double>(2)));
vector<vector<vector<double> > > feq(Nx, vector<vector<double> >(Ny, vector<double>(9)));

vector<vector<double> > rho(Nx, vector<double>(Ny));
vector<vector<double> > inversed_rho(Nx, vector<double>(Ny));

vector<vector<double> > streamline(Nx, vector<double>(Ny));

const double w[9] = {
        16 / 36.0,
        4 / 36.0,
        4 / 36.0,
        4 / 36.0,
        4 / 36.0,
        1 / 36.0,
        1 / 36.0,
        1 / 36.0,
        1 / 36.0
};

const double c[9][2] = {
        {0,  0},
        {1,  0},
        {0,  1},
        {-1, 0},
        {0,  -1},
        {1,  1},
        {-1, 1},
        {-1, -1},
        {1,  -1}
};

const int steps_number = 10000;
int output_frequency = steps_number / 10;


//double rho;
double tau = 0.603;
double u_wall = 0.1;

double dt = 1.0;

// terms for efficiency in collision step
double time_step_divided_by_tau = dt / tau;
double time_term = 1 - time_step_divided_by_tau;

double local_velocity; // u * cx + v * cy velocity at i, j
double velocity_squared; // u * u + v * v

const double sound_speed_squared = 1.0 / 3.0;

// terms in expansion of feq
const double first_term_expansion = 1.0 / sound_speed_squared;
const double second_term_expansion = 1.0 / (2 * sound_speed_squared * sound_speed_squared);
const double third_term_expansion = 1.0 / (2 * sound_speed_squared);

double temporary_var_for_rho = 0.0;
double temporary_var_for_u = 0.0;
double temporary_var_for_v = 0.0;


#ifndef LATTICE_BOLTZMANN_METHOD_CONSTANTS_H
#define LATTICE_BOLTZMANN_METHOD_CONSTANTS_H

#endif
