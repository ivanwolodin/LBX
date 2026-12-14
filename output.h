#pragma once

#include <iostream>
#include <fstream>
#include <cmath>

#include <string>
#include "vtk.h"

using std:: ofstream;
using std:: string;
using std:: endl;
using std:: cout;
using std::ios;
using std::sqrt;
using std::to_string;

void output_to_same_file(int step_time, string which_field) {
    ofstream filestr;

    string fileName = "res/" + which_field + ".txt";
    filestr.open(fileName, ios::app);
    if (which_field == "eps_x") {
        filestr <<step_time <<" "<< eps_x_current << endl;
    }
    if (which_field == "eps_y") {
        filestr <<step_time <<" "<< eps_y_current << endl;
    }

    if (which_field == "eps_T_current") {
        filestr <<step_time <<" "<< eps_T_current << endl;
    }

    if (which_field == "Nu_averaged_bottom") {
        filestr <<step_time <<" "<< Nu_averaged_bottom << endl;
    }
    if (which_field == "Nu_averaged_upper") {
        filestr <<step_time <<" "<< Nu_averaged_upper << endl;
    }
    if (which_field == "total_velocity") {
        filestr <<step_time <<" "<< total_velocity << endl;
    }
    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}

void output_field(int step_time, string which_field) {
    ofstream filestr;

    string fileName = "res/" + which_field + "_" + to_string(step_time) + ".txt";

    filestr.open(fileName);

    for (int x = 0; x <= Nx - 1; x++) {
//        filestr << "i = " << x << endl;
        for (int y = 0; y <= Ny - 1; y++) {

            if (which_field == "v") {
                filestr << x << " " << y << " " << u[x][y][1] << endl;
            }

            if (which_field == "u_module") {
                filestr << x << " " << y << " " << sqrt(u[x][y][0] * u[x][y][0] + u[x][y][1] * u[x][y][1])  << endl;
            }

            if (which_field == "u") {
                filestr << x << " " << y << " " << u[x][y][0] << endl;
            }

            if (which_field == "rho") {
                filestr << x << " " << y << " " << rho[x][y] << endl;
            }

            if (which_field == "pressure") {
                filestr << x << " " << y << " " << pressure[x][y] << endl;
            }

            if (which_field == "f") {
                for (int k = 0; k < Nc; k++) {
                    filestr << x << " " << y << " " << f[x][y][k] << endl;
                }
            }

            if (which_field == "psi") {
                filestr << x << " " << y << " " << psi[x][y] << endl;
            }

            if (which_field == "temperature") {
                filestr << x << " " << y << " " << temperature[x][y] << endl;
            }

            if (which_field == "eps") {
                filestr << x << " " << y << " " << eps[x][y] << endl;
            }

            // if (which_field == "k") {
            //     filestr << x << " " << y << " " << k[x][y] << endl;
            // }

            if (which_field == "feq") {
                for (int k = 0; k < Nc; k++) {
                    filestr << x << " " << y << " " << feq[x][y][k] << endl;
                }
            }

        }
        filestr << endl;
    }

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}

void output_evolution() {
    ofstream filestr;
    string fileName = "res/evolution.txt";

    filestr.open(fileName, ios::app);
//    if (filestr == NULL) cout << "error! didn't open the file!" << endl;

    for (int x = 0; x <= Nx - 1; x++) {
        for (int y = 0; y <= Ny - 1; y++) {
            filestr << sqrt(u[x][y][0] * u[x][y][0] + u[x][y][1] * u[x][y][1]) << endl;
        }
    }

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}

void dump_all_fields(int step_time){
    output_field(step_time, "u");
    output_field(step_time, "v");
    output_field(step_time, "rho");
    output_field(step_time, "temperature");
    output_to_same_file(step_time, "Nu");
}

void output_fields(int step_time) {
    if ((step_time <= 50000 && step_time % 1000 == 0) || 
        (step_time > 50000 && step_time <= 100000 && step_time % 10000 == 0) || 
        (step_time > 100000 && step_time % 50000 == 0) || 
        (step_time > 1000000 && step_time % 100000 == 0)){
        // dump_all_fields(step_time);
        // output_field_vti(step_time);
        // output_field_vtk_evolution(step_time);
        output_field(step_time, "u");
        output_field(step_time, "v");
        // output_field(step_time, "rho");
        output_field(step_time, "temperature");
        output_to_same_file(step_time, "total_velocity");
        output_to_same_file(step_time, "Nu_averaged_upper");
        output_to_same_file(step_time, "Nu_averaged_bottom");
        output_to_same_file(step_time, "eps_x");
        output_to_same_file(step_time, "eps_y");
        output_to_same_file(step_time, "eps_T_current");
    }
}
