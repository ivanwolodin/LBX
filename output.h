#include <iostream>
#include <fstream>
#include <cmath>

#include <string>

using std:: ofstream;
using std:: string;
using std:: endl;
using std:: cout;
using std::ios;
using std::sqrt;
using std::to_string;

#ifndef LATTICE_BOLTZMANN_METHOD_OUTPUT_H
#define LATTICE_BOLTZMANN_METHOD_OUTPUT_H

void output_field(int step_time, string which_field) {
    ofstream filestr;

    string fileName = "res/" + which_field + "_" + to_string(step_time) + ".txt";

    filestr.open(fileName);
//    if (filestr == NULL) cout << "error! didn't open the file!" << endl;

    for (int x = 0; x <= Nx - 1; x++) {
//        filestr << "i = " << x << endl;
        for (int y = 0; y <= Ny - 1; y++) {

            if (which_field == "v") {
                filestr << x << " " << y << " " << u[1][x][y] << endl;
            }

            if (which_field == "u") {
                filestr << x << " " << y << " " << u[0][x][y] << endl;
            }

            if (which_field == "rho") {
                filestr << x << " " << y << " " << rho[x][y] << endl;
            }

            if (which_field == "streamline") {
                filestr << x << " " << y << " " << streamline[x][y] << endl;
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
            filestr << sqrt(u[0][x][y] * u[0][x][y] + u[1][x][y] * u[1][x][y]) << endl;
        }
    }

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}


void output_fields(int step_time){
    if (step_time % output_frequency == 0){
        output_field(step_time, "u");
        output_field(step_time, "v");
        output_field(step_time, "streamline");
        // output_field(step_time, "rho");
        
        // output_evolution();
    }
}

#endif //LATTICE_BOLTZMANN_METHOD_OUTPUT_H
