#include "constants.h"
#include "lbm.h"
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
using std::cerr;

#ifndef LATTICE_BOLTZMANN_METHOD_OUTPUT_H
#define LATTICE_BOLTZMANN_METHOD_OUTPUT_H

// void output_field(int step_time, string which_field) {
//     ofstream filestr;

//     string fileName = "res/" + which_field + "_" + to_string(step_time) + ".txt";

//     filestr.open(fileName);
// //    if (filestr == NULL) cout << "error! didn't open the file!" << endl;

//     for (int x = 0; x <= Nx - 1; x++) {
// //        filestr << "i = " << x << endl;
//         for (int y = 0; y <= Ny - 1; y++) {

//             if (which_field == "v") {
//                 filestr << x << " " << y << " " << u[1][x][y] << endl;
//             }

//             if (which_field == "u") {
//                 filestr << x << " " << y << " " << u[0][x][y] << endl;
//             }

//             if (which_field == "rho") {
//                 filestr << x << " " << y << " " << rho[x][y] << endl;
//             }

//             if (which_field == "streamline") {
//                 filestr << x << " " << y << " " << streamline[x][y] << endl;
//             }

//         }
//         filestr << endl;
//     }

//     filestr.close();
//     if (filestr.is_open()) cout << "The file has not been closed!" << endl;
// }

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

void dump_initial_params() {
    ofstream filestr;

    string fileName = "initial_params.txt";

    filestr.open(fileName);

    filestr << "Nx= " << Nx << endl;
    filestr << "Ny= " << Ny << endl;

    filestr << "tau= " << tau << endl;
    filestr << "viscosity= " << sound_speed_squared * (tau - 0.5) * dt << endl;

    filestr << endl << endl;


    filestr << "_________________________________" << endl;

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}


double kinetic_energy() {
    double energy = 0.0;

    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {
            energy += u[0][i][j] * u[0][i][j]
                    + u[1][i][j] * u[1][i][j];
        }
    }

    energy *= 0.5 / (Nx * Ny);

    return energy;
}

// void output_fields(int step_time){
//     if (step_time % output_frequency == 0){
//         output_field(step_time, "u");
//         output_field(step_time, "v");
//         streamline_calculations();
//         output_field(step_time, "streamline");
//         // output_field(step_time, "rho");
        
//         // output_evolution();
//     }
// }
// 

template <class Getter>
void write_text(const string& path, Getter value) {
    ofstream out(path);
    if (!out) { cerr << "cannot open " << path << '\n'; return; }

    for (int x = 0; x < Nx; ++x) {
        for (int y = 0; y < Ny; ++y)
            out << x << ' ' << y << ' ' << value(x, y) << '\n';
        out << '\n';
    }
}

// value(x, y) возвращает значение поля в ячейке (x, y)
template <class Getter>
bool write_binary(const std::string& path, Getter value) {
    std::ofstream out(path, std::ios::binary);
    if (!out) {
        std::cerr << "cannot open " << path << '\n';
        return false;
    }

    std::vector<double> row(Ny);                 // буфер на одну строку
    for (int x = 0; x < Nx; ++x) {
        for (int y = 0; y < Ny; ++y)
            row[y] = value(x, y);                // при необходимости float -> double
        out.write(reinterpret_cast<const char*>(row.data()),
                  Ny * sizeof(double));
    }

    return static_cast<bool>(out);               // false, если запись не удалась (диск полон и т.п.)
}

void output_field(int step_time, const string& which_field) {
    
    // const string path = "res/" + which_field + "_" + to_string(step_time) + ".txt";
    // if      (which_field == "u")          write_text(path, [&](int x, int y) { return u[0][x][y]; });
    // else if (which_field == "v")          write_text(path, [&](int x, int y) { return u[1][x][y]; });
    // else if (which_field == "rho")        write_text(path, [&](int x, int y) { return rho[x][y]; });
    // else if (which_field == "streamline") write_text(path, [&](int x, int y) { return streamline[x][y]; });

    const std::string path = "res/" + which_field + "_" + std::to_string(step_time) + ".bin";
    if      (which_field == "u")          write_binary(path, [&](int x, int y) { return u[0][x][y]; });
    else if (which_field == "v")          write_binary(path, [&](int x, int y) { return u[1][x][y]; });
    else if (which_field == "rho")        write_binary(path, [&](int x, int y) { return rho[x][y]; });
    else if (which_field == "streamline") write_binary(path, [&](int x, int y) { return streamline[x][y]; });

}
void output_fields(int step_time) {
    if (step_time % output_frequency != 0) return;  // условие одинаково у всех потоков

    streamline_calculations();   // зовут ВСЕ потоки; барьер в конце omp for

    #pragma omp sections         // три файла пишутся тремя потоками параллельно
    {
        #pragma omp section
        output_field(step_time, "u");
        #pragma omp section
        output_field(step_time, "v");
        #pragma omp section
        output_field(step_time, "streamline");
    }   // неявный барьер: никто не пойдёт менять u, пока файлы пишутся
}
#endif //LATTICE_BOLTZMANN_METHOD_OUTPUT_H
