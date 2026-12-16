#pragma once

// ===========================================================================
// Вывод результатов в каталог res/
// ===========================================================================

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

#include "diagnostics.h"
#include "fields.h"
#include "vtk.h"

using std::cerr;
using std::cout;
using std::endl;
using std::ofstream;
using std::string;
using std::to_string;

// void prepare_output_directory() {
//     std::filesystem::create_directories(output_dir);
// }

// Открывает файл на запись. Если не получилось -- сообщает об этом
// (запись в неоткрытый поток безопасна и ничего не делает).
ofstream open_output(const string& file_name, std::ios::openmode mode = std::ios::out) {
    ofstream file(file_name, mode);
    if (!file) {
        cerr << "Cannot open file: " << file_name << endl;
    }
    return file;
}

// Дописывает строку "step value" в res/<name>.txt
void append_to_file(const string& name, int step_time, double value) {
    ofstream file = open_output(output_dir + name + ".txt", std::ios::app);
    file << step_time << " " << value << '\n';
}

// Пишет поле на сетке в формате "x y value"; блоки по x разделены пустой строкой (gnuplot)
template <class ValueAt>
void write_grid(const string& file_name, ValueAt value_at) {
    ofstream file = open_output(file_name);
    for (int x = 0; x < Nx; ++x) {
        for (int y = 0; y < Ny; ++y) {
            file << x << " " << y << " " << value_at(x, y) << '\n';
        }
        file << '\n';
    }
}

// Допустимые which_field: u, v, u_module, rho, pressure, temperature, eps, f
void output_field(int step_time, const string& which_field) {
    const string file_name = output_dir + which_field + "_" + to_string(step_time) + ".txt";

    if (which_field == "u") {
        write_grid(file_name, [](int x, int y) { return u[x][y][0]; });
    } else if (which_field == "v") {
        write_grid(file_name, [](int x, int y) { return u[x][y][1]; });
    } else if (which_field == "u_module") {
        write_grid(file_name, [](int x, int y) {
            return std::sqrt(u[x][y][0] * u[x][y][0] + u[x][y][1] * u[x][y][1]);
        });
    } else if (which_field == "rho") {
        write_grid(file_name, [](int x, int y) { return rho[x][y]; });
    } else if (which_field == "pressure") {
        write_grid(file_name, [](int x, int y) { return pressure[x][y]; });
    } else if (which_field == "temperature") {
        write_grid(file_name, [](int x, int y) { return temperature[x][y]; });
    } else if (which_field == "eps") {
        write_grid(file_name, [](int x, int y) { return eps[x][y]; });
    } else if (which_field == "f") {
        // все 9 функций распределения: по строке на каждое k
        ofstream file = open_output(file_name);
        for (int x = 0; x < Nx; ++x) {
            for (int y = 0; y < Ny; ++y) {
                for (int k = 0; k < Nc; ++k) {
                    file << x << " " << y << " " << f[x][y][k] << '\n';
                }
            }
            file << '\n';
        }
    } else {
        cerr << "output_field: unknown field \"" << which_field << "\"" << endl;
    }
}

void dump_all_fields(int step_time) {
    output_field(step_time, "u");
    output_field(step_time, "v");
    output_field(step_time, "rho");
    output_field(step_time, "temperature");
}

void output_integral_params(int step) {
    cout << "step = " << step << endl;
    cout << "total_velocity = " << total_velocity << endl;
    cout << "total_temperature = " << total_temperature << endl;
    cout << "total_pressure = " << total_pressure << endl;
    cout << "total_density = " << total_density << endl;
    cout << "Nu_averaged_left = " << Nu_averaged_left << endl;
    cout << "eps_x = " << eps_x_current << endl;
    cout << "eps_y = " << eps_y_current << endl;
    cout << "eps_T = " << eps_T_current << endl;
    cout << endl << endl;
}

// Расписание вывода: до 50000 -- каждые 1000 шагов, до 100000 -- каждые 10000,
// дальше -- каждые 50000.
// (В исходном коде было ещё условие "step > 1000000 && step % 100000 == 0",
//  но оно уже входило в "step > 100000 && step % 50000 == 0" и ничего не добавляло.)
bool is_output_step(int step_time) {
    return (step_time <= 50000 && step_time % 1000 == 0) ||
           (step_time > 50000 && step_time <= 100000 && step_time % 10000 == 0) ||
           (step_time > 100000 && step_time % 50000 == 0);
}

void output_fields(int step_time) {
    if (!is_output_step(step_time)) {
        return;
    }

    integral_params();
    compute_nusselt();
    output_integral_params(step_time);

    output_field(step_time, "u");
    output_field(step_time, "v");
    output_field(step_time, "temperature");

    append_to_file("total_velocity", step_time, total_velocity);
    append_to_file("Nu_averaged_left", step_time, Nu_averaged_left);
    append_to_file("eps_x", step_time, eps_x_current);
    append_to_file("eps_y", step_time, eps_y_current);
    append_to_file("eps_T_current", step_time, eps_T_current);

    if (write_vtk) {
        output_field_vtk_evolution(step_time);
    }
}
