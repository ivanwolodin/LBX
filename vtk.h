#pragma once

// ================================================================
// Запись результата LBM в VTK ImageData (.vti)
//
// Создаёт:
//     res/result_100.vti
//     res/results.pvd
//
// В ParaView открывать:
//     res/results.pvd
//
// Поля:
//     velocity_x, velocity_y, velocity_magnitude, rho, pressure, temperature
//     stream_function -- служебное поле для изолиний линий тока
//                        (ParaView: фильтр Contour -> stream_function;
//                        u = dPsi/dy, v = -dPsi/dx). Изолинии температуры
//                        строятся тем же фильтром поверх поля temperature.
// ================================================================

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "fields.h"

void output_field_vtk_evolution(int step_time, double dx = 1.0, double dy = 1.0, double dt_output = 1.0) {
    using std::string;
    using std::uint64_t;
    using std::vector;

    const string file_name = output_dir + "result_" + std::to_string(step_time) + ".vti";
    std::ofstream file(file_name, std::ios::binary);
    if (!file.is_open()) {
        std::cerr << "Cannot open file: " << file_name << std::endl;
        return;
    }

    // VTK хранит данные последовательно: id = y * Nx + x
    const uint64_t n_points = static_cast<uint64_t>(Nx) * static_cast<uint64_t>(Ny);
    auto id_of = [](int x, int y) { return static_cast<uint64_t>(y) * Nx + x; };

    vector<double> velocity_x(n_points), velocity_y(n_points), velocity_magnitude(n_points);
    vector<double> rho_v(n_points), pressure_v(n_points), temperature_v(n_points);
    vector<double> stream_function(n_points);

    for (int y = 0; y < Ny; ++y) {
        for (int x = 0; x < Nx; ++x) {
            const uint64_t id = id_of(x, y);
            const double ux = u[x][y][0];
            const double uy = u[x][y][1];

            velocity_x[id] = ux;
            velocity_y[id] = uy;
            velocity_magnitude[id] = std::sqrt(ux * ux + uy * uy);
            rho_v[id] = rho[x][y];
            pressure_v[id] = pressure[x][y];
            temperature_v[id] = temperature[x][y];
        }
    }

    // Функция тока: u = dPsi/dy, v = -dPsi/dx. Интегрируем u по y (трапеции) при psi = 0
    // на нижней границе (y = 0). Корректно для непроницаемой нижней стенки (каверна, канал);
    // для другой геометрии интегрирование и граничное условие нужно поменять.
    for (int x = 0; x < Nx; ++x) {
        stream_function[id_of(x, 0)] = 0.0;
        for (int y = 1; y < Ny; ++y) {
            stream_function[id_of(x, y)] =
                stream_function[id_of(x, y - 1)] + 0.5 * (u[x][y][0] + u[x][y - 1][0]) * dy;
        }
    }

    // Каждый блок в AppendedData: uint64_t размер_в_байтах + бинарные данные
    const std::pair<const char*, const vector<double>*> arrays[] = {
        {"velocity_x", &velocity_x},
        {"velocity_y", &velocity_y},
        {"velocity_magnitude", &velocity_magnitude},
        {"rho", &rho_v},
        {"pressure", &pressure_v},
        {"temperature", &temperature_v},
        {"stream_function", &stream_function},
    };

    // ---- XML-заголовок ----
    file << "<?xml version=\"1.0\"?>\n";
    file << "<VTKFile type=\"ImageData\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n";
    file << "  <ImageData WholeExtent=\"0 " << Nx - 1 << " 0 " << Ny - 1 << " 0 0\" Origin=\"0 0 0\" Spacing=\""
         << std::setprecision(17) << dx << " " << dy << " 1\">\n";
    file << "    <Piece Extent=\"0 " << Nx - 1 << " 0 " << Ny - 1 << " 0 0\">\n";
    file << "      <PointData>\n";

    uint64_t offset = 0;
    for (const auto& [name, data] : arrays) {
        file << "        <DataArray type=\"Float64\" Name=\"" << name
             << "\" format=\"appended\" offset=\"" << offset << "\"/>\n";
        offset += sizeof(uint64_t) + data->size() * sizeof(double);
    }

    file << "      </PointData>\n";
    file << "      <CellData/>\n";
    file << "    </Piece>\n";
    file << "  </ImageData>\n";

    // ---- бинарные данные ----
    file << "  <AppendedData encoding=\"raw\">\n";
    file << "_";
    for (const auto& entry : arrays) {
        const vector<double>& data = *entry.second;
        const uint64_t bytes = data.size() * sizeof(double);
        file.write(reinterpret_cast<const char*>(&bytes), sizeof(uint64_t));
        file.write(reinterpret_cast<const char*>(data.data()), bytes);
    }
    file << "\n";
    file << "  </AppendedData>\n";
    file << "</VTKFile>\n";
    file.close();

    // ---- PVD: файл временной последовательности ----
    const string pvd_file = output_dir + "results.pvd";
    const string current_file = "result_" + std::to_string(step_time) + ".vti";

    // читаем существующие записи, пропуская запись текущего шага
    vector<string> datasets;
    std::ifstream old_pvd(pvd_file);
    if (old_pvd.is_open()) {
        string line;
        while (std::getline(old_pvd, line)) {
            if (line.find("<DataSet") != string::npos &&
                line.find("file=\"" + current_file + "\"") == string::npos) {
                datasets.push_back(line);
            }
        }
    }

    std::stringstream dataset;
    dataset << "    <DataSet timestep=\"" << std::setprecision(17) << step_time * dt_output
            << "\" group=\"\" part=\"0\" file=\"" << current_file << "\"/>";
    datasets.push_back(dataset.str());

    std::sort(datasets.begin(), datasets.end());

    std::ofstream pvd(pvd_file);
    if (!pvd.is_open()) {
        std::cerr << "Cannot open " << pvd_file << std::endl;
        return;
    }

    pvd << "<?xml version=\"1.0\"?>\n";
    pvd << "<VTKFile type=\"Collection\" version=\"1.0\" byte_order=\"LittleEndian\">\n";
    pvd << "  <Collection>\n";
    for (const string& line : datasets) {
        pvd << line << "\n";
    }
    pvd << "  </Collection>\n";
    pvd << "</VTKFile>\n";

    std::cout << "[VTK] saved: " << file_name << std::endl;
}
