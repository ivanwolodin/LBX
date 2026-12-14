#pragma once

#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <sstream>
#include <algorithm>

using namespace std;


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
//     velocity_x
//     velocity_y
//     velocity_magnitude
//     rho
//     pressure
//     temperature
//     stream_function   -- служебное поле, само по себе не нужно
//                          для просмотра, но требуется, чтобы
//                          строить изолинии линий тока фильтром
//                          Contour в ParaView (u = dPsi/dy,
//                          v = -dPsi/dx). Изолинии температуры
//                          строятся тем же фильтром Contour,
//                          но поверх поля temperature.
// ================================================================

void output_field_vtk_evolution(
    int step_time,
    double dx = 1.0,
    double dy = 1.0,
    double dt = 1.0)
{
    // ============================================================
    // Создаём директорию
    // ============================================================

    // filesystem::create_directories("res");


    // ============================================================
    // Имя файла
    // ============================================================

    string fileName =
        "res/result_" +
        to_string(step_time) +
        ".vti";


    ofstream file(
        fileName,
        ios::binary
    );


    if (!file.is_open())
    {
        cerr << "Cannot open file: "
             << fileName
             << endl;

        return;
    }


    // ============================================================
    // Количество точек
    // ============================================================

    const uint64_t N =
        static_cast<uint64_t>(Nx) *
        static_cast<uint64_t>(Ny);


    // ============================================================
    // Подготавливаем массивы
    //
    // VTK хранит данные последовательно:
    //
    // id = y * Nx + x
    // ============================================================

    vector<double> velocity_x_v(N);

    vector<double> velocity_y_v(N);

    vector<double> velocity_magnitude_v(N);

    vector<double> rho_v(N);

    vector<double> pressure_v(N);

    vector<double> temperature_v(N);


    // ============================================================
    // Заполняем массивы
    // ============================================================

    for (int y = 0; y < Ny; y++)
    {
        for (int x = 0; x < Nx; x++)
        {
            uint64_t id =
                static_cast<uint64_t>(y) *
                Nx +
                x;


            // ----------------------------------------------------
            // Velocity
            // ----------------------------------------------------

            double ux =
                u[x][y][0];

            double uy =
                u[x][y][1];


            double velocity_magnitude =
                sqrt(
                    ux * ux +
                    uy * uy
                );


            velocity_x_v[id] =
                ux;

            velocity_y_v[id] =
                uy;

            velocity_magnitude_v[id] =
                velocity_magnitude;


            // ----------------------------------------------------
            // Основные скалярные поля
            // ----------------------------------------------------

            rho_v[id] =
                rho[x][y];

            pressure_v[id] =
                pressure[x][y];

            temperature_v[id] =
                temperature[x][y];
        }
    }


    // ============================================================
    // STREAM FUNCTION (функция тока), psi
    //
    // Определение для 2D несжимаемого течения:
    //
    //     u =  dPsi/dy
    //     v = -dPsi/dx
    //
    // Получаем psi(x,y) интегрированием u по y (метод трапеций)
    // при условии psi = 0 на нижней границе (y = 0).
    //
    // Это условие корректно, если на y = 0 стоит непроницаемая
    // стенка (u = 0, no-slip) — как в каверне, канале и т.п.
    // Если у вас другая геометрия (периодичность по y,
    // вход/выход на y = 0), интегрирование и граничное условие
    // нужно будет поменять.
    //
    // Само поле stream_function на просмотр не выводится в
    // списке "физических" полей выше — оно нужно только как
    // подложка для изолиний линий тока (ParaView: фильтр
    // Contour -> stream_function).
    // ============================================================

    vector<double> stream_function_v(N);

    for (int x = 0; x < Nx; x++)
    {
        uint64_t id0 =
            static_cast<uint64_t>(0) *
            Nx +
            x;

        stream_function_v[id0] =
            0.0;

        for (int y = 1; y < Ny; y++)
        {
            uint64_t id =
                static_cast<uint64_t>(y) *
                Nx +
                x;

            uint64_t id_prev =
                static_cast<uint64_t>(y - 1) *
                Nx +
                x;

            double u_curr =
                u[x][y][0];

            double u_prev =
                u[x][y - 1][0];

            stream_function_v[id] =
                stream_function_v[id_prev] +
                0.5 * (u_curr + u_prev) * dy;
        }
    }


    // ============================================================
    // Для VTK нужно знать offset каждого массива
    //
    // Каждый блок имеет:
    //
    // uint64_t размер_в_байтах
    // бинарные данные
    // ============================================================

    vector<uint64_t> offsets;

    uint64_t current_offset = 0;


    // velocity x
    offsets.push_back(current_offset);

    current_offset +=
        sizeof(uint64_t) +
        velocity_x_v.size() * sizeof(double);


    // velocity y
    offsets.push_back(current_offset);

    current_offset +=
        sizeof(uint64_t) +
        velocity_y_v.size() * sizeof(double);


    // velocity magnitude
    offsets.push_back(current_offset);

    current_offset +=
        sizeof(uint64_t) +
        velocity_magnitude_v.size() * sizeof(double);


    // rho
    offsets.push_back(current_offset);

    current_offset +=
        sizeof(uint64_t) +
        rho_v.size() * sizeof(double);


    // pressure
    offsets.push_back(current_offset);

    current_offset +=
        sizeof(uint64_t) +
        pressure_v.size() * sizeof(double);


    // temperature
    offsets.push_back(current_offset);

    current_offset +=
        sizeof(uint64_t) +
        temperature_v.size() * sizeof(double);


    // stream function
    offsets.push_back(current_offset);


    // ============================================================
    // VTK XML HEADER
    // ============================================================

    file << "<?xml version=\"1.0\"?>\n";

    file << "<VTKFile "
         << "type=\"ImageData\" "
         << "version=\"1.0\" "
         << "byte_order=\"LittleEndian\" "
         << "header_type=\"UInt64\">\n";


    // ============================================================
    // IMAGE DATA
    // ============================================================

    file << "  <ImageData "
         << "WholeExtent=\"0 "
         << Nx - 1
         << " 0 "
         << Ny - 1
         << " 0 0\" "
         << "Origin=\"0 0 0\" "
         << "Spacing=\""
         << setprecision(17)
         << dx << " "
         << dy << " "
         << "1\">\n";


    // ============================================================
    // PIECE
    // ============================================================

    file << "    <Piece "
         << "Extent=\"0 "
         << Nx - 1
         << " 0 "
         << Ny - 1
         << " 0 0\">\n";


    // ============================================================
    // POINT DATA
    // ============================================================

    file << "      <PointData>\n";


    // ------------------------------------------------------------
    // velocity x
    // ------------------------------------------------------------

    file << "        <DataArray "
         << "type=\"Float64\" "
         << "Name=\"velocity_x\" "
         << "format=\"appended\" "
         << "offset=\""
         << offsets[0]
         << "\"/>\n";


    // ------------------------------------------------------------
    // velocity y
    // ------------------------------------------------------------

    file << "        <DataArray "
         << "type=\"Float64\" "
         << "Name=\"velocity_y\" "
         << "format=\"appended\" "
         << "offset=\""
         << offsets[1]
         << "\"/>\n";


    // ------------------------------------------------------------
    // velocity magnitude
    // ------------------------------------------------------------

    file << "        <DataArray "
         << "type=\"Float64\" "
         << "Name=\"velocity_magnitude\" "
         << "format=\"appended\" "
         << "offset=\""
         << offsets[2]
         << "\"/>\n";


    // ------------------------------------------------------------
    // rho
    // ------------------------------------------------------------

    file << "        <DataArray "
         << "type=\"Float64\" "
         << "Name=\"rho\" "
         << "format=\"appended\" "
         << "offset=\""
         << offsets[3]
         << "\"/>\n";


    // ------------------------------------------------------------
    // pressure
    // ------------------------------------------------------------

    file << "        <DataArray "
         << "type=\"Float64\" "
         << "Name=\"pressure\" "
         << "format=\"appended\" "
         << "offset=\""
         << offsets[4]
         << "\"/>\n";


    // ------------------------------------------------------------
    // temperature
    // ------------------------------------------------------------

    file << "        <DataArray "
         << "type=\"Float64\" "
         << "Name=\"temperature\" "
         << "format=\"appended\" "
         << "offset=\""
         << offsets[5]
         << "\"/>\n";


    // ------------------------------------------------------------
    // stream function (только для изолиний линий тока в ParaView,
    // фильтр Contour; само по себе на просмотр не нужно)
    // ------------------------------------------------------------

    file << "        <DataArray "
         << "type=\"Float64\" "
         << "Name=\"stream_function\" "
         << "format=\"appended\" "
         << "offset=\""
         << offsets[6]
         << "\"/>\n";


    file << "      </PointData>\n";


    // ============================================================
    // CELL DATA
    // ============================================================

    file << "      <CellData/>\n";


    // ============================================================
    // CLOSE XML PART
    // ============================================================

    file << "    </Piece>\n";
    file << "  </ImageData>\n";


    // ============================================================
    // APPENDED BINARY DATA
    // ============================================================

    file << "  <AppendedData encoding=\"raw\">\n";

    file << "_";


    // ============================================================
    // Helper для записи массива
    // ============================================================

    auto write_data =
        [&](const vector<double>& data)
        {
            uint64_t bytes =
                data.size() *
                sizeof(double);


            file.write(
                reinterpret_cast<const char*>(&bytes),
                sizeof(uint64_t)
            );


            file.write(
                reinterpret_cast<const char*>(data.data()),
                bytes
            );
        };


    // ============================================================
    // Записываем данные
    // ============================================================

    write_data(velocity_x_v);

    write_data(velocity_y_v);

    write_data(velocity_magnitude_v);

    write_data(rho_v);

    write_data(pressure_v);

    write_data(temperature_v);

    write_data(stream_function_v);


    // ============================================================
    // END VTK
    // ============================================================

    file << "\n";
    file << "  </AppendedData>\n";
    file << "</VTKFile>\n";


    file.close();


    // ============================================================
    // PVD FILE
    //
    // Это файл временной последовательности.
    // ============================================================

    string pvdFile =
        "res/results.pvd";


    // ------------------------------------------------------------
    // Читаем существующий PVD
    // ------------------------------------------------------------

    vector<string> datasets;


    ifstream oldPvd(
        pvdFile
    );


    if (oldPvd.is_open())
    {
        string line;

        while (getline(oldPvd, line))
        {
            if (
                line.find("<DataSet") !=
                string::npos
            )
            {
                datasets.push_back(line);
            }
        }

        oldPvd.close();
    }


    // ------------------------------------------------------------
    // Имя текущего файла
    // ------------------------------------------------------------

    string currentFile =
        "result_" +
        to_string(step_time) +
        ".vti";


    // ------------------------------------------------------------
    // Удаляем старую запись этого timestep
    // ------------------------------------------------------------

    vector<string> newDatasets;


    for (const string& line : datasets)
    {
        if (
            line.find(
                "file=\"" +
                currentFile +
                "\""
            )
            ==
            string::npos
        )
        {
            newDatasets.push_back(line);
        }
    }


    // ------------------------------------------------------------
    // Добавляем новый timestep
    // ------------------------------------------------------------

    double physical_time =
        step_time * dt;


    stringstream dataset;

    dataset
        << "    <DataSet "
        << "timestep=\""
        << setprecision(17)
        << physical_time
        << "\" "
        << "group=\"\" "
        << "part=\"0\" "
        << "file=\""
        << currentFile
        << "\"/>";


    newDatasets.push_back(
        dataset.str()
    );


    // ------------------------------------------------------------
    // Сортируем по timestep
    // ------------------------------------------------------------

    sort(
        newDatasets.begin(),
        newDatasets.end()
    );


    // ------------------------------------------------------------
    // Записываем PVD
    // ------------------------------------------------------------

    ofstream pvd(
        pvdFile
    );


    if (!pvd.is_open())
    {
        cerr << "Cannot open "
             << pvdFile
             << endl;

        return;
    }


    pvd << "<?xml version=\"1.0\"?>\n";

    pvd << "<VTKFile "
         << "type=\"Collection\" "
         << "version=\"1.0\" "
         << "byte_order=\"LittleEndian\">\n";


    pvd << "  <Collection>\n";


    for (const string& line :
         newDatasets)
    {
        pvd << line << "\n";
    }


    pvd << "  </Collection>\n";

    pvd << "</VTKFile>\n";


    pvd.close();


    // ============================================================
    // Информация
    // ============================================================

    cout
        << "[VTK] saved: "
        << fileName
        << endl;
}

