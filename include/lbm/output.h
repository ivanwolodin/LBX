#pragma once
// ============================================================================
//  output.h — ЗАПИСЬ РЕЗУЛЬТАТОВ
//
//  ЗОНА: [РАСШИРЯЙТЕ при необходимости] Нужен другой формат или другая величина —
//        скопируйте write_txt и поменяйте строку с out << ...
//
//  Что есть:
//    write_txt(поле, "файл")      — текст "x y значение", пустая строка между слоями x.
//                                   Тот же формат, что был в исходной программе
//                                   (удобно для gnuplot: splot / pm3d).
//    write_vtk(flow, "файл")      — файл для ParaView (2D и 3D): плотность, скорость,
//                                   тип узла + любые дополнительные поля.
//    stream_function(flow)        — функция тока ψ (только 2D). Считается ТОЛЬКО когда
//                                   вы её вызываете (раньше считалась на каждом шаге).
//
//  Папка для файла создаётся автоматически ("res/u_1000.txt" создаст папку res).
//  Не пишите вывод на каждом шаге: файлов будет слишком много. Типично — раз в
//  1000 шагов (if (step % 1000 == 0) ...).
//
//  Примеры:
//      write_txt(flow.ux, "res/u_" + std::to_string(step) + ".txt");
//      write_txt(flow.ux, "res/u_slice.txt", k);                 // 3D: срез z = k
//      write_vtk(flow, "res/flow_1000.vtk");
//      write_vtk(flow, "res/flow_1000.vtk", {{"T", &T}});        // + своё поле T
// ============================================================================
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "flow.h"

namespace lbm {

// >>> РАСШИРЕНИЕ (новый формат или новая величина вывода): скопируйте write_txt
// >>> или write_vtk и измените строки с out << ...

// Создаёт каталог для файла, если его ещё нет (служебная функция).
inline void prepare_file(const std::string& file) {
    std::filesystem::path p(file);
    if (p.has_parent_path()) std::filesystem::create_directories(p.parent_path());
}

// Записывает срез поля плоскостью z = const (для 2D — поле целиком).
// Одна строка файла:  x  y  значение.
template <class T>
void write_txt(const Field<T>& fld, const std::string& file, int z = 0) {
    prepare_file(file);
    std::ofstream out(file);                    // открыть файл на запись
    if (!out) throw std::runtime_error("write_txt: не удалось открыть файл " + file);
    out << std::setprecision(8);                // 8 значащих цифр
    for (int x = 0; x < fld.Nx; x++) {
        for (int y = 0; y < fld.Ny; y++) out << x << ' ' << y << ' ' << +fld(x, y, z) << '\n';
        out << '\n';                            // пустая строка после каждого x (формат gnuplot)
    }
}

// Файл для ParaView. Дополнительные скалярные поля (например температуру) передаются так:
//     write_vtk(flow, "res/out.vtk", {{"T", &T}});     // имя в ParaView и адрес поля
inline void write_vtk(const Flow& fl, const std::string& file,
                      const std::vector<std::pair<std::string, const Field<double>*>>& extra = {}) {
    prepare_file(file);
    std::ofstream out(file);
    if (!out) throw std::runtime_error("write_vtk: не удалось открыть файл " + file);
    out << std::setprecision(8);
    out << "# vtk DataFile Version 3.0\nLBM_Flow\nASCII\nDATASET STRUCTURED_POINTS\n";
    out << "DIMENSIONS " << fl.Nx << ' ' << fl.Ny << ' ' << fl.Nz << "\nORIGIN 0 0 0\nSPACING 1 1 1\n";
    out << "POINT_DATA " << fl.N << '\n';

    auto scalar = [&](const std::string& name, const std::vector<double>& a) {
        out << "SCALARS " << name << " double 1\nLOOKUP_TABLE default\n";
        for (double v : a) out << v << '\n';
    };
    scalar("rho", fl.rho.a);
    for (const auto& e : extra) scalar(e.first, e.second->a);

    out << "VECTORS velocity double\n";
    for (int n = 0; n < fl.N; n++) out << fl.ux.a[n] << ' ' << fl.uy.a[n] << ' ' << fl.uz.a[n] << '\n';

    out << "SCALARS node_type int 1\nLOOKUP_TABLE default\n";
    for (int n = 0; n < fl.N; n++) out << (int)fl.type.a[n] << '\n';
}

// Функция тока psi (только 2D): линии psi = const — линии тока. Формулы те же, что в
// исходной программе: интегрирование v вдоль x по нижней границе, затем u вдоль y.
inline Field<double> stream_function(const Flow& fl) {
    Field<double> psi(fl.Nx, fl.Ny, 1, 0.0);
    for (int x = 1; x < fl.Nx; x++) psi(x, 0) = psi(x - 1, 0) - 0.5 * (fl.uy(x - 1, 0) + fl.uy(x, 0));
    for (int x = 0; x < fl.Nx; x++)
        for (int y = 1; y < fl.Ny; y++) psi(x, y) = psi(x, y - 1) + 0.5 * (fl.ux(x, y - 1) + fl.ux(x, y));
    return psi;
}

}  // namespace lbm
