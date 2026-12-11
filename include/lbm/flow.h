#pragma once
// ============================================================================
//  flow.h — ВСЕ ДАННЫЕ РАСЧЁТА в одной структуре Flow
//
//  ЗОНА: [ЯДРО + ВАШИ ДАННЫЕ]. Это самый важный файл для понимания пакета.
//        Здесь описано, ЧТО хранится. Если вашей физике нужна новая величина
//        (температура, пористость, концентрация) — вы добавите её сюда или
//        в свой модуль в виде поля Field<double> (см. ниже).
//
//  КАК ЧИТАТЬ КОД БЕЗ ЗНАНИЯ C++ (полная шпаргалка — docs/CPP_MINIMUM.md)
//    • struct Имя { ... };   — "набор данных под одним именем", как запись в таблице.
//    • flow.ux(i, j)         — значение скорости ux в узле (i, j); точка = "взять поле".
//    • int / double          — целое число / вещественное (с плавающей точкой).
//    • std::vector<double>   — массив вещественных чисел переменной длины.
//    • Flow& fl              — "передать сам объект flow, а не его копию":
//                              функция меняет ваш настоящий расчёт.
//    • const                 — "только читать, не менять".
//    • индексы начинаются с 0: узлы i = 0 ... Nx-1.
//
//  КАРТА ДАННЫХ (что лежит в Flow):
//
//     flow.lat        решётка (D2Q9/D3Q19): направления c, веса w
//     flow.Nx,Ny,Nz   размеры сетки (для 2D Nz = 1)
//     flow.periodic   замкнута ли область по x, y, z (true = периодичность)
//
//     flow.f          ФУНКЦИИ РАСПРЕДЕЛЕНИЯ ("популяции"): по Q чисел в каждом узле.
//                     Это главное состояние метода. Всё остальное можно из него вычислить.
//     flow.rho        плотность          ┐
//     flow.ux,uy,uz   скорость           ├ "макроскопические поля", получаются из f
//                                        ┘ функцией update_macroscopic()
//     flow.Fx,Fy,Fz   объёмная сила на единицу объёма (по умолчанию 0)
//     flow.type       тип узла: FLUID (жидкость) или SOLID (твёрдое тело)
//     flow.collision  оператор столкновений (SRT или MRT) и время релаксации tau
//
//  Единицы измерения: ВСЕ величины — в "единицах решётки" (шаг сетки = 1,
//  шаг по времени = 1, плотность ~ 1). Пересчёт в физические единицы — в
//  docs/GUIDE.md, раздел «Единицы измерения».
// ============================================================================
#include <stdexcept>
#include <vector>

#include "collision.h"
#include "lattice.h"

namespace lbm {

// ---- Field: скалярное поле на сетке --------------------------------------------
// Это обычный трёхмерный массив с индексами (x, y, z). Для 2D-задач третий
// индекс не пишется:      flow.rho(i, j) = 1.0;      flow.ux(i, j, k) = 0.1;
// Внутри хранится одним длинным списком a[ ] (узел с номером n = x + Nx*(y + Ny*z)).
//
// >>> РАСШИРЕНИЕ (своя величина на сетке): объявите Field<double> T(Nx, Ny, Nz, 0.0);
// >>> и обращайтесь T(i, j). Для 3D запишите T(i, j, k).
template <class T>
struct Field {
    int Nx = 0, Ny = 0, Nz = 0;
    std::vector<T> a;

    Field() {}
    Field(int nx, int ny, int nz, T value = T()) : Nx(nx), Ny(ny), Nz(nz), a((size_t)nx * ny * nz, value) {}

    T& operator()(int x, int y, int z = 0) { return a[x + (size_t)Nx * (y + (size_t)Ny * z)]; }
    const T& operator()(int x, int y, int z = 0) const { return a[x + (size_t)Nx * (y + (size_t)Ny * z)]; }
};

// ---- Тип узла ------------------------------------------------------------------
// FLUID — обычная жидкость. SOLID — твёрдое тело: жидкость на него "налетает" и
// отражается (bounce-back), внутри твёрдого узла ничего не считается.
// Так задаются стенки, препятствия, зёрна пористой среды:  flow.type(i, j) = SOLID;
//
// >>> РАСШИРЕНИЕ (свободная граница и др.): добавляйте новые типы сюда,
// >>> например  GAS = 2, INTERFACE = 3. Значения — целые числа.
enum NodeType : unsigned char { FLUID = 0, SOLID = 1 };

// ---- Flow: всё состояние расчёта ------------------------------------------------
struct Flow {
    Lattice lat;                 // решётка скоростей (D2Q9, D3Q19, ...)
    int Nx, Ny, Nz;              // размеры сетки
    int N;                       // число узлов = Nx*Ny*Nz
    bool periodic[3] = {false, false, false};   // периодичность по x, y, z.
                                                // Пример: flow.periodic[0] = true;  // по x замкнуто

    // Функции распределения ("популяции"). Хранятся одним массивом:
    //     f[n*Q + q]  — q-я популяция в узле n,   n = x + Nx*(y + Ny*z)
    // f_tmp — запасной массив для стадии переноса (пользователю не нужен).
    std::vector<double> f, f_tmp;

    // Макроскопические поля: считаются из f функцией update_macroscopic().
    // Перед стартом их задаёте вы (начальные условия), затем init_equilibrium().
    Field<double> rho, ux, uy, uz;

    // Объёмная сила на единицу объёма (тяжесть, плавучесть, сопротивление пористой
    // среды...). По умолчанию 0. Заполняется пользователем: flow.Fx(i, j) = g;
    Field<double> Fx, Fy, Fz;

    // Тип каждого узла: FLUID или SOLID.
    Field<unsigned char> type;

    Collision collision;         // SRT или MRT (выбирается через set_srt / set_mrt)

    // Конструктор: создаёт расчёт на решётке L с сеткой nx × ny (× nz для 3D).
    // Пример:  Flow flow(D2Q9(), 100, 100);      Flow flow(D3Q19(), 64, 64, 64);
    Flow(const Lattice& L, int nx, int ny, int nz = 1)
        : lat(L), Nx(nx), Ny(ny), Nz(nz), N(nx * ny * nz),
          f((size_t)N * L.Q, 0.0), f_tmp((size_t)N * L.Q, 0.0),
          rho(nx, ny, nz, 1.0), ux(nx, ny, nz, 0.0), uy(nx, ny, nz, 0.0), uz(nx, ny, nz, 0.0),
          Fx(nx, ny, nz, 0.0), Fy(nx, ny, nz, 0.0), Fz(nx, ny, nz, 0.0),
          type(nx, ny, nz, FLUID), collision(make_srt(1.0)) {
        if (L.D == 2 && nz != 1) throw std::invalid_argument("Flow: для 2D-решётки Nz должно быть равно 1");
    }

    // Номер узла по координатам. Нужен модулям, которые работают с массивом f напрямую.
    int id(int x, int y, int z = 0) const { return x + Nx * (y + Ny * z); }
};

// ---- Выбор оператора столкновений и вязкости -----------------------------------
//   set_srt(flow, tau);                 — простой BGK
//   set_mrt(flow, tau);                 — многорелаксационный (устойчивее при малой вязкости)
//   set_srt(flow, tau_from_nu(flow, nu))— если вы знаете вязкость nu (в единицах решётки)
//   viscosity(flow)                     — текущая вязкость nu = cs2 (tau − 1/2)
// !!! ВАЖНО: должно быть tau > 0.5. При tau близком к 0.5 расчёт теряет устойчивость.
inline void set_srt(Flow& fl, double tau) { fl.collision = make_srt(tau); }
inline void set_mrt(Flow& fl, double tau, const std::vector<double>& rates = {}) {
    fl.collision = make_mrt(fl.lat, tau, rates);
}
inline double tau_from_nu(const Flow& fl, double nu) { return nu / fl.lat.cs2 + 0.5; }
inline double viscosity(const Flow& fl) { return fl.lat.cs2 * (fl.collision.tau - 0.5); }

}  // namespace lbm
