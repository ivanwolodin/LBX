#pragma once
// ============================================================================
//  boundary.h — ГРАНИЧНЫЕ УСЛОВИЯ на гранях расчётной области
//
//  ЗОНА: [РАСШИРЯЙТЕ]. Здесь чаще всего придётся что-то добавлять:
//        каждое граничное условие — короткая независимая функция.
//
//  ЧТО ТАКОЕ ГРАНИЧНОЕ УСЛОВИЕ В LBM (физический смысл)
//  После стадии переноса в узле на границе области НЕ ХВАТАЕТ части популяций:
//  те, что должны были прилететь из-за границы (из несуществующего соседа).
//  Это "неизвестные" популяции. Граничное условие — формула, которая их задаёт
//  так, чтобы на границе выполнялось нужное физическое условие
//  (прилипание, заданная скорость, ...).
//
//  Пример (нижняя стенка, D2Q9). Вверх (q = 2, 5, 6) популяции "прилетели бы" из-под
//  стенки — их нет. Условие прилипания (bounce-back) говорит: отразить популяции,
//  летевшие вниз:   f2 = f4,  f5 = f7,  f6 = f8.
//
//  Какие популяции неизвестны? Те направления c_q, у которых c_q · n < 0, где n —
//  ВНЕШНЯЯ нормаль грани. (Они направлены "внутрь" области.)
//
//  КАК ПОЛЬЗОВАТЬСЯ
//    Звать ПОСЛЕ stream(flow) и ДО update_macroscopic(flow):
//        bounce_back(flow, Face::XMin);                  // неподвижная стенка слева
//        zou_he_velocity(flow, Face::YMax, 0.1, 0.0);    // крышка со скоростью 0.1
//    Грани:  Face::XMin, XMax, YMin, YMax, ZMin, ZMax
//            (Min — грань с индексом 0, Max — с индексом N−1; y направлена вверх)
//
//  Периодические границы и твёрдые препятствия внутри области граничных условий НЕ
//  требуют: для них достаточно flow.periodic[...] = true или flow.type(i,j) = SOLID.
//
//  Угловые узлы: на них действуют условия всех сходящихся граней в порядке вызова.
//  Для кавернового типа задач это на решение влияет слабо.
// ============================================================================
#include <stdexcept>
#include <vector>

#include "flow.h"

namespace lbm {

enum class Face { XMin, XMax, YMin, YMax, ZMin, ZMax };

inline int face_axis(Face f) { return (int)f / 2; }                  // 0, 1, 2 = x, y, z
inline int face_sign(Face f) { return ((int)f % 2) ? +1 : -1; }      // знак внешней нормали

// Номера всех узлов грани (служебная функция).
inline std::vector<int> face_nodes(const Flow& fl, Face face) {
    const int a = face_axis(face);
    int lo[3] = {0, 0, 0}, hi[3] = {fl.Nx - 1, fl.Ny - 1, fl.Nz - 1};
    const int p = (face_sign(face) > 0) ? hi[a] : 0;
    lo[a] = hi[a] = p;
    std::vector<int> nodes;
    for (int z = lo[2]; z <= hi[2]; z++)
        for (int y = lo[1]; y <= hi[1]; y++)
            for (int x = lo[0]; x <= hi[0]; x++) nodes.push_back(fl.id(x, y, z));
    return nodes;
}

// ---- Неподвижная стенка (прилипание, no-slip) -----------------------------------
// Неизвестная популяция = противоположная ей:  f_q = f_opp(q).
// Работает для любой решётки, в 2D и в 3D. Это ЭТАЛОННЫЙ ПРИМЕР граничного условия:
// скопируйте и меняйте формулу в строке «f[q] = ...», чтобы получить своё условие.
inline void bounce_back(Flow& fl, Face face) {
    const Lattice& L = fl.lat;
    const int a = face_axis(face), s = face_sign(face), Q = L.Q;
    for (int n : face_nodes(fl, face)) {                 // для каждого узла n на грани
        double* f = &fl.f[(size_t)n * Q];                // f[q] — популяции этого узла
        for (int q = 0; q < Q; q++)
            if (L.c[q][a] * s < 0) f[q] = f[L.opp[q]];   // q неизвестна -> берём противоположную
    }
}

// ---- ШАБЛОН СВОЕГО ГРАНИЧНОГО УСЛОВИЯ (скопируйте, переименуйте, измените формулу) ---------
// >>> РАСШИРЕНИЕ (новое граничное условие): раскомментируйте шаблон и впишите формулу.
//
// inline void my_boundary(Flow& fl, Face face /*, ваши параметры: скорость, плотность... */) {
//     const Lattice& L = fl.lat;
//     const int a = face_axis(face), s = face_sign(face), Q = L.Q;
//     for (int n : face_nodes(fl, face)) {
//         double* f = &fl.f[(size_t)n * Q];
//         for (int q = 0; q < Q; q++)
//             if (L.c[q][a] * s < 0) {
//                 f[q] = ...;          // <-- ваша формула для неизвестной популяции q
//             }                        //     доступно: f[L.opp[q]], L.w[q], L.c[q][0..2],
//     }                                //     fl.rho.a[n], fl.ux.a[n], ... (значения с прошлого шага)
// }
//
// После написания функции проверьте её на задаче с известным ответом (см. tests/).

// ---- Движущаяся стенка: bounce-back с поправкой на импульс стенки --------------------------
//     f_q = f_opp(q) + 2 w_q rho (c_q · u_стенки) / cs²
// Скорость стенки (ux, uy, uz) в единицах решётки (желательно < 0.1).
// Работает для ЛЮБОЙ решётки (2D и 3D). На тесте каверны (Ghia, Re = 100) точнее
// и лучше сохраняет массу, чем zou_he_velocity.
inline void moving_wall(Flow& fl, Face face, double ux, double uy, double uz = 0.0) {
    const Lattice& L = fl.lat;
    const int a = face_axis(face), s = face_sign(face), Q = L.Q;
    for (int n : face_nodes(fl, face)) {
        double* f = &fl.f[(size_t)n * Q];
        const double rho = fl.rho.a[n];
        for (int q = 0; q < Q; q++)
            if (L.c[q][a] * s < 0) {
                const double cu = L.c[q][0] * ux + L.c[q][1] * uy + L.c[q][2] * uz;
                f[q] = f[L.opp[q]] + 2.0 * L.w[q] * rho * cu / L.cs2;
            }
    }
}

// ---- Условие Zou–He: стенка (или вход) с заданной скоростью (ux, uy) ---------------------------
// Это условие стояло на крышке в исходной программе (Krüger et al., с. 180). Здесь
// оно записано для ЛЮБОЙ из четырёх граней. Только D2Q9.
// Физика: плотность на стенке определяется из известных популяций, а три неизвестные
// популяции находятся из условий "импульс узла = rho*u_стенки".
// Угловые узлы грани пропускаются (на них действуют условия соседних граней).
// Для сложного кода ниже достаточно знать, ЧТО он делает; разбираться в нём не нужно.
inline void zou_he_velocity(Flow& fl, Face face, double ux, double uy) {
    const Lattice& L = fl.lat;
    if (L.name != "D2Q9") throw std::runtime_error("zou_he_velocity: только D2Q9 (для 3D используйте moving_wall)");
    const int a = face_axis(face), s = face_sign(face);
    if (a > 1) throw std::invalid_argument("zou_he_velocity: грань должна быть XMin/XMax/YMin/YMax");
    const int t = 1 - a;                                  // касательная ось

    int vn[3] = {0, 0, 0}, vt[3] = {0, 0, 0};
    vn[a] = s;                                            // внешняя нормаль
    vt[t] = 1;                                            // касательное направление
    // dir(kn, kt): направление kn*нормаль + kt*касательная
    auto dir = [&](int kn, int kt) { return L.index(kn * vn[0] + kt * vt[0], kn * vn[1] + kt * vt[1]); };

    const int q0 = dir(0, 0), qtp = dir(0, +1), qtm = dir(0, -1);          // вдоль стенки (известны)
    const int qo = dir(+1, 0), qotp = dir(+1, +1), qotm = dir(+1, -1);     // уходят к стенке (известны)
    const int qi = dir(-1, 0), qitp = dir(-1, +1), qitm = dir(-1, -1);     // приходят от стенки (неизвестны)

    const double un = ux * vn[0] + uy * vn[1];            // нормальная к стенке (наружу) компонента
    const double ut = ux * vt[0] + uy * vt[1];            // касательная компонента

    const int len = (t == 0) ? fl.Nx : fl.Ny;
    for (int k = 1; k < len - 1; k++) {
        const int x = (a == 0) ? (s > 0 ? fl.Nx - 1 : 0) : k;
        const int y = (a == 1) ? (s > 0 ? fl.Ny - 1 : 0) : k;
        double* f = &fl.f[(size_t)fl.id(x, y) * L.Q];

        const double rho = (f[q0] + f[qtp] + f[qtm] + 2.0 * (f[qo] + f[qotp] + f[qotm])) / (1.0 + un);
        const double shear = 0.5 * (f[qtp] - f[qtm]);     // поперечная поправка

        f[qi] = f[qo] - (2.0 / 3.0) * rho * un;
        f[qitp] = f[qotm] - shear + 0.5 * rho * ut - rho * un / 6.0;
        f[qitm] = f[qotp] + shear - 0.5 * rho * ut - rho * un / 6.0;
    }
}

}  // namespace lbm
