#pragma once
// ============================================================================
//  solver.h — ЯДРО МЕТОДА: равновесие, столкновение, перенос, макроскопика
//
//  ЗОНА: [ЯДРО]. Разбираться в тексте функций НЕ обязательно: достаточно знать,
//        что делает каждая (описано перед функциями) и в каком порядке их звать.
//        Править — только для принципиально новой физики (помечено >>> РАСШИРЕНИЕ).
//
//  ОДИН ШАГ ПО ВРЕМЕНИ (его вы пишете сами в main):
//
//        collide(flow);               1. столкновение: f релаксирует к равновесию
//        stream(flow);                2. перенос: популяции перелетают в соседние узлы
//        bounce_back(flow, ...);      3. граничные условия (boundary.h)
//        (задать силы Fx,Fy,Fz для следующего шага — если они зависят от времени
//         или от полей)
//        update_macroscopic(flow);    4. из f вычисляются rho и u
//
//  !!! ВАЖНО (порядок): силы нужно задавать ПЕРЕД update_macroscopic. В схеме Guo
//  скорость определяется как u = (Σ c f + F/2)/ρ, и F должна совпадать с той,
//  что будет использована в следующем столкновении.
//
//  ЧТО НУЖНО СДЕЛАТЬ ОДИН РАЗ ПЕРЕД ЦИКЛОМ:
//        задать flow.rho, flow.ux, ... (начальные условия)
//        init_equilibrium(flow);      f = равновесие для этих rho, u
//        update_macroscopic(flow);
// ============================================================================
#include <vector>

#include "flow.h"

namespace lbm {

// ---- Равновесное распределение ---------------------------------------------------
// Формула (разложение Максвелла до u²):
//     f_q^eq = rho * w_q * ( 1 + (c_q·u)/cs² + (c_q·u)²/(2 cs⁴) − (u·u)/(2 cs²) )
// Параметры: L — решётка; rho, ux, uy, uz — плотность и скорость в узле;
// feq — массив длины Q, куда записывается результат.
//
// >>> РАСШИРЕНИЕ: для пористых сред (модель Guo–Zhao) в этой формуле меняются
// >>> слагаемые с u (появляется пористость ε). Для температуры равновесие другое:
// >>> g_q^eq = w_q * T * (1 + (c_q·u)/cs²) — его пишут в своём модуле, не здесь.
inline void equilibrium(const Lattice& L, double rho, double ux, double uy, double uz, double* feq) {
    const double inv_cs2 = 1.0 / L.cs2;
    const double u2 = ux * ux + uy * uy + uz * uz;               // |u|²
    for (int q = 0; q < L.Q; q++) {                               // цикл по направлениям
        const double cu = L.c[q][0] * ux + L.c[q][1] * uy + L.c[q][2] * uz;   // c_q · u
        feq[q] = rho * L.w[q] * (1.0 + inv_cs2 * cu + 0.5 * inv_cs2 * inv_cs2 * cu * cu - 0.5 * inv_cs2 * u2);
    }
}

// ---- Начальное состояние -----------------------------------------------------------
// Заполняет популяции равновесием по полям flow.rho, flow.ux, flow.uy, flow.uz.
// Вызывается ОДИН РАЗ после того, как вы задали начальные условия.
inline void init_equilibrium(Flow& fl) {
    const int Q = fl.lat.Q;
    for (int n = 0; n < fl.N; n++)                                // цикл по всем узлам
        equilibrium(fl.lat, fl.rho.a[n], fl.ux.a[n], fl.uy.a[n], fl.uz.a[n], &fl.f[(size_t)n * Q]);
}

// ---- Стадия 1: столкновение ----------------------------------------------------------
// Во всех жидких узлах: считает равновесие, добавляет вклад силы (если Fx,Fy,Fz ≠ 0)
// и вызывает relax() (SRT или MRT, в зависимости от set_srt / set_mrt).
// ЧТО ЧИТАЕТ:  flow.rho, flow.ux/uy/uz, flow.Fx/Fy/Fz, flow.type
// ЧТО МЕНЯЕТ:  flow.f
// Твёрдые узлы пропускаются. Узлы считаются независимо друг от друга.
//
// >>> РАСШИРЕНИЕ (внешние воздействия): всё, что действует как сила на единицу
// >>> объёма (тяжесть, плавучесть, сопротивление пористой среды), НЕ требует
// >>> правки этой функции: просто заполняйте flow.Fx/Fy/Fz перед шагом.
// >>> Источники массы/тепла и новые виды равновесия — правятся здесь или в
// >>> собственной копии этой функции в вашем модуле.
inline void collide(Flow& fl) {
    const Lattice& L = fl.lat;          // L — короткое имя для fl.lat (это не копия)
    const int Q = L.Q;
    std::vector<double> feq(Q), Fi(Q), work(Q);    // рабочие массивы из Q чисел

    for (int n = 0; n < fl.N; n++) {               // n — номер узла
        if (fl.type.a[n] == SOLID) continue;       // твёрдый узел: пропустить (continue = "к следующему n")

        const double rho = fl.rho.a[n];
        const double ux = fl.ux.a[n], uy = fl.uy.a[n], uz = fl.uz.a[n];
        equilibrium(L, rho, ux, uy, uz, feq.data());

        // Вклад объёмной силы F по схеме Guo (Guo, Zheng & Shi, 2002):
        //   Fi_q = w_q [ (c_q − u)/cs² + (c_q·u) c_q / cs⁴ ] · F
        const double Fx = fl.Fx.a[n], Fy = fl.Fy.a[n], Fz = fl.Fz.a[n];
        const bool has_force = (Fx != 0.0 || Fy != 0.0 || Fz != 0.0);
        if (has_force) {
            const double uF = ux * Fx + uy * Fy + uz * Fz;
            for (int q = 0; q < Q; q++) {
                const double cu = L.c[q][0] * ux + L.c[q][1] * uy + L.c[q][2] * uz;
                const double cF = L.c[q][0] * Fx + L.c[q][1] * Fy + L.c[q][2] * Fz;
                Fi[q] = L.w[q] * ((cF - uF) / L.cs2 + cu * cF / (L.cs2 * L.cs2));
            }
        }
        // &fl.f[n*Q] — адрес начала Q популяций узла n; relax() меняет их "на месте".
        relax(fl.collision, Q, &fl.f[(size_t)n * Q], feq.data(), has_force ? Fi.data() : nullptr, work.data());
    }
}

// ---- Стадия 2: перенос ------------------------------------------------------------------
// Каждая популяция q перелетает в соседний узел в направлении c_q. Реализовано как
// "забрать у соседа": популяция q в узле x берётся из узла x − c_q.
//
//   • Периодические направления (flow.periodic[...] = true) замыкаются сами.
//   • Если сосед — твёрдый узел (SOLID), происходит отражение (bounce-back
//     "посередине связи"): популяция возвращается из этого же узла с обратным
//     направлением. Так работают препятствия и пористые среды.
//   • Если сосед лежит ЗА границей области (и направление не периодическое),
//     популяция "неизвестна": ей временно остаётся своё значение. Её ДОЛЖНО
//     задать граничное условие (boundary.h) — иначе в расчёте будет ошибка.
//
// Функция работает с ЛЮБЫМ набором популяций pop (с запасным массивом tmp), а не
// только с flow.f. Поэтому её можно использовать для температуры/концентрации.
//
// >>> РАСШИРЕНИЕ (свободная граница): для задач со свободной поверхностью stream
// >>> заменяется своей функцией (потоки массы между узлами жидкости, интерфейса и
// >>> газа). Остальной цикл по времени не меняется.
inline void stream_populations(const Flow& fl, std::vector<double>& pop, std::vector<double>& tmp) {
    const Lattice& L = fl.lat;
    const int Q = L.Q, Nx = fl.Nx, Ny = fl.Ny, Nz = fl.Nz;

    for (int z = 0; z < Nz; z++)
        for (int y = 0; y < Ny; y++)
            for (int x = 0; x < Nx; x++) {              // три цикла = обход всех узлов
                const int n = fl.id(x, y, z);
                const size_t base = (size_t)n * Q;
                if (fl.type.a[n] == SOLID) {
                    for (int q = 0; q < Q; q++) tmp[base + q] = pop[base + q];
                    continue;
                }
                for (int q = 0; q < Q; q++) {
                    // координаты узла-источника: откуда прилетает популяция q
                    int xs = x - L.c[q][0], ys = y - L.c[q][1], zs = z - L.c[q][2];
                    bool outside = false;               // outside — "источник за границей области"
                    if (xs < 0 || xs >= Nx) { if (fl.periodic[0]) xs = (xs + Nx) % Nx; else outside = true; }
                    if (ys < 0 || ys >= Ny) { if (fl.periodic[1]) ys = (ys + Ny) % Ny; else outside = true; }
                    if (zs < 0 || zs >= Nz) { if (fl.periodic[2]) zs = (zs + Nz) % Nz; else outside = true; }

                    if (outside) {
                        tmp[base + q] = pop[base + q];  // "неизвестная" популяция — её задаст граничное условие
                    } else {
                        const int ns = fl.id(xs, ys, zs);
                        tmp[base + q] = (fl.type.a[ns] == SOLID) ? pop[base + L.opp[q]]       // отражение от твёрдого узла
                                                                 : pop[(size_t)ns * Q + q];   // обычный перенос
                    }
                }
            }
    pop.swap(tmp);      // новый массив становится текущим (O(1), без копирования)
}

// Перенос основных популяций течения (то, что вы вызываете в цикле).
inline void stream(Flow& fl) { stream_populations(fl, fl.f, fl.f_tmp); }

// ---- Стадия 4: макроскопические величины ---------------------------------------------------
// Плотность и скорость — это моменты распределения:
//     rho = Σ_q f_q            rho·u = Σ_q c_q f_q  (+ F/2 при наличии силы)
// ЧТО ЧИТАЕТ:  flow.f, flow.Fx/Fy/Fz     ЧТО МЕНЯЕТ:  flow.rho, flow.ux, flow.uy, flow.uz
// Вызывать ПОСЛЕ граничных условий. В твёрдых узлах ставит rho = 1, u = 0.
inline void update_macroscopic(Flow& fl) {
    const Lattice& L = fl.lat;
    const int Q = L.Q;
    for (int n = 0; n < fl.N; n++) {
        if (fl.type.a[n] == SOLID) {
            fl.rho.a[n] = 1.0;
            fl.ux.a[n] = fl.uy.a[n] = fl.uz.a[n] = 0.0;
            continue;
        }
        const double* f = &fl.f[(size_t)n * Q];      // популяции узла n
        double r = 0, jx = 0, jy = 0, jz = 0;        // r — плотность, j — импульс
        for (int q = 0; q < Q; q++) {
            r += f[q];
            jx += f[q] * L.c[q][0];
            jy += f[q] * L.c[q][1];
            jz += f[q] * L.c[q][2];
        }
        fl.rho.a[n] = r;
        fl.ux.a[n] = (jx + 0.5 * fl.Fx.a[n]) / r;
        fl.uy.a[n] = (jy + 0.5 * fl.Fy.a[n]) / r;
        fl.uz.a[n] = (jz + 0.5 * fl.Fz.a[n]) / r;
    }
}

// ---- Диагностика ---------------------------------------------------------------------------
// Полная масса жидкости. В замкнутой области должна оставаться почти постоянной;
// сильный дрейф — признак проблемы с граничными условиями или неустойчивости.
inline double total_mass(const Flow& fl) {
    double m = 0;
    for (int n = 0; n < fl.N; n++)
        if (fl.type.a[n] != SOLID) m += fl.rho.a[n];
    return m;
}

}  // namespace lbm
