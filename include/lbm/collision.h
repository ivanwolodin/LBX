#pragma once
// ============================================================================
//  collision.h — ОПЕРАТОР СТОЛКНОВЕНИЙ: SRT (BGK) и MRT
//
//  ЗОНА: [ЯДРО]. Пользователю достаточно двух вызовов:
//            set_srt(flow, tau);      или      set_mrt(flow, tau);
//        Читать этот файл нужно, только если вы хотите настроить MRT
//        (скорости релаксации) или добавить MRT для новой решётки.
//
//  ЧТО ЭТО С ТОЧКИ ЗРЕНИЯ ФИЗИКИ
//  Столкновение — стадия, на которой распределение частиц f_q в узле
//  релаксирует к равновесному f_q^eq:
//
//       SRT (BGK):   f_q  ←  f_q − (1/τ) (f_q − f_q^eq)
//       MRT:         то же самое, но релаксация идёт не по f_q, а по "моментам"
//                    (плотность, импульс, напряжения, ...), и у каждого момента
//                    СВОЯ скорость релаксации s_k. Это устойчивее при малой вязкости.
//
//  Вязкость жидкости задаётся временем релаксации:   ν = cs² (τ − 1/2)
//  (в единицах решётки; cs² = 1/3). Нужно τ > 0.5. Чем ближе τ к 0.5,
//  тем меньше вязкость и тем хуже устойчивость SRT.
//
//  КАК УСТРОЕНО В КОДЕ (главная идея, упрощающая весь пакет)
//  И SRT, и MRT записаны ОДНОЙ формулой с матрицей A размера Q×Q:
//
//        f  ←  f − A (f − feq) + (I − A/2) Fi        (Fi — вклад объёмной силы)
//
//     SRT:  A = (1/τ) · I                 (единичная матрица, умноженная на 1/τ)
//     MRT:  A = M⁻¹ S M                   (M — матрица перехода к моментам,
//                                          S — диагональная матрица скоростей s_k)
//
//  Поэтому остальной код (силы, пористые среды, температура...) не должен
//  знать, SRT у вас или MRT: он просто вызывает relax().
// ============================================================================
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "lattice.h"

namespace lbm {

// Данные об операторе столкновений. Хранятся внутри Flow (flow.collision).
struct Collision {
    bool mrt = false;         // false — SRT, true — MRT
    double tau = 1.0;         // время релаксации; вязкость nu = cs2 * (tau - 1/2)
    std::vector<double> A;    // только для MRT: матрица Q×Q, записанная по строкам
};

// Создаёт SRT-оператор. (Пользователь обычно вызывает set_srt(flow, tau) из flow.h.)
inline Collision make_srt(double tau) {
    Collision C;
    C.tau = tau;
    return C;
}

// ---- Вспомогательное: обращение матрицы n×n (метод Гаусса–Жордана) ----------
// Нужна только для MRT, чтобы найти M⁻¹. Разбираться в ней не требуется.
inline std::vector<double> invert_matrix(std::vector<double> M, int n) {
    std::vector<double> I((size_t)n * n, 0.0);
    for (int i = 0; i < n; i++) I[(size_t)i * n + i] = 1.0;
    for (int col = 0; col < n; col++) {
        int piv = col;
        for (int r = col + 1; r < n; r++)
            if (std::fabs(M[(size_t)r * n + col]) > std::fabs(M[(size_t)piv * n + col])) piv = r;
        if (std::fabs(M[(size_t)piv * n + col]) < 1e-12) throw std::runtime_error("invert_matrix: вырожденная матрица");
        for (int k = 0; k < n; k++) {
            std::swap(M[(size_t)piv * n + k], M[(size_t)col * n + k]);
            std::swap(I[(size_t)piv * n + k], I[(size_t)col * n + k]);
        }
        const double d = 1.0 / M[(size_t)col * n + col];
        for (int k = 0; k < n; k++) {
            M[(size_t)col * n + k] *= d;
            I[(size_t)col * n + k] *= d;
        }
        for (int r = 0; r < n; r++) {
            if (r == col) continue;
            const double fct = M[(size_t)r * n + col];
            if (fct == 0.0) continue;
            for (int k = 0; k < n; k++) {
                M[(size_t)r * n + k] -= fct * M[(size_t)col * n + k];
                I[(size_t)r * n + k] -= fct * I[(size_t)col * n + k];
            }
        }
    }
    return I;
}

// ---- Базис моментов MRT и скорости релаксации по умолчанию -------------------
// Каждый "момент" — это сумма по направлениям от f_q, умноженного на полином от c_q:
//     m_k = sum_q  M[k][q] * f_q
// Например, момент "1" — это плотность, момент "cx" — x-компонента импульса,
// моменты "cx² − cy²" и "cx·cy" — компоненты тензора напряжений (они отвечают за вязкость).
//
// M[k*Q + q] — значение k-го полинома в направлении q.
// s[k]       — скорость релаксации k-го момента (0 — момент сохраняется;
//              допустимый диапазон 0 < s < 2). Для моментов тензора напряжений
//              s = 1/tau — именно это задаёт вязкость. Остальные значения —
//              стандартные из литературы; их можно менять для настройки устойчивости.
//
// >>> РАСШИРЕНИЕ (MRT для новой решётки): добавьте ещё одну ветку else if
// >>> со списком полиномов (строк M) и скоростей релаксации s.
// >>> Строки должны быть линейно независимы, их число равно Q.
inline void mrt_moments(const Lattice& L, double tau, std::vector<double>& M, std::vector<double>& s) {
    const int Q = L.Q;
    const double w = 1.0 / tau;          // скорость релаксации, задающая вязкость
    M.assign((size_t)Q * Q, 0.0);

    if (L.name == "D2Q9") {
        // Порядок моментов: rho, e, eps, jx, qx, jy, qy, pxx, pxy   (Lallemand & Luo, 2000)
        //   rho — плотность;  jx, jy — импульс;  e — энергия;  eps — энергия^2;
        //   qx, qy — тепловой поток;  pxx, pxy — тензор напряжений (вязкость!)
        for (int q = 0; q < Q; q++) {
            const double x = L.c[q][0], y = L.c[q][1], c2 = x * x + y * y;
            const double row[9] = {1, -4 + 3 * c2, 4 - 10.5 * c2 + 4.5 * c2 * c2,
                                   x, (-5 + 3 * c2) * x, y, (-5 + 3 * c2) * y,
                                   x * x - y * y, x * y};
            for (int k = 0; k < 9; k++) M[(size_t)k * Q + q] = row[k];
        }
        //     rho  e     eps   jx  qx   jy  qy   pxx pxy
        s = {   0,  1.64, 1.54, 0,  1.9, 0,  1.9, w,  w};
    } else if (L.name == "D3Q19") {
        // Порядок моментов: rho, e, eps, jx, qx, jy, qy, jz, qz, 3pxx, 3pixx, pww, piww,
        //                   pxy, pyz, pxz, mx, my, mz   (d'Humières et al., 2002)
        for (int q = 0; q < Q; q++) {
            const double x = L.c[q][0], y = L.c[q][1], z = L.c[q][2];
            const double c2 = x * x + y * y + z * z;
            const double row[19] = {
                1, 19 * c2 - 30, (21 * c2 * c2 - 53 * c2 + 24) / 2,
                x, (5 * c2 - 9) * x, y, (5 * c2 - 9) * y, z, (5 * c2 - 9) * z,
                3 * x * x - c2, (3 * c2 - 5) * (3 * x * x - c2),
                y * y - z * z, (3 * c2 - 5) * (y * y - z * z),
                x * y, y * z, x * z,
                (y * y - z * z) * x, (z * z - x * x) * y, (x * x - y * y) * z};
            for (int k = 0; k < 19; k++) M[(size_t)k * Q + q] = row[k];
        }
        s = {0, 1.19, 1.4, 0, 1.2, 0, 1.2, 0, 1.2, w, 1.4, w, 1.4, w, w, w, 1.98, 1.98, 1.98};
    } else {
        throw std::runtime_error("MRT: для решётки " + L.name + " не задан базис моментов (см. collision.h)");
    }
}

// Создаёт MRT-оператор: считает матрицу A = M⁻¹ S M один раз, при запуске.
// rates — необязательный список из Q скоростей релаксации (в порядке моментов
// из mrt_moments); если не задан, берутся значения по умолчанию.
// Пример настройки:   set_mrt(flow, tau, {0, 1.4, 1.4, 0, 1.2, 0, 1.2, 1/tau, 1/tau});
inline Collision make_mrt(const Lattice& L, double tau, const std::vector<double>& rates = {}) {
    const int Q = L.Q;
    std::vector<double> M, s;
    mrt_moments(L, tau, M, s);
    if (!rates.empty()) {
        if ((int)rates.size() != Q) throw std::invalid_argument("make_mrt: нужно ровно Q скоростей релаксации");
        s = rates;
    }
    const std::vector<double> Minv = invert_matrix(M, Q);
    Collision C;
    C.mrt = true;
    C.tau = tau;
    C.A.assign((size_t)Q * Q, 0.0);
    // A = Minv * diag(s) * M  (три вложенных цикла — обычное умножение матриц)
    for (int q = 0; q < Q; q++)
        for (int p = 0; p < Q; p++) {
            double a = 0;
            for (int k = 0; k < Q; k++) a += Minv[(size_t)q * Q + k] * s[k] * M[(size_t)k * Q + p];
            C.A[(size_t)q * Q + p] = a;
        }
    return C;
}

// ---- СТОЛКНОВЕНИЕ В ОДНОМ УЗЛЕ (сердце метода) --------------------------------
//  Параметры (все — массивы длины Q, "один элемент на каждое направление"):
//    f    — функции распределения узла (ИЗМЕНЯЮТСЯ: после вызова это состояние
//           после столкновения)
//    feq  — равновесное распределение (считается заранее, см. equilibrium())
//    Fi   — вклад объёмной силы (nullptr, если силы в узле нет)
//    work — рабочий буфер (только для MRT)
//
//  Формула:  f ← f − A (f − feq) + (I − A/2) Fi
//
//  >>> РАСШИРЕНИЕ: этой функцией пользуются все модули (температура, концентрация,
//  >>> свободная граница). Новая физика обычно меняет только то, ЧТО передаётся
//  >>> в feq и Fi, а не саму relax().
inline void relax(const Collision& C, int Q, double* f, const double* feq, const double* Fi, double* work) {
    if (!C.mrt) {
        // --- SRT: каждая популяция релаксирует независимо ---
        const double omega = 1.0 / C.tau;
        if (Fi) {
            for (int q = 0; q < Q; q++) f[q] += -omega * (f[q] - feq[q]) + (1.0 - 0.5 * omega) * Fi[q];
        } else {
            for (int q = 0; q < Q; q++) f[q] += -omega * (f[q] - feq[q]);
        }
    } else {
        // --- MRT: релаксация через матрицу A ---
        for (int q = 0; q < Q; q++) work[q] = f[q] - feq[q];     // отклонение от равновесия
        for (int q = 0; q < Q; q++) {
            const double* Aq = &C.A[(size_t)q * Q];                // q-я строка матрицы A
            double s = 0;
            for (int p = 0; p < Q; p++) s += Aq[p] * work[p];      // (A·(f−feq))_q
            f[q] -= s;
            if (Fi) {
                double t = 0;
                for (int p = 0; p < Q; p++) t += Aq[p] * Fi[p];    // (A·Fi)_q
                f[q] += Fi[q] - 0.5 * t;
            }
        }
    }
}

}  // namespace lbm
