#pragma once

// ===========================================================================
// Поле скорости: MRT D2Q9 для модели пористой среды (Brinkman-Forchheimer).
// ===========================================================================

#include <array>
#include <cmath>

#include "constants.h"
#include "fields.h"

using std::sqrt;

// ===========================================================================
// Силы
// ===========================================================================

// Сила плавучести (приближение Буссинеска), направлена по y.
// x-компонента отключена (в исходном коде была умножена на 0.0).
void compute_body_force() {
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            const double temp_term = g_beta_t * (temperature[i][j] - temperature_ref);
            body_force[i][j][0] = 0.0;
            body_force[i][j][1] = rho[i][j] * temp_term;
        }
    }
}

// Коэффициент Форхгеймера
inline double forchheimer_coefficient(double e) {
    return 1.75 / sqrt(150.0 * e * e * e);
}

// Суммарная сила: плавучесть + сопротивление Дарси + сопротивление Форхгеймера
void compute_total_force() {
    // Чистая жидкость (eps == 1): сопротивление Дарси с "бесконечной" проницаемостью,
    // член Форхгеймера равен нулю.
    constexpr double fluid_drag = viscosity / infinite_permeability;

    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            const double e = eps[i][j];
            const double ux = u[i][j][0];
            const double uy = u[i][j][1];

            if (e == 1.0) {
                total_force[i][j][0] = -fluid_drag * ux + body_force[i][j][0];
                total_force[i][j][1] = -fluid_drag * uy + body_force[i][j][1];
            } else {
                const double F_eps = forchheimer_coefficient(e);
                const double module_velocity = sqrt(ux * ux + uy * uy);
                total_force[i][j][0] = -((e * viscosity) / permeability_x) * ux -
                                       ((e * F_eps) / sqrt(permeability_x)) * module_velocity * ux +
                                       e * body_force[i][j][0];
                total_force[i][j][1] = -((e * viscosity) / permeability_y) * uy -
                                       ((e * F_eps) / sqrt(permeability_y)) * module_velocity * uy +
                                       e * body_force[i][j][1];
            }
        }
    }
}

// Источниковый член в пространстве моментов
void compute_source_term() {
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            const double r = rho[i][j];
            const double e = eps[i][j];
            const double Fx = total_force[i][j][0];
            const double Fy = total_force[i][j][1];
            const double ux = u[i][j][0];
            const double uy = u[i][j][1];

            const double energy_source = (6.0 * r * (Fx * ux + Fy * uy)) / e;

            auto& s = source_term[i][j];
            s[0] = 0.0;
            s[1] = energy_source;
            s[2] = -energy_source;
            s[3] = r * Fx;
            s[4] = -r * Fx;
            s[5] = r * Fy;
            s[6] = -r * Fy;
            s[7] = (2.0 * r * (Fx * ux - Fy * uy)) / e;
            s[8] = (1.0 * r * (Fy * ux + Fx * uy)) / e;
        }
    }
}

// ===========================================================================
// Макроскопические величины
// ===========================================================================

// Промежуточная скорость: первый момент f + половина силы плавучести
void compute_temp_velocity() {
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            const auto& fc = f[i][j];
            double sum_x = 0.0;
            double sum_y = 0.0;
            for (int k = 0; k < Nc; ++k) {
                sum_x += fc[k] * cx[k];
                sum_y += fc[k] * cy[k];
            }
            V_temp[i][j][0] = sum_x * inversed_rho[i][j] + 0.5 * eps[i][j] * body_force[i][j][0];
            V_temp[i][j][1] = sum_y * inversed_rho[i][j] + 0.5 * eps[i][j] * body_force[i][j][1];
        }
    }
}

// Знаменатель L0 + sqrt(L0^2 + L1*|V|) в формуле реальной скорости
inline double velocity_denominator(double e, double permeability, double F_eps, double V_module) {
    const double L0 = 0.5 * (1.0 + (e * 0.5 * viscosity) / permeability);
    const double L1 = (e * 0.5 * F_eps) / sqrt(permeability);
    return L0 + sqrt(L0 * L0 + L1 * V_module);
}

// Реальная скорость с учётом сопротивления среды (раздельно по x и y -- анизотропия)
void compute_real_velocity() {
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            const double e = eps[i][j];
            const double Vx = V_temp[i][j][0];
            const double Vy = V_temp[i][j][1];

            if (e == 1.0) {
                u[i][j][0] = Vx;
                u[i][j][1] = Vy;
            } else {
                const double F_eps = forchheimer_coefficient(e);
                const double V_module = sqrt(Vx * Vx + Vy * Vy);
                u[i][j][0] = Vx / velocity_denominator(e, permeability_x, F_eps, V_module);
                u[i][j][1] = Vy / velocity_denominator(e, permeability_y, F_eps, V_module);
            }
        }
    }
}

// Давление: p = cs^2 / (eps*(1 - w0)) * [ sum_{k>0} f_k + s0(u) ],
// s0(u) = -w0 * rho * |u|^2 / (2 * cs^2 * eps)  -- вклад покоящейся частицы (Guo, Zheng, Shi).
//
// Слагаемое s0 обязательно: равновесные моменты (equilibrium_moments) содержат член
// q = 3*rho*|u|^2/eps, то есть f0_eq = rho - (5/3)*eps*p - 2*q/9.
// Если s0 в p не учтено, столкновение на каждом шаге добавляет в sum_{k>0} f_k величину
// 2*S*q/9 ~ |u|^2 (давление "самопроизвольно" растёт и расчёт расходится).
void compute_pressure() {
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            const auto& fc = f[i][j];
            double sum = 0.0;
            for (int k = 1; k < Nc; ++k) {
                sum += fc[k];
            }
            const double u2 = u[i][j][0] * u[i][j][0] + u[i][j][1] * u[i][j][1];
            const double s0 = -(w[0] * rho[i][j] * u2) / (2.0 * sound_speed_squared * eps[i][j]);
            pressure[i][j] = (sound_speed_squared / (eps[i][j] * (1.0 - w[0]))) * (sum + s0);
        }
    }
}

// Давление определено с точностью до константы (в уравнения входит только grad p).
// Из-за неидеального баланса масс на стенках (перенос "выпускает" заселённости наружу,
// а условие отражения возвращает не всё) среднее давление медленно дрейфует.
// Эта функция возвращает среднее давление к cs^2 * rho0, сдвигая f как чистую калибровку:
//     f_k += 3 * w_k * eps * dp   (k > 0),     f_0 -= (5/3) * eps * dp,
// при этом rho, импульс и тензор напряжений (кроме изотропной части) не меняются.
void normalize_mean_pressure() {
    compute_pressure();

    double mean_pressure = 0.0;
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            mean_pressure += pressure[i][j];
        }
    }
    mean_pressure /= static_cast<double>(Nx) * Ny;

    const double dp = sound_speed_squared - mean_pressure;  // сколько нужно добавить
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            auto& fc = f[i][j];
            const double e = eps[i][j];
            for (int k = 1; k < Nc; ++k) {
                fc[k] += (w[k] / sound_speed_squared) * e * dp;
            }
            fc[0] -= ((1.0 - w[0]) / sound_speed_squared) * e * dp;
        }
    }
}

// ===========================================================================
// Столкновение (MRT) -- все промежуточные моменты живут только внутри ячейки
// ===========================================================================

using Populations = std::array<double, Nc>;  // тот же тип, что и f[i][j]

// m = M * f
inline Populations to_moments(const Populations& fc) {
    Populations mc;
    for (int k = 0; k < Nc; ++k) {
        double sum = 0.0;
        for (int l = 0; l < Nc; ++l) {
            sum += M[k][l] * fc[l];
        }
        mc[k] = sum;
    }
    return mc;
}

// f = M^-1 * m
inline Populations from_moments(const Populations& mc) {
    Populations fc;
    for (int k = 0; k < Nc; ++k) {
        double sum = 0.0;
        for (int l = 0; l < Nc; ++l) {
            sum += M_reversed[k][l] * mc[l];
        }
        fc[k] = sum;
    }
    return fc;
}

// Равновесные моменты в ячейке (i, j)
inline Populations equilibrium_moments(int i, int j) {
    const double r = rho[i][j];
    const double e = eps[i][j];
    const double p = pressure[i][j];
    const double ux = u[i][j][0];
    const double uy = u[i][j][1];

    const double module_velocity = sqrt(ux * ux + uy * uy);
    const double inertia = (3.0 * r * module_velocity * module_velocity) / e;

    Populations meq;
    meq[0] = r;
    meq[1] = -4.0 * r + 6.0 * e * p + inertia;
    meq[2] = 4.0 * r - 9.0 * e * p - inertia;
    meq[3] = r * ux;
    meq[4] = -r * ux;
    meq[5] = r * uy;
    meq[6] = -r * uy;
    meq[7] = (r * (ux * ux - uy * uy)) / e;
    meq[8] = (r * ux * uy) / e;
    return meq;
}

void collision_step_for_momentum() {
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            const Populations mc = to_moments(f[i][j]);
            const Populations meq = equilibrium_moments(i, j);
            const auto& src = source_term[i][j];

            Populations post;
            for (int k = 0; k < Nc; ++k) {
                post[k] = (mc[k] * (1 - S[k] * dt) + S[k] * dt * meq[k]) +
                          (1 - 0.5 * S[k] * dt) * src[k];
            }
            f[i][j] = from_moments(post);
        }
    }
}

// ===========================================================================
// Перенос (streaming) и граничные условия
// ===========================================================================

// Перенос "на месте". Направления не зависят друг от друга, поэтому важно лишь,
// чтобы внутри одного направления источник читался раньше, чем будет перезаписан.
// Вместо 8 отдельных проходов по всему массиву f -- два прохода по столбцам x:
//   1) x по убыванию:   направления 1, 5, 8 (cx = +1) берут данные из столбца x-1,
//                        направления 2 и 4 (cx = 0) сдвигаются внутри столбца x;
//   2) x по возрастанию: направления 3, 6, 7 (cx = -1) берут данные из столбца x+1.
// Столбец (Ny*9 double ~ 14 КБ) целиком лежит в L1-кэше, пока с ним работают.
void streaming() {
    for (int x = Nx - 1; x >= 0; --x) {
        auto& col = f[x];

        for (int y = Ny - 1; y >= 1; --y) col[y][2] = col[y - 1][2];
        for (int y = 0; y <= Ny - 2; ++y) col[y][4] = col[y + 1][4];

        if (x >= 1) {
            const auto& prev = f[x - 1];
            for (int y = 0; y <= Ny - 1; ++y) col[y][1] = prev[y][1];
            for (int y = 1; y <= Ny - 1; ++y) col[y][5] = prev[y - 1][5];
            for (int y = 0; y <= Ny - 2; ++y) col[y][8] = prev[y + 1][8];
        }
    }

    for (int x = 0; x <= Nx - 2; ++x) {
        auto& col = f[x];
        const auto& next = f[x + 1];
        for (int y = 0; y <= Ny - 1; ++y) col[y][3] = next[y][3];
        for (int y = 1; y <= Ny - 1; ++y) col[y][6] = next[y - 1][6];
        for (int y = 0; y <= Ny - 2; ++y) col[y][7] = next[y + 1][7];
    }
}

// No-slip на всех четырёх стенках (bounce-back)
void boundary() {
    // левая и правая стенки
    for (int j = 1; j < Ny - 1; ++j) {
        auto& right = f[Nx - 1][j];
        right[6] = right[8];
        right[3] = right[1];
        right[7] = right[5];

        auto& left = f[0][j];
        left[8] = left[6];
        left[1] = left[3];
        left[5] = left[7];
    }

    // нижняя стенка
    for (int i = 1; i < Nx - 1; ++i) {
        auto& bottom = f[i][0];
        bottom[2] = bottom[4];
        bottom[6] = bottom[8];
        bottom[5] = bottom[7];
    }

    // верхняя стенка
    for (int i = 0; i < Nx; ++i) {
        auto& top = f[i][Ny - 1];
        top[4] = top[2];
        top[7] = top[5];
        top[8] = top[6];
    }
}

void evolution_momentum_df() {
    collision_step_for_momentum();
    streaming();
    boundary();
}
