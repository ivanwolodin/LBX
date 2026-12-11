// Быстрые тесты пакета (несколько секунд).
//   ./go.sh tests/run_tests.cpp runs
// Каждая проверка печатает OK / FAIL; код возврата != 0, если что-то не прошло.
#include <cmath>
#include <cstdio>
#include <vector>

#include "lbm/lbm.h"

using namespace lbm;

static int failures = 0;
static void check(bool ok, const char* what, double value, double limit) {
    std::printf("[%s] %-62s %.3e (допуск %.1e)\n", ok ? " OK " : "FAIL", what, value, limit);
    if (!ok) failures++;
}
static const double PI = 3.14159265358979323846;

static Lattice make(int dim) { return dim == 2 ? D2Q9() : D3Q19(); }
static Flow box(const Lattice& L, int nx, int ny, int nz) {      // полностью периодическая область
    Flow fl(L, nx, ny, L.D == 3 ? nz : 1);
    fl.periodic[0] = fl.periodic[1] = fl.periodic[2] = true;
    return fl;
}

// ---- 1. решётки и базис моментов -------------------------------------------
static void test_lattices() {
    for (int dim : {2, 3}) {
        Lattice L = make(dim);
        check(lattice_error(L) < 1e-14, (L.name + ": изотропия решётки").c_str(), lattice_error(L), 1e-14);

        std::vector<double> M, s;
        mrt_moments(L, 0.8, M, s);
        const int Q = L.Q;
        double off = 0;                                           // строки M взаимно ортогональны
        for (int a = 0; a < Q; a++)
            for (int b = 0; b < a; b++) {
                double d = 0;
                for (int q = 0; q < Q; q++) d += M[a * Q + q] * M[b * Q + q];
                off = std::max(off, std::fabs(d));
            }
        check(off < 1e-12, (L.name + ": ортогональность базиса моментов MRT").c_str(), off, 1e-12);
    }
}

// ---- 2. MRT с одинаковыми скоростями релаксации == SRT ---------------------
static void test_mrt_equals_srt() {
    for (int dim : {2, 3}) {
        Lattice L = make(dim);
        const double tau = 0.7;
        Flow a = box(L, 8, 8, 8), b = box(L, 8, 8, 8);
        for (Flow* fl : {&a, &b}) {
            for (int z = 0; z < fl->Nz; z++)
                for (int y = 0; y < fl->Ny; y++)
                    for (int x = 0; x < fl->Nx; x++) {
                        fl->rho(x, y, z) = 1.0 + 0.01 * std::sin(0.7 * x + 0.3 * y);
                        fl->ux(x, y, z) = 0.02 * std::sin(0.9 * y + 0.2 * z);
                        fl->uy(x, y, z) = 0.015 * std::cos(0.5 * x);
                        fl->uz(x, y, z) = (dim == 3) ? 0.01 * std::sin(0.4 * x + 0.6 * y) : 0.0;
                        fl->Fx(x, y, z) = 1e-4 * (1 + 0.5 * std::sin(0.3 * x));
                        fl->Fy(x, y, z) = 5e-5;
                    }
            init_equilibrium(*fl);
            update_macroscopic(*fl);
        }
        set_srt(a, tau);
        set_mrt(b, tau, std::vector<double>(L.Q, 1.0 / tau));
        for (int t = 0; t < 40; t++)
            for (Flow* fl : {&a, &b}) { collide(*fl); stream(*fl); update_macroscopic(*fl); }
        double diff = 0;
        for (size_t i = 0; i < a.f.size(); i++) diff = std::max(diff, std::fabs(a.f[i] - b.f[i]));
        check(diff < 1e-12, (L.name + ": MRT(s=1/tau) совпадает с SRT (с силой)").c_str(), diff, 1e-12);
    }
}

// ---- 3. затухание сдвиговой волны даёт правильную вязкость -------------------
static double measured_viscosity(const Lattice& L, bool mrt, double tau) {
    const int N = 32, T = 300;
    Flow fl = box(L, 4, N, 4);
    if (mrt) set_mrt(fl, tau); else set_srt(fl, tau);
    const double U0 = 0.01, k = 2 * PI / N;
    for (int z = 0; z < fl.Nz; z++)
        for (int y = 0; y < N; y++)
            for (int x = 0; x < fl.Nx; x++) fl.ux(x, y, z) = U0 * std::sin(k * y);
    init_equilibrium(fl);
    for (int t = 0; t < T; t++) { collide(fl); stream(fl); update_macroscopic(fl); }
    double amp = 0;
    for (int y = 0; y < N; y++) amp += fl.ux(0, y, 0) * std::sin(k * y);
    amp *= 2.0 / N;
    return -std::log(amp / U0) / (k * k * T);
}
static void test_viscosity() {
    for (int dim : {2, 3})
        for (bool mrt : {false, true}) {
            Lattice L = make(dim);
            const double tau = 0.8, nu = L.cs2 * (tau - 0.5);
            const double err = std::fabs(measured_viscosity(L, mrt, tau) / nu - 1.0);
            check(err < 0.01, (L.name + (mrt ? " MRT" : " SRT") + ": вязкость из затухания сдвиговой волны").c_str(), err, 0.01);
        }
}

// ---- 4. постоянная сила: u = F (t + 1/2) / rho и сохранение массы ------------
static void test_force() {
    for (int dim : {2, 3})
        for (bool mrt : {false, true}) {
            Lattice L = make(dim);
            Flow fl = box(L, 6, 6, 6);
            if (mrt) set_mrt(fl, 0.9); else set_srt(fl, 0.9);
            const double Fx = 1e-5, Fy = 2e-5;
            for (int n = 0; n < fl.N; n++) { fl.Fx.a[n] = Fx; fl.Fy.a[n] = Fy; }
            init_equilibrium(fl);
            update_macroscopic(fl);
            const double m0 = total_mass(fl);
            const int T = 200;
            for (int t = 0; t < T; t++) { collide(fl); stream(fl); update_macroscopic(fl); }
            const double ex = std::fabs(fl.ux(2, 3, 0) / (Fx * (T + 0.5)) - 1.0);
            const double ey = std::fabs(fl.uy(2, 3, 0) / (Fy * (T + 0.5)) - 1.0);
            const double dm = std::fabs(total_mass(fl) / m0 - 1.0);
            check(std::max(ex, ey) < 1e-9, (L.name + (mrt ? " MRT" : " SRT") + ": ускорение под действием силы").c_str(), std::max(ex, ey), 1e-9);
            check(dm < 1e-12, (L.name + (mrt ? " MRT" : " SRT") + ": сохранение массы").c_str(), dm, 1e-12);
        }
}

// ---- 5. течение Пуазейля между твёрдыми пластинами (маска SOLID + bounce-back) ----
static double poiseuille_error(const Lattice& L, bool mrt, double tau) {
    const int H = 32, steps = 12000;
    const double g = 1e-6;
    Flow fl(L, 4, H + 2, L.D == 3 ? 4 : 1);
    fl.periodic[0] = true;
    fl.periodic[2] = (L.D == 3);
    if (mrt) set_mrt(fl, tau); else set_srt(fl, tau);
    for (int z = 0; z < fl.Nz; z++)
        for (int x = 0; x < fl.Nx; x++) {
            fl.type(x, 0, z) = SOLID;
            fl.type(x, H + 1, z) = SOLID;
            for (int y = 1; y <= H; y++) fl.Fx(x, y, z) = g;
        }
    init_equilibrium(fl);
    update_macroscopic(fl);
    for (int t = 0; t < steps; t++) { collide(fl); stream(fl); update_macroscopic(fl); }

    const double nu = L.cs2 * (tau - 0.5);
    double err = 0, umax = g * H * H / (8 * nu);
    for (int y = 1; y <= H; y++) {
        const double yp = y - 0.5;                                // стенка посередине связи
        const double ua = g / (2 * nu) * yp * (H - yp);
        err = std::max(err, std::fabs(fl.ux(1, y, 0) - ua));
    }
    return err / umax;
}
static void test_poiseuille() {
    const double tau_magic = 0.5 + std::sqrt(3.0) / 4.0;          // (tau-1/2)^2 = 3/16
    for (int dim : {2, 3}) {
        Lattice L = make(dim);
        const double e = poiseuille_error(L, false, tau_magic);
        check(e < 2e-3, (L.name + " SRT: профиль Пуазейля, tau = 0.933").c_str(), e, 2e-3);
    }
    const double e1 = poiseuille_error(D2Q9(), false, 1.0);
    check(e1 < 2e-2, "D2Q9 SRT: профиль Пуазейля, tau = 1.0", e1, 2e-2);
    const double e2 = poiseuille_error(D2Q9(), true, tau_magic);
    check(e2 < 2e-2, "D2Q9 MRT: профиль Пуазейля, tau = 0.933", e2, 2e-2);
}

// ---- 6. 3D-каверна (D3Q19): устойчивость и разумность поля --------------------
static void test_cavity3d() {
    const int N = 24;
    const double tau = 0.6, uw = 0.1;
    Flow fl(D3Q19(), N, N, N);
    set_mrt(fl, tau);
    for (int n = 0; n < fl.N; n++) fl.rho.a[n] = 1.0;
    init_equilibrium(fl);
    update_macroscopic(fl);
    const double m0 = total_mass(fl);
    for (int t = 0; t < 4000; t++) {
        collide(fl);
        stream(fl);
        bounce_back(fl, Face::XMin); bounce_back(fl, Face::XMax);
        bounce_back(fl, Face::ZMin); bounce_back(fl, Face::ZMax);
        bounce_back(fl, Face::YMin);
        moving_wall(fl, Face::YMax, uw, 0, 0);
        update_macroscopic(fl);
    }
    double umin = 0, umax = 0;
    for (int y = 0; y < N; y++) { umin = std::min(umin, fl.ux(N / 2, y, N / 2)); umax = std::max(umax, fl.ux(N / 2, y, N / 2)); }
    const bool finite = std::isfinite(umin) && std::isfinite(umax);
    check(finite && umin < -0.02 && umax > 0.05, "D3Q19 MRT: 3D-каверна, возвратное течение под крышкой", umin, 0.0);
    const double dm = std::fabs(total_mass(fl) / m0 - 1.0);
    check(dm < 0.02, "D3Q19 MRT: 3D-каверна, дрейф массы", dm, 0.02);
}

int main() {
    test_lattices();
    test_mrt_equals_srt();
    test_viscosity();
    test_force();
    test_poiseuille();
    test_cavity3d();
    std::printf(failures ? "\nПровалено проверок: %d\n" : "\nВсе проверки пройдены\n", failures);
    return failures ? 1 : 0;
}
