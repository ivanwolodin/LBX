#pragma once

#include <iostream>
#include <fstream>
#include <ostream>
#include <string>

#include "constants.h"


using std::string;
using std::endl;
using std::cout;
using std::to_string;
using std::ofstream;
using std::ifstream;
using std::ios;


inline void greetings() {
    std::cout << "Isothermal Phase-Field SRT LBM" << std::endl;
    std::cout << "Simulation started." << std::endl;
}


inline void bye() {
    std::cout << "Simulation is over. Goodbye!" << std::endl;
}


inline void dump_simulation_params()
{
    std::ofstream filestr;
    std::string fileName = "params.txt";

    filestr.open(fileName);
    if (!filestr.is_open()) {
        std::cout << "Error! Could not open file: " << fileName << std::endl;
        return;
    }

    filestr << "=== Simulation parameters ===\n\n";

    // Grid
    filestr << "Grid parameters:\n";
    filestr << "Nx = " << Nx << "\n";
    filestr << "Ny = " << Ny << "\n";
    filestr << "Nc = " << Nc << "\n\n";

    filestr << "Perturbation parameters:\n";
    filestr << "k_x = " << (2 * M_PI) / Nx << "\n";
    filestr << "initial_perturbation = " << initial_perturbation << "\n\n";
    
    //     const double Ampl = 0.05;      // Амплитуда
    // const double omega = 0.001;    
    filestr << "Ampl = " << Ampl << "\n\n";
    filestr << "omega = " << omega << "\n\n";
    // Time & space
    filestr << "dt = " << dt << "\n";
    filestr << "dx = " << dx << "\n";
    filestr << "steps_number = " << steps_number << "\n\n";

    // Physical constants
    filestr << "Physical parameters:\n";
    filestr << "gravity = " << gravity << "\n";
    filestr << "sound_speed_squared = " << sound_speed_squared << "\n\n";

    // Densities
    filestr << "Densities:\n";
    filestr << "rho_l = " << rho_l << "\n";
    filestr << "rho_g = " << rho_g << "\n\n";

    // Relaxation times and transport coefficients
    filestr << "LBM parameters:\n";
    filestr << "tau_f_liquid = " << tau_f_liquid << "\n";
    filestr << "viscosity_liquid = " << viscosity_liquid << "\n";
    filestr << "tau_f_gas = " << tau_f_gas << "\n";
    filestr << "viscosity_gas = " << viscosity_gas << "\n";
    filestr << "tau_g = " << tau_g << "\n";
    filestr << "mobility = " << mobility << "\n\n";
    filestr << "tau_h = " << tau_h << "\n";
    filestr << "heat_capacity = " << heat_capacity << "\n\n";

    // Surface tension / phase-field
    filestr << "Phase-field parameters:\n";
    filestr << "surface_tension_coef = " << surface_tension_coef << "\n";
    filestr << "interface_thickness = " << interface_thickness << "\n";
    filestr << "k = " << k << "\n";
    filestr << "beta = " << beta << "\n\n";
    
    filestr << "Weber_number = " << Weber_number << "\n"; 
    filestr << "Re = " << Re << "\n"; 
    filestr << "Atw = " << Atw << "\n"; 
    filestr << "Bond_number = " << Bond_number << "\n\n";

    // Numerical
    filestr << "Numerical parameters:\n";
    filestr << "numerical_accuracy = " << numerical_accuracy << "\n\n";

    filestr << "=== End of parameters ===\n";

    filestr.close();
}



inline void output_field(int step_time, string which_field) {
    ofstream filestr;

    string fileName = "res/" + which_field + "_" + to_string(step_time) + ".txt";

    filestr.open(fileName);
//    if (filestr == NULL) cout << "error! didn't open the file!" << endl;

    for (int x = 0; x <= Nx - 1; x++) {
        for (int y = 0; y <= Ny - 1; y++) {

            if (which_field == "v") {
                filestr << x << " " << y << " " << u[x][y][1] << endl;
            }

            if (which_field == "u") {
                filestr << x << " " << y << " " << u[x][y][0] << endl;
            }

            if (which_field == "rho") {
                filestr << x << " " << y << " " << rho[x][y] << endl;
            }
            
            if (which_field == "tau") {
                filestr << x << " " << y << " " << tau[x][y] << endl;
            }
            
            if (which_field == "temperature") {
                filestr << x << " " << y << " " << temperature[x][y] << endl;
            }
            
            if (which_field == "phi") {
                filestr << x << " " << y << " " << phi[x][y] << endl;
            }
            
            if (which_field == "grad_phi_x") {
                filestr << x << " " << y << " " << grad_phi[x][y][0] << endl;
            }
            
            if (which_field == "grad_phi_y") {
                filestr << x << " " << y << " " << grad_phi[x][y][1] << endl;
            }
            
            if (which_field == "pressure") {
                filestr << x << " " << y << " " << pressure[x][y] << endl;
            }
            
            if (which_field == "surface_force_x") {
                filestr << x << " " << y << " " << surface_force[x][y][0] << endl;
            }
            
            if (which_field == "surface_force_y") {
                filestr << x << " " << y << " " << surface_force[x][y][1] << endl;
            }
            
            
            if (which_field == "d_dt_u_phi_x") {
                filestr << x << " " << y << " " << d_dt_u_phi[x][y][0] << endl;
            }
            
            if (which_field == "d_dt_u_phi_y") {
                filestr << x << " " << y << " " << d_dt_u_phi[x][y][1] << endl;
            }
            
            if (which_field == "total_force_x") {
                filestr << x << " " << y << " " << total_force[x][y][0] << endl;
            }
            
            if (which_field == "total_force_y") {
                filestr << x << " " << y << " " << total_force[x][y][1] << endl;
            }
            
            if (which_field == "body_force_x") {
                filestr << x << " " << y << " " << body_force[x][y][0] << endl;
            }
            
            if (which_field == "body_force_y") {
                filestr << x << " " << y << " " << body_force[x][y][1] << endl;
            }
            
            if (which_field == "f") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << f[x][y][k] << endl;
                }
            }
            
            if (which_field == "feq") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << feq[x][y][k] << endl;
                }
            }
            
            if (which_field == "g") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << g[x][y][k] << endl;
                }
            }
            
            if (which_field == "geq") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << geq[x][y][k] << endl;
                }
            }
            
            if (which_field == "h") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << h[x][y][k] << endl;
                }
            }
            
            if (which_field == "heq") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << heq[x][y][k] << endl;
                }
            }
            
            if (which_field == "s_o_u") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << s_o_u[x][y][k] << endl;
                }
            }
            
            if (which_field == "source_term_f") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << source_term_f[x][y][k] << endl;
                }
            }
            
            if (which_field == "source_term_g") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << source_term_g[x][y][k] << endl;
                }
            }
            
            if (which_field == "source_term_h") {
                for (int k = 0; k < Nc; k++){
                    filestr << x << " " << y << " " << source_term_h[x][y][k] << endl;
                }
            }

        }
        filestr << endl;
    }

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}


inline void output_evolution(string field, double value) {
    ofstream filestr;
    string fileName = "res/" + field + "_evolution.txt";

    filestr.open(fileName, ios::app);
    
    filestr << value << endl;

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}


inline void total_mass_evolution(){
    double sum_mass = 0.0;
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            sum_mass += rho[i][j];
        }
    }
    sum_mass /= (Nx * Ny);
    output_evolution("mass", sum_mass);
    
    std::cout << "Total mass: " << sum_mass << std::endl << std::endl;
}

inline void kinetic_energy_evolution(){
    double E_kinetic = 0.0;
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            E_kinetic += rho[i][j] * (u[i][j][0] * u[i][j][0] + u[i][j][1] * u[i][j][1]);
        }
    }
    E_kinetic /= (2 * Nx * Ny);
    output_evolution("kinetic", E_kinetic);
    
    std::cout << "Total E_kinetic: " << E_kinetic << std::endl << std::endl;
}


inline void vel_sq_evolution(){
    double v_sq = 0.0;
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            v_sq += (u[i][j][0] * u[i][j][0] + u[i][j][1] * u[i][j][1]);
        }
    }
    v_sq = sqrt(v_sq);
    // E_kinetic /= (2 * Nx * Ny);
    output_evolution("v_sq", v_sq);
    
    std::cout << "Total v_sq: " << v_sq << std::endl << std::endl;
}


inline void amplitude_growth_rate(){
    double threshold = (rho_g + rho_l) / 2.0;
    double j0 = Ny / 2.0;
    double rho_growth = 0.0;

    for (int j = 0; j <= Ny - 2; j++) {
        double rho_curr = rho[Nx / 2][j];
        double rho_next = rho[Nx / 2][j + 1];

        if (rho_curr <= threshold && rho_next > threshold) {
            double alpha = (threshold - rho_curr) / (rho_next - rho_curr);
            double j_interface = j + alpha;
            rho_growth = j_interface - j0;  
            break;
        }
    }

    output_evolution("rho_growth", std::abs(rho_growth));
    std::cout << "Ampl rho_growth: " << std::abs(rho_growth) << std::endl;
}



// t*   bubble_position   spike_position
inline void output_fronts(double t_star,
                          double y_bubble,
                          double y_spike)
{
    // Файл откроется один раз и будет использоваться далее
    static std::ofstream fout("front_positions.txt");

    if (!fout.is_open()) {
        std::cerr << "Error: cannot open front_positions.txt\n";
        return;
    }

    // Заголовок только при первом вызе
    static bool header_written = false;
    if (!header_written) {
        fout << "# t_star\tbubble\tspike\n";
        header_written = true;
    }

    // Формат вывода
    fout << std::scientific << std::setprecision(10)
         << t_star   << "\t"
         << y_bubble << "\t"
         << y_spike  << "\n";

    fout.flush(); // чтобы данные сразу записывались на диск
}


inline void track_front_positions(double t_phys) {
    double threshold = (rho_g + rho_l) / 2.0;
    double j0        = Ny / 2.0;           // начальная позиция интерфейса
    double L         = (double)Nx;         // длина волны = ширина домена (1 мода)
    double At        = (rho_l - rho_g) / (rho_l + rho_g);
    double t_star    = t_phys * sqrt(gravity / L);

    // --- Bubble: x = 0 (центр домена) ---
    double y_bubble = 0.0;
    int i_bubble = 0;  // или Nx/2, зависит от того, где у тебя x=0
    for (int j = 0; j <= Ny - 2; j++) {
        double rho_curr = rho[i_bubble][j];
        double rho_next = rho[i_bubble][j + 1];
        if (rho_curr <= threshold && rho_next > threshold) {
            double alpha   = (threshold - rho_curr) / (rho_next - rho_curr);
            double j_iface = j + alpha;
            y_bubble = (j_iface - j0) / L;   // нормированная позиция
            break;
        }
    }

    // --- Spike: x = Lx/2 (край домена) ---
    double y_spike = 0.0;
    int i_spike = Nx / 2;  // или 0, если x=0 — это Nx/2
    for (int j = 0; j <= Ny - 2; j++) {
        double rho_curr = rho[i_spike][j];
        double rho_next = rho[i_spike][j + 1];
        if (rho_curr <= threshold && rho_next > threshold) {
            double alpha   = (threshold - rho_curr) / (rho_next - rho_curr);
            double j_iface = j + alpha;
            y_spike = (j_iface - j0) / L;    // будет отрицательным!
            break;
        }
    }

    // Вывод: t*  y_bubble/L  y_spike/L
    output_fronts(t_star, y_bubble, y_spike);
    std::cout << "t*=" << t_star
              << "  bubble=" << y_bubble
              << "  spike="  << y_spike << std::endl;
}

inline void amplitude_growth_rate_fft() {
    double j0 = Ny / 2.0;
    double threshold = (rho_g + rho_l) / 2.0;
    
    double sum_cos = 0.0;
    int count = 0;
    
    for (int i = 0; i < Nx; i++) {
        // Найти интерфейс в колонке i
        for (int j = 0; j <= Ny - 2; j++) {
            double rho_curr = rho[i][j];
            double rho_next = rho[i][j + 1];
            if (rho_curr <= threshold && rho_next > threshold) {
                double alpha = (threshold - rho_curr) / (rho_next - rho_curr);
                double j_interface = j + alpha;
                double displacement = j_interface - j0;
                
                // Проецируем на моду cos(2π·i/Nx)
                sum_cos += displacement * cos(2.0 * M_PI * i / Nx);
                count++;
                break;
            }
        }
    }
    
    // Амплитуда первой моды (множитель 2/Nx — стандартное DFT)
    double h = std::abs(2.0 * sum_cos / Nx);
    
    output_evolution("rho_growth", h);
    std::cout << "Ampl h(t): " << h << std::endl;
}


inline void total_pressure_evolution(){
    double sum_pressure = 0.0;
    for (int i = 0; i <= Nx - 1; i++) {
        for (int j = 0; j <= Ny - 1; j++) {
            sum_pressure += pressure[i][j];
        }
    }
    output_evolution("pressure", sum_pressure);
    
    // std::cout << "Total pressure: " << sum_pressure << std::endl;
}


inline void dump_all_fields(int step_time) {
    output_field(step_time, "u");
    output_field(step_time, "v");
    output_field(step_time, "rho");
    output_field(step_time, "temperature");
    output_field(step_time, "phi");
    output_field(step_time, "pressure");
    output_field(step_time, "surface_force_x");
    output_field(step_time, "surface_force_y");
    output_field(step_time, "total_force_x");
    output_field(step_time, "total_force_y");
    output_field(step_time, "body_force_x");
    output_field(step_time, "body_force_y");
    output_field(step_time, "f");
    output_field(step_time, "feq");
    output_field(step_time, "h");
    output_field(step_time, "heq");
    output_field(step_time, "g");
    output_field(step_time, "geq");
    output_field(step_time, "s_o_u");
    output_field(step_time, "s_o_u");
    output_field(step_time, "source_term_f");
    output_field(step_time, "source_term_g");
    output_field(step_time, "source_term_h");
    
}


inline void read_field(int step_time, string which_field) {
    ifstream filestr;
    string fileName = "res/" + which_field + "_" + to_string(step_time) + ".txt";

    filestr.open(fileName);
    if (!filestr.is_open()) {
        cout << "Error! Could not open file: " << fileName << endl;
        return;
    }

    int x, y;
    double value;
    
    if (which_field == "f" || which_field == "feq") {
        for (int i = 0; i < Nx; i++) {
            for (int j = 0; j < Ny; j++) {
                for (int k = 0; k < Nc; k++) {
                    if (filestr >> x >> y >> value) {
                        if (which_field == "f") f[x][y][k] = value;
                        else if (which_field == "feq") feq[x][y][k] = value;
                        else if (which_field == "s_o_u") s_o_u[x][y][k] = value;
                    }
                }
            }
        }
    } 
    else {
        for (int i = 0; i < Nx; i++) {
            for (int j = 0; j < Ny; j++) {
                if (filestr >> x >> y >> value) {
                    if (which_field == "u") u[x][y][0] = value;
                    else if (which_field == "v") u[x][y][1] = value;
                    else if (which_field == "temperature") temperature[x][y] = value;
                    else if (which_field == "rho") rho[x][y] = value;
                    else if (which_field == "phi") phi[x][y] = value;
                    else if (which_field == "pressure") pressure[x][y] = value;
                    else if (which_field == "total_force_x") total_force[x][y][0] = value;
                    else if (which_field == "total_force_y") total_force[x][y][1] = value;
                }
            }
        }
    }

    filestr.close();
    cout << "Successfully loaded: " << fileName << endl;
}


inline void read_all_fields(int step_time) {
    read_field(step_time, "u");
    read_field(step_time, "temperature");
    read_field(step_time, "v");
    read_field(step_time, "rho");
    read_field(step_time, "f_external_x");
    read_field(step_time, "f_external_y");
    read_field(step_time, "f");
    read_field(step_time, "feq");
    read_field(step_time, "s_o_u");
}


inline void output_velocity(int step_time){
    output_field(step_time, "u");
    output_field(step_time, "v");
    output_field(step_time, "pressure");
}


inline void output_point_v_below(string field){
    ofstream filestr;
    string fileName = "res/" + field + "v_below.txt";

    filestr.open(fileName, ios::app);
    
    filestr << u[Nx/2][Ny/4][1] << endl;

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}


inline void output_point_u_below(string field){
    ofstream filestr;
    string fileName = "res/" + field + "u_below.txt";

    filestr.open(fileName, ios::app);
    
    filestr << u[Nx/2][Ny/4][0] << endl;

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}


inline void output_point_v_up(string field){
    ofstream filestr;
    string fileName = "res/" + field + "v.txt";

    filestr.open(fileName, ios::app);
    
    filestr << u[Nx/2][3 * (Ny / 4)][1] << endl;

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}


inline void output_point_u_up(string field){
    ofstream filestr;
    string fileName = "res/" + field + "u.txt";

    filestr.open(fileName, ios::app);
    
    filestr << u[Nx/2][80][0] << endl;

    filestr.close();
    if (filestr.is_open()) cout << "The file has not been closed!" << endl;
}


inline double centerOfMass_Y() {
    double sum_phi  = 0.0;
    double sum_phiy = 0.0;
    for (int i = 0; i < Nx; i++) {
        for (int j = 0; j < Ny; j++) {
            sum_phi  += phi[i][j];
            sum_phiy += phi[i][j] * j;
        }
    }
    return (sum_phi > 1e-12) ? (sum_phiy / sum_phi) : 0.0;
}


void measureVelocity(int step, int measure_interval) {
    double y_cm = centerOfMass_Y();
    double U_LBM;
    if (y_cm_prev >= 0.0) {
        double dt_steps = step - step_prev;
        U_LBM    = (y_cm - y_cm_prev) / dt_steps;  // [lu/ts]

        // Перевод в физические единицы
        double U_phys = U_LBM * (CL / CT);  // [м/с]

        std::cout << "step=" << step
                  << "  y_cm="  << y_cm
                  << "  U_LBM=" << U_LBM   << " lu/ts"
                  << "  U_phys="<< U_phys  << " m/s"
                  << std::endl;
    }

    y_cm_prev = y_cm;
    step_prev = step;
    output_evolution("bubble_velocit", U_LBM);
}


inline void save_results(int step_time){
    
    total_mass_evolution();
    // kinetic_energy_evolution();
    // vel_sq_evolution();
    amplitude_growth_rate();
    // track_front_positions(step_time);

    // measureVelocity(step_time, 100);
    // amplitude_growth_rate_fft();
    // total_pressure_evolution();
    
    // output_point_u_below("below_");
    // output_point_u_up("up_");
    // output_point_v_up("up_");
    // output_point_v_below("below_");
    
    if(step_time % 1000   == 0){
        output_field(step_time, "rho");
        
    }
    
    // if ( (step_time < 50000    && step_time % 1000   == 0) ||
    //      (step_time >= 50000  && step_time < 200000 && step_time % 10000  == 0) ||
    //      (step_time >= 200000 && step_time % 100000 == 0) )
    // {
    //     output_velocity(step_time);
    //     output_field(step_time, "rho");
    //     output_field(step_time, "phi");
    //     output_field(step_time, "temperature");
    //     output_field(step_time, "surface_force_x");
    //     output_field(step_time, "surface_force_y");
    //     output_field(step_time, "total_force_x");
    //     output_field(step_time, "total_force_y");
    //     output_field(step_time, "d_dt_u_phi_x");
    //     output_field(step_time, "d_dt_u_phi_y");
    // }

    
    // if (step_time % 1 == 0) {
    //     dump_all_fields(step_time);
    // }
}
