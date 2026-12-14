#include <iostream>
#include <vector>
#include <array>
#include <cmath>
#include <fstream>
#include <cstddef>
#include <string>
#include <stdexcept>
#include <iomanip>
#include "json.hpp"

template <size_t N>
struct State{
    std::array<double, 2 * N> data{};

    State<N> operator+(const State<N>& other) const{
        State<N> result;
        for (size_t i = 0; i < 2 * N; ++i){
            result.data[i] = data[i] + other.data[i];
        }
        return result;
    }

    State<N> operator-(const State<N>& other) const{
        State<N> result;
        for (size_t i = 0; i < 2 * N; ++i){
            result.data[i] = data[i] - other.data[i];
        }
        return result;
    }

    State<N> operator*(const double scalar) const{
        State<N> result;
        for (size_t i = 0; i < 2 * N; ++i){
            result.data[i] = scalar * data[i];
        }
        return result;
    }

    State<N> operator/(const double scalar) const{
        State<N> result;
        for (size_t i = 0; i < 2 * N; ++i){
            result.data[i] = data[i] / scalar;
        }
        return result;
    }

    State<N>& operator+=(const State<N>& other){
        for (size_t i = 0; i < 2 * N; ++i){
            data[i] += other.data[i];
        }
        return *this;
    }

    State<N>& operator-=(const State<N>& other){
        for (size_t i = 0; i < 2 * N; ++i){
            data[i] -= other.data[i];
        }
        return *this;
    }

    double& operator[](size_t i){
        return data[i];
    }

    const double& operator[](size_t i) const{
        return data[i];
    }

    double q(size_t i) const{
        return data[2 * i];
    }

    double v(size_t i) const{
        return data[2 * i + 1];
    }

};

template <std::size_t N>
struct Record {
    double t;
    State<N> state;
    double E;
};

struct MathPendulum {
    double omega_0;
    double gamma;
    double Omega;
    double F_0;

    State<1> operator()(const State<1>& vec, double t) const{
        double x = vec[0];
        double v = vec[1];
        double a = - omega_0 * omega_0 * x - 2 * gamma * v + F_0 * std::cos(Omega * t);
        return State<1>{v, a};
    }

    double energy(const State<1>& vec) const{
        double x = vec[0];
        double v = vec[1];
        return v * v / 2 + omega_0 * omega_0 * x * x / 2;
    }
};

struct PhysPendulum {
    double omega_0;
    double gamma;
    double Omega;
    double F_0;

    State<1> operator()(const State<1>& vec, double t) const{
        double x = vec[0];
        double v = vec[1];
        double a = - omega_0 * omega_0 * std::sin(x) - 2 * gamma * v;
        if (std::cos(Omega * t) > 0){
            a = - omega_0 * omega_0 * std::sin(x) - 2 * gamma * v + F_0;
        }
        return State<1>{v, a};
    }

    double energy(const State<1>& vec) const{
        double x = vec[0];
        double v = vec[1];
        return v * v / 2 + omega_0 * omega_0 * (1 - std::cos(x));
    }
};

struct KapitzaPendulum {
    double g;
    double a;
    double nu;

    State<1> operator()(const State<1>& vec, double t) const{
        double x = vec[0];
        double v = vec[1];
        double acc = - (a * nu * nu * std::cos(nu * t) + g) * std::sin(x);
        return State<1>{v, acc};
    }

    double energy(const State<1>& vec) const{
        double x = vec[0];
        double v = vec[1];
        return v * v / 2 + g * (1 - std::cos(x));
    }
};

struct DoublePendulum {
    double m_1;
    double L_1;
    double m_2;
    double L_2;
    double g;

    State<2> operator()(const State<2>& vec, double t) const{
        double x1 = vec[0];
        double v1 = vec[1];
        double x2 = vec[2];
        double v2 = vec[3];
        double denominator = 2 * m_1 + m_2 - m_2 * std::cos(2 * (x1 - x2));
        double a1 = (-m_2 * g * std::sin(x1 - 2 * x2) - (2 * m_1 + m_2) * g * std::sin(x1) - 2 * m_2 * std::sin(x1 - x2) * (L_2 * v2 * v2 + L_1 * v1 * v1 * std::cos(x1 - x2))) / (L_1 * denominator);
        double a2 = (2 * std::sin(x1 - x2) * ((m_1 + m_2) * (L_1 * v1 * v1 + g * std::cos(x1)) + m_2 * L_2 * v2 * v2 * std::cos(x1 - x2))) / (L_2 * denominator);
        return State<2>{v1, a1, v2, a2};
    }

    double energy(const State<2>& vec) const{
        double x1 = vec[0];
        double v1 = vec[1];
        double x2 = vec[2];
        double v2 = vec[3];
        double K = (m_1 + m_2) * v1 * v1 * L_1 * L_1 / 2 + m_2 * v2 * v2 * L_2 * L_2 / 2 + m_2 * L_1 * L_2 * v1 * v2 * std::cos(x1 - x2);
        double U = m_1 * g * (L_1 - L_1 * std::cos(x1)) + m_2 * g * (L_1 + L_2 - L_1 * std::cos(x1) - L_2 * std::cos(x2));
        return K + U;
    }

};

template <typename S, typename F>
S euler_scheme(const S& vec, const F& f, double t, double dt){
    return vec + f(vec, t) * dt;
}

template <typename S, typename F>
S heun_scheme(const S& vec, const F& f, double t, double dt){
    S predict = vec + f(vec, t) * dt;
    return vec + (f(vec, t) + f(predict, t + dt)) * dt / 2;
}

template <typename S, typename F>
S rk4_scheme(const S& vec, const F& f, double t, double dt){
    S k_1, k_2, k_3, k_4;
    k_1 = f(vec, t);
    k_2 = f(vec + k_1 * dt / 2, t + dt / 2);
    k_3 = f(vec + k_2 * dt / 2, t + dt / 2);
    k_4 = f(vec + k_3 * dt, t + dt);
    return vec + (k_1 + k_2 * 2 + k_3 * 2 + k_4) * dt / 6;
}

template <std::size_t N>
void write_buffer(std::ofstream& file, const std::string& file_type, const std::vector<Record<N>>& buffer, int count){
    for (int k = 0; k < count; ++k){
        if (file_type == ".csv"){
            file << buffer[k].t;
            for (std::size_t i = 0; i < 2 * N; ++i){
                file << "," << buffer[k].state[i];
            }
            file << "," << buffer[k].E << "\n";
        }else if (file_type == ".bin"){
            std::array<double, 2 * N + 2> record;
            record[0] = buffer[k].t;
            for (std::size_t i = 0; i < 2 * N; ++i){
                record[i + 1] = buffer[k].state[i];
            }
            record[2 * N + 1] = buffer[k].E;
            file.write(reinterpret_cast<const char*>(record.data()), record.size() * sizeof(double));
        }
    }
}

template <std::size_t N, typename F, typename Solver>
void simulate(State<N> current, const F& system, Solver step, std::ofstream& file, const std::string& file_type, double t_0, double dt, double dt_output){
    if (file_type == ".csv"){
        file << "t";
        for (std::size_t i = 0; i < N; ++i){
            file << ",q_" << i + 1 << ",v_" << i + 1;
        }
        file << ",E\n";
    }
    int frames = t_0 / dt;
    int output = dt_output / dt;
    const int BUFFER_SIZE = 1000;
    std::vector<Record<N>> buffer(BUFFER_SIZE);
    int j = 0;
    for (int i = 0; i < frames; ++i){
        double t = dt * i;
        if (i % output == 0){
            buffer[j] = {t, current, system.energy(current)};
            ++j;
            if (j == BUFFER_SIZE){
                write_buffer(file, file_type, buffer, j);
                j = 0;
            }
        }
        current = step(current, system, t, dt);
    }
    write_buffer(file, file_type, buffer, j);
}

template <std::size_t N, typename F>
void run_simulation(State<N> current, const F& system, const std::string& solver_type, std::ofstream& file, const std::string& file_type, double t_0, double dt, double dt_output){
    if (solver_type == "euler"){
        simulate(current, system, euler_scheme<State<N>, F>, file, file_type, t_0, dt, dt_output);
    }else if (solver_type == "heun"){
        simulate(current, system, heun_scheme<State<N>, F>, file, file_type, t_0, dt, dt_output);
    }else if (solver_type == "rk4"){
        simulate(current, system, rk4_scheme<State<N>, F>, file, file_type, t_0, dt, dt_output);
    } 
}

using json = nlohmann::json;

int main(int argc, char* argv[]){
    std::ifstream config_file(argv[1]);
    json config;
    config_file >> config;
    config_file.close();
    
    double t_0 = config["t_0"]; // общее время
    double dt = config["dt"]; // шаг расчетов, не меньше 0.01
    double dt_output = config["dt_output"]; // шаг записи

    std::string file_name = config["output_filename"];
    std::string solver_type = config["solver_type"];
    std::string system_type = config["system_type"];

    double q_1_0 = config["q_1_0"];
    double v_1_0 = config["v_1_0"];

    std::string file_type = file_name.substr(file_name.rfind('.'));
    std::ofstream file;
    if (file_type == ".bin"){
        file.open(file_name, std::ios::binary);
    }else if (file_type == ".csv"){
        file.open(file_name);
        file << std::fixed << std::setprecision(20);
    }

    if (system_type == "math"){
        double omega_0 = config["omega_0"];
        double gamma = config["gamma"];
        double Omega = config["Omega"];
        double F_0 = config["F_0"];
        MathPendulum pendulum{omega_0, gamma, Omega, F_0};
        State<1> current{q_1_0, v_1_0};
        run_simulation(current, pendulum, solver_type, file, file_type, t_0, dt, dt_output);

    }else if (system_type == "phys"){
        double omega_0 = config["omega_0"];
        double gamma = config["gamma"];
        double Omega = config["Omega"];
        double F_0 = config["F_0"];
        PhysPendulum pendulum{omega_0, gamma, Omega, F_0};
        State<1> current{q_1_0, v_1_0};
        run_simulation(current, pendulum, solver_type, file, file_type, t_0, dt, dt_output);
    
    }else if (system_type == "kapitza"){
        double g = config["g"];
        double a = config["a"];
        double nu = config["nu"];
        KapitzaPendulum pendulum{g, a, nu};
        State<1> current{q_1_0, v_1_0};
        run_simulation(current, pendulum, solver_type, file, file_type, t_0, dt, dt_output);

    }else if (system_type == "double"){
        double q_2_0 = config["q_2_0"];
        double v_2_0 = config["v_2_0"];
        double m_1 = config["m_1"];
        double m_2 = config["m_2"];
        double L_1 = config["L_1"];
        double L_2 = config["L_2"];
        double g = config["g"];
        DoublePendulum pendulum{m_1, L_1, m_2, L_2, g};
        State<2> current{q_1_0, v_1_0, q_2_0, v_2_0};
        run_simulation(current, pendulum, solver_type, file, file_type, t_0, dt, dt_output);

    file.close();
    }
}
