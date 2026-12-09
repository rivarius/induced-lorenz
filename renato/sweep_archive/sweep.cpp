#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using Vec = std::array<double, 3>;

constexpr double sigma = 10.0, b = 0.1, h = 1.0;
constexpr double dr = 0.02, t_trans = 600.0, t_align = 150.0, tau = 1.0;
constexpr double tol_eq = 1.0e-6, y_diff_min = 1.0e-11;
constexpr int none = 99;
constexpr std::array<Vec, 3> seeds{{
    {2.5, 2.5, 59.0},
    {-2.5, -2.5, 59.0},
    {1.0, 1.0, 30.0}
}};

Vec field(const Vec& u, double r) {
    const auto [x, y, z] = u;
    return {sigma*(y-x), x*(r-z)-y, (z+h)*(x*y-b*z)};
}

Vec tangent_field(const Vec& u, const Vec& v, double r) {
    const auto [x, y, z] = u;
    const auto [vx, vy, vz] = v;
    return {sigma*(vy-vx), (r-z)*vx-vy-x*vz,
            (z+h)*(y*vx+x*vy) + (x*y-b*(2*z+h))*vz};
}

Vec advance(const Vec& u, const Vec& slope, double step) {
    return {u[0]+step*slope[0], u[1]+step*slope[1], u[2]+step*slope[2]};
}

template <bool tangent>
void rk4(Vec& u, Vec& v, double r, double dt) {
    const Vec k1 = field(u, r);
    const Vec u2 = advance(u, k1, dt/2);
    const Vec k2 = field(u2, r);
    const Vec u3 = advance(u, k2, dt/2);
    const Vec k3 = field(u3, r);
    const Vec u4 = advance(u, k3, dt);
    const Vec k4 = field(u4, r);
    if constexpr (tangent) {
        const Vec m1 = tangent_field(u, v, r);
        const Vec m2 = tangent_field(u2, advance(v, m1, dt/2), r);
        const Vec m3 = tangent_field(u3, advance(v, m2, dt/2), r);
        const Vec m4 = tangent_field(u4, advance(v, m3, dt), r);
        for (int i = 0; i < 3; ++i)
            v[i] += dt*(m1[i]+2*m2[i]+2*m3[i]+m4[i])/6;
    }
    for (int i = 0; i < 3; ++i)
        u[i] += dt*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6;
}

double norm_sq(const Vec& u) {
    return u[0]*u[0] + u[1]*u[1] + u[2]*u[2];
}

int nearby_equilibrium(const Vec& u, double r, double gamma) {
    if (norm_sq(u) <= tol_eq*tol_eq) return 0;
    if (r <= 1.0) return none;
    const int s = u[0] < 0 ? -1 : 1;
    const Vec offset{u[0]-s*gamma, u[1]-s*gamma, u[2]-(r-1)};
    return norm_sq(offset) <= tol_eq*tol_eq ? s : none;
}

struct Result {
    std::vector<double> maxima, minima;
    Vec final{};
    int eq = none;
    double lambda = std::numeric_limits<double>::quiet_NaN();
    double first_half = lambda, last_half = lambda;
    bool ok = false;
};

struct Config {
    double dt = 0.001;
    int observations = 150;
    int steps_per_unit = 1000;
};

Result integrate(double r, const Vec& seed, const Config& config, bool minima,
                 Vec v = {1.0, 0.5, 0.25}) {
    const int per_unit = config.steps_per_unit;
    const int start_align = static_cast<int>(t_trans-t_align)*per_unit;
    const int start_obs = static_cast<int>(t_trans)*per_unit;
    const int observation_steps = config.observations*per_unit;
    const int end = start_obs+observation_steps;
    const int tail = end-std::min(30, config.observations/2)*per_unit;
    const double gamma = std::sqrt(b*std::max(0.0, r-1));
    const double v_norm = std::sqrt(norm_sq(v));
    for (auto& component : v) component /= v_norm;
    Vec u = seed;
    double older = u[1], previous = u[1];
    double sum_first = 0, sum_last = 0;
    int eq = none;
    Result out;

    for (int step = 1; step <= end; ++step) {
        if (step <= start_align) rk4<false>(u, v, r, config.dt);
        else rk4<true>(u, v, r, config.dt);
        if (!std::isfinite(u[2]) || u[2]+h <= 0.0) return out;

        if (step > start_align && step % per_unit == 0) {
            const double magnitude = std::sqrt(norm_sq(v));
            if (!std::isfinite(magnitude) || magnitude <= 0) return out;
            const double gain = std::log(magnitude);
            if (step > start_obs) {
                if (step <= start_obs+observation_steps/2) sum_first += gain;
                else sum_last += gain;
            }
            for (auto& component : v) component /= magnitude;
        }

        if (step > start_obs+1) {
            const double left = previous-older, right = u[1]-previous;
            const bool peak = left > 0 && right <= 0;
            const bool trough = minima && left < 0 && right >= 0;
            if ((peak || trough) && std::abs(left)+std::abs(right) > y_diff_min) {
                const double vertex = previous + (left+right)*(left+right)/(8*(left-right));
                (peak ? out.maxima : out.minima).push_back(vertex);
            }
        }
        if (step == tail) eq = nearby_equilibrium(u, r, gamma);
        if (step > tail && eq != none && nearby_equilibrium(u, r, gamma) != eq)
            eq = none;

        older = previous;
        previous = u[1];
    }

    out.ok = true;
    out.final = u;
    out.eq = eq;
    out.lambda = (sum_first+sum_last)/config.observations;
    out.first_half = 2*sum_first/config.observations;
    out.last_half = 2*sum_last/config.observations;
    return out;
}

Result reflected(const Result& source) {
    Result out;
    out.maxima.reserve(source.minima.size());
    for (double minimum : source.minima) out.maxima.push_back(-minimum);
    out.final = {-source.final[0], -source.final[1], source.final[2]};
    out.eq = source.eq == none ? none : -source.eq;
    out.lambda = source.lambda;
    out.first_half = source.first_half;
    out.last_half = source.last_half;
    out.ok = source.ok;
    return out;
}

const char* status(const Result& result) {
    if (!result.ok) return "error_integracion";
    if (result.eq == 0) return "origen";
    if (result.eq == 1) return "equilibrio_positivo";
    if (result.eq == -1) return "equilibrio_negativo";
    return result.maxima.empty() ? "sin_maximo_observado" : "maximos_observados";
}

int grid_index(double r) {
    if (!std::isfinite(r) || r < 0 || r > 100)
        throw std::runtime_error("Los extremos de r deben estar en [0,100].");
    const auto index = std::lround(r/dr);
    if (std::abs(index*dr-r) > 1.0e-9)
        throw std::runtime_error("Los extremos de r deben pertenecer a la malla de paso 0.02.");
    return static_cast<int>(index);
}

int main(int argc, char** argv) try {
    if (argc != 1 && argc != 2 && argc != 4 && argc != 5 && argc != 6 && argc != 7) {
        std::cerr << "Uso: sweep [directorio [r_inicial r_final [dt [T_obs [independiente]]]]]\n";
        return 2;
    }
    const std::filesystem::path directory = argc >= 2 ? argv[1] : "datos";
    const int first = argc >= 4 ? grid_index(std::stod(argv[2])) : 0;
    const int last = argc >= 4 ? grid_index(std::stod(argv[3])) : 5000;
    if (first > last) throw std::runtime_error("El extremo inicial de r supera el final.");
    Config config;
    if (argc >= 5) config.dt = std::stod(argv[4]);
    if (argc >= 6) config.observations = std::stoi(argv[5]);
    if (!std::isfinite(config.dt) || config.dt < 0.00001 || config.dt > 1)
        throw std::runtime_error("Paso temporal fuera del rango admitido por el programa.");
    config.steps_per_unit = static_cast<int>(std::lround(1/config.dt));
    if (std::abs(config.dt*config.steps_per_unit-1) > 1.0e-10)
        throw std::runtime_error("El paso temporal debe dividir una unidad de tiempo.");
    if (config.observations <= 0 || config.observations % 2 ||
        config.observations > std::numeric_limits<int>::max()/config.steps_per_unit-t_trans)
        throw std::runtime_error("T_obs debe ser un entero par positivo dentro del rango del programa.");
    const bool independent_ci2 = argc == 7;
    if (independent_ci2 && std::string(argv[6]) != "independiente")
        throw std::runtime_error("El último argumento opcional es independiente.");

    std::filesystem::create_directories(directory);
    std::vector<std::array<Result, 3>> sweep(last-first+1);
    std::cerr << "Barrido de " << sweep.size() << " valores de r, dt=" << config.dt << '\n';
    #pragma omp parallel for schedule(dynamic, 4)
    for (int j = first; j <= last; ++j) {
        auto& runs = sweep[j-first];
        const double r = j*dr;
        runs[0] = integrate(r, seeds[0], config, !independent_ci2);
        runs[1] = independent_ci2
            ? integrate(r, seeds[1], config, false, {-1.0, -0.5, 0.25})
            : reflected(runs[0]);
        runs[2] = integrate(r, seeds[2], config, false);
    }

    std::ofstream initial(directory/"CIs.dat");
    std::ofstream lyapunov(directory/"lyapunov_max.csv");
    std::ofstream states(directory/"estado.csv");
    std::ofstream decays(directory/"maximos_en_convergencia.csv");
    std::ofstream metadata(directory/"configuracion.json");
    std::array<std::ofstream, 3> diagram{
        std::ofstream(directory/"CI1.dat"),
        std::ofstream(directory/"CI2.dat"),
        std::ofstream(directory/"CI3.dat")
    };
    initial.exceptions(std::ios::failbit | std::ios::badbit);
    lyapunov.exceptions(std::ios::failbit | std::ios::badbit);
    states.exceptions(std::ios::failbit | std::ios::badbit);
    decays.exceptions(std::ios::failbit | std::ios::badbit);
    metadata.exceptions(std::ios::failbit | std::ios::badbit);
    for (auto& stream : diagram) stream.exceptions(std::ios::failbit | std::ios::badbit);

    for (const auto& seed : seeds)
        initial << seed[0] << ' ' << seed[1] << ' ' << seed[2] << '\n';

    metadata << std::setprecision(15)
             << "{\n  \"sigma\": " << sigma << ",\n  \"b\": " << b << ",\n  \"h\": " << h
             << ",\n  \"r_min\": " << first*dr << ",\n  \"r_max\": " << last*dr << ",\n  \"dr\": " << dr
             << ",\n  \"dt\": " << config.dt << ",\n  \"t_trans\": " << t_trans
             << ",\n  \"t_obs\": " << config.observations << ",\n  \"t_int\": " << t_trans+config.observations
             << ",\n  \"t_align\": " << t_align << ",\n  \"tau_ren\": " << tau
             << ",\n  \"tol_eq\": " << tol_eq << ",\n  \"t_confirm_eq\": " << std::min(30, config.observations/2)
             << ",\n  \"umbral_diferencia_extremo\": " << y_diff_min
             << ",\n  \"ci2_por_simetria\": " << (independent_ci2 ? "false" : "true")
             << ",\n  \"metodo\": \"RK4\"\n}\n";
    lyapunov << "r,lambda_CI1,lambda_CI2,lambda_CI3\n";
    decays << "r,ci,y_max\n";
    states << "r,ci,estado,puntos_diagrama,maximos_detectados,x_final,y_final,z_final,lambda_mitad_1,lambda_mitad_2\n";

    std::array<std::size_t, 3> count{};
    int failures = 0;
    for (int j = first; j <= last; ++j) {
        const double r = j*dr;
        const auto& runs = sweep[j-first];
        lyapunov << std::fixed << std::setprecision(2) << r << std::defaultfloat << std::setprecision(15);
        for (const auto& run : runs) lyapunov << ',' << run.lambda;
        lyapunov << '\n';

        for (int i = 0; i < 3; ++i) {
            const auto& run = runs[i];
            auto& stream = diagram[i];
            std::size_t points = 0;
            if (run.ok) {
                auto write = [&](double value) {
                    stream << std::fixed << std::setprecision(2) << r << ' '
                           << std::defaultfloat << std::setprecision(15) << value << '\n';
                    ++points;
                };
                if (run.eq == none) {
                    for (const double peak : run.maxima) write(peak);
                } else {
                    write(run.eq*std::sqrt(b*std::max(0.0, r-1)));
                    for (const double peak : run.maxima)
                        decays << std::fixed << std::setprecision(2) << r << ',' << i+1 << ','
                               << std::defaultfloat << std::setprecision(15) << peak << '\n';
                }
            } else {
                ++failures;
            }
            count[i] += points;
            states << std::fixed << std::setprecision(2) << r << ',' << i+1 << ',' << status(run)
                   << ',' << points << ',' << run.maxima.size() << std::defaultfloat << std::setprecision(15);
            for (double coord : run.final) {
                if (run.ok) states << ',' << coord;
                else states << ",nan";
            }
            states << ',' << run.first_half << ',' << run.last_half << '\n';
        }
    }
    initial.close();
    lyapunov.close();
    states.close();
    decays.close();
    metadata.close();
    for (auto& stream : diagram) stream.close();
    std::cerr << "Puntos CI1, CI2, CI3: " << count[0] << ", " << count[1] << ", " << count[2]
              << ". Fallas de integración: " << failures << '\n';
    return failures ? 1 : 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 2;
}
