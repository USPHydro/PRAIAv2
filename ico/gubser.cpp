#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// Standalone generator for Gubser-flow initial conditions and benchmarks.
//
// Build:
//   g++ -std=c++17 -O3 -fopenmp -o gubser gubser.cpp
//
// Run:
//   ./gubser [config.cfg]
//
// The config file follows the PRAIA convention:
//   key = value   # comments are allowed

namespace {

constexpr int kDim = 4;
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kHbarC = 0.19732698038773107; // GeV fm
constexpr double kAlphaEm = 0.0072973525643;
constexpr double kMu0 = 4.0 * kPi * kAlphaEm;

using Vec4 = std::array<double, kDim>;
using Mat4 = std::array<std::array<double, kDim>, kDim>;

std::string trim(std::string text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return "";
    const auto last = text.find_last_not_of(" \t\r\n");
    return text.substr(first, last - first + 1);
}

std::map<std::string, std::string> read_config_file(const std::string& path) {
    std::map<std::string, std::string> values;
    if (path.empty()) return values;

    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Could not open config file: " + path);
    }

    std::string line;
    while (std::getline(input, line)) {
        const auto comment = line.find('#');
        if (comment != std::string::npos) line = line.substr(0, comment);
        line = trim(line);
        if (line.empty()) continue;

        const auto equals = line.find('=');
        if (equals == std::string::npos) continue;

        const std::string key = trim(line.substr(0, equals));
        const std::string value = trim(line.substr(equals + 1));
        if (!key.empty() && !value.empty()) values[key] = value;
    }
    return values;
}

struct Config {
    double xmin = -4.0;
    double xmax = 4.0;
    double ymin = -4.0;
    double ymax = 4.0;
    int nx = 201;
    int ny = 201;
    double grid_offset = 1.0e-5; // preserves the old generator's singularity avoidance

    double initial_time = 1.0;
    double final_time = 4.9;
    double time_step = 0.1;
    int save_evolution_step = 1;
    double surface_initial_time = 1.0;
    double surface_final_time = 4.9;
    double surface_time_step = 0.01;

    double q = 1.0;
    double rho_max = 5.0;
    int n_rho = 2001;
    double radial_max = 6.0;

    double energy_density_max = 8.0; // GeV/fm^3 at tau=1/q, r=0
    double eta_over_s = 0.2;
    double zeta_over_s = 0.0;
    double initial_bulk = 0.0;
    double initial_pi11 = 0.0;
    double initial_pi12 = 0.0;
    double initial_pi13 = 0.0;
    double initial_pi22 = 0.0;
    double initial_pi23 = 0.0;
    double initial_charge_density = 50.0;

    double em_a = 4.0; // Fhat^{theta rho} = a sin(theta)/cosh^2(rho)
    double em_b = 1.0; // Ghat^{eta rho} = b/cosh^2(rho)
    int legacy_rk_midpoint = 1; // old code advanced rho at the midpoint, but not the state itself
    int legacy_profile_average = 1; // old code used 0.5*(finder + finder+1), not linear interpolation
    int legacy_radial_average = 1; // old code also averaged transformed points on a radial grid

    int switching = 1; // 0: off, 1: T_sw, 2: e_sw
    double tsw = 0.05; // GeV
    double esw = 0.5;  // GeV/fm^3
    int write_cartesian_surface = 1;
    int write_radial_surface = 1;
    int write_tau_r_surface = 1;
    int write_rho_theta_surface = 1;
    double surface_radial_step = 0.002;
    double surface_theta_step = 0.001;

    std::string output_dir = "ico_gubser";
    std::string surface_path = "ico_gubser/surface.dat";
    std::string radial_surface_path = "ico_gubser/surface_radial.dat";
    std::string tau_r_surface_path = "ico_gubser/surface_tau_r.dat";
    std::string rho_theta_surface_path = "ico_gubser/surface_rho_theta.dat";

    static Config from_file(const std::string& path) {
        Config cfg;
        const auto values = read_config_file(path);

        auto get_int = [&](const std::string& key, int current) {
            const auto it = values.find(key);
            return it == values.end() ? current : std::stoi(it->second);
        };
        auto get_double = [&](const std::string& key, double current) {
            const auto it = values.find(key);
            return it == values.end() ? current : std::stod(it->second);
        };
        auto get_string = [&](const std::string& key, const std::string& current) {
            const auto it = values.find(key);
            return it == values.end() ? current : it->second;
        };

        cfg.xmin = get_double("xmin", get_double("x_min", cfg.xmin));
        cfg.xmax = get_double("xmax", get_double("x_max", cfg.xmax));
        cfg.ymin = get_double("ymin", get_double("y_min", cfg.ymin));
        cfg.ymax = get_double("ymax", get_double("y_max", cfg.ymax));
        cfg.nx = get_int("nx", get_int("n_x", get_int("npoints_x", cfg.nx)));
        cfg.ny = get_int("ny", get_int("n_y", get_int("npoints_y", cfg.ny)));
        cfg.grid_offset = get_double("grid_offset", cfg.grid_offset);

        cfg.initial_time = get_double("initial_time", cfg.initial_time);
        cfg.final_time = get_double("final_time", cfg.final_time);
        cfg.time_step = get_double("time_step", cfg.time_step);
        cfg.save_evolution_step = get_int("save_evolution_step", cfg.save_evolution_step);
        cfg.surface_initial_time = get_double("surface_initial_time",
            get_double("surface_tau_min", cfg.surface_initial_time));
        cfg.surface_final_time = get_double("surface_final_time",
            get_double("surface_tau_max", cfg.surface_final_time));
        cfg.surface_time_step = get_double("surface_time_step", cfg.surface_time_step);

        cfg.q = get_double("q", cfg.q);
        cfg.rho_max = get_double("rho_max", cfg.rho_max);
        cfg.n_rho = get_int("n_rho", cfg.n_rho);
        cfg.radial_max = get_double("radial_max", cfg.radial_max);

        cfg.energy_density_max = get_double("energy_density_max",
            get_double("energy_density_peak", cfg.energy_density_max));
        cfg.eta_over_s = get_double("eta_over_s", get_double("etas", cfg.eta_over_s));
        cfg.zeta_over_s = get_double("zeta_over_s", get_double("zetas", cfg.zeta_over_s));
        cfg.initial_bulk = get_double("initial_bulk", cfg.initial_bulk);
        cfg.initial_pi11 = get_double("initial_pi11", cfg.initial_pi11);
        cfg.initial_pi12 = get_double("initial_pi12", cfg.initial_pi12);
        cfg.initial_pi13 = get_double("initial_pi13", cfg.initial_pi13);
        cfg.initial_pi22 = get_double("initial_pi22", cfg.initial_pi22);
        cfg.initial_pi23 = get_double("initial_pi23", cfg.initial_pi23);
        cfg.initial_charge_density = get_double("initial_charge_density", cfg.initial_charge_density);

        cfg.em_a = get_double("em_a", cfg.em_a);
        cfg.em_b = get_double("em_b", cfg.em_b);
        cfg.legacy_rk_midpoint = get_int("legacy_rk_midpoint", cfg.legacy_rk_midpoint);
        cfg.legacy_profile_average = get_int("legacy_profile_average", cfg.legacy_profile_average);
        cfg.legacy_radial_average = get_int("legacy_radial_average", cfg.legacy_radial_average);

        cfg.switching = get_int("switching", cfg.switching);
        cfg.tsw = get_double("tsw", cfg.tsw);
        cfg.esw = get_double("esw", cfg.esw);
        cfg.write_cartesian_surface = get_int("write_cartesian_surface", cfg.write_cartesian_surface);
        cfg.write_radial_surface = get_int("write_radial_surface", cfg.write_radial_surface);
        cfg.write_tau_r_surface = get_int("write_tau_r_surface", cfg.write_tau_r_surface);
        cfg.write_rho_theta_surface = get_int("write_rho_theta_surface", cfg.write_rho_theta_surface);
        cfg.surface_radial_step = get_double("surface_radial_step", cfg.surface_radial_step);
        cfg.surface_theta_step = get_double("surface_theta_step", cfg.surface_theta_step);

        cfg.output_dir = get_string("output_dir", cfg.output_dir);
        cfg.output_dir = get_string("ico_output_dir", cfg.output_dir);
        cfg.surface_path = get_string("surface_path", cfg.surface_path);
        cfg.radial_surface_path = get_string("radial_surface_path", cfg.radial_surface_path);
        cfg.tau_r_surface_path = get_string("tau_r_surface_path", cfg.tau_r_surface_path);
        cfg.rho_theta_surface_path = get_string("rho_theta_surface_path", cfg.rho_theta_surface_path);

        if (cfg.nx < 2 || cfg.ny < 2) throw std::runtime_error("nx and ny must be >= 2");
        if (cfg.n_rho < 3) throw std::runtime_error("n_rho must be >= 3");
        if (cfg.time_step <= 0.0) throw std::runtime_error("time_step must be positive");
        if (cfg.surface_time_step <= 0.0) cfg.surface_time_step = cfg.time_step;
        if (cfg.surface_radial_step <= 0.0) cfg.surface_radial_step = cfg.radial_max / 2000.0;
        if (cfg.surface_theta_step <= 0.0) cfg.surface_theta_step = 0.001;
        if (cfg.final_time < cfg.initial_time) throw std::runtime_error("final_time < initial_time");
        if (cfg.surface_final_time < cfg.surface_initial_time) {
            throw std::runtime_error("surface_final_time < surface_initial_time");
        }
        if (cfg.save_evolution_step < 1) cfg.save_evolution_step = 1;
        if (cfg.rho_max <= 0.0) throw std::runtime_error("rho_max must be positive");
        return cfg;
    }
};

double eos_degeneracy() {
    return 2.0 * (3.0 * 3.0 - 1.0) + 7.0 * 3.0 * 2.5 / 2.0;
}

double p0_eos() {
    return eos_degeneracy() * kPi * kPi / 90.0;
}

double temperature_from_energy_fm(double energy_fm4) {
    return std::pow(std::max(energy_fm4, 0.0) / (3.0 * p0_eos()), 0.25);
}

struct HydroState {
    double rho = 0.0;
    double energy = 0.0; // fm^-4
    double charge = 0.0;
    double bulk = 0.0;
    Vec4 u = {1.0, 0.0, 0.0, 0.0};
    Vec4 q = {0.0, 0.0, 0.0, 0.0};
    Vec4 e = {0.0, 0.0, 0.0, 0.0};
    Vec4 b = {0.0, 0.0, 0.0, 0.0};
    Mat4 pi = {};
};

struct HydroDerivative {
    double energy = 0.0;
    double charge = 0.0;
    double bulk = 0.0;
    Vec4 q = {};
    Vec4 b = {};
    Mat4 pi = {};
};

HydroState add_scaled(const HydroState& y, const HydroDerivative& k, double drho) {
    HydroState out = y;
    out.rho += drho;
    out.energy += drho * k.energy;
    out.charge += drho * k.charge;
    out.bulk += drho * k.bulk;
    for (int mu = 0; mu < kDim; ++mu) {
        out.q[mu] += drho * k.q[mu];
        out.b[mu] += drho * k.b[mu];
        for (int nu = 0; nu < kDim; ++nu) {
            out.pi[mu][nu] += drho * k.pi[mu][nu];
        }
    }
    return out;
}

void enforce_tracelessness(HydroState& y) {
    y.pi[3][3] = -y.pi[1][1] - y.pi[2][2];
}

HydroDerivative derivative(const HydroState& y, const Config& cfg) {
    HydroDerivative k;
    const double p0 = p0_eos();
    const double eta = cfg.eta_over_s * std::pow(3.0 * p0, 0.25)
        * std::pow(std::max(y.energy, 1e-300), 0.75) * 4.0 / 3.0;
    const double zeta = cfg.zeta_over_s;
    const double tau_pi = std::abs(cfg.eta_over_s) > 0.0 ? eta * 5.0 / (4.0 * y.energy / 3.0) : 1.0;
    const double tau_bulk = 1.0;
    const double tau_q = 4.0 / temperature_from_energy_fm(y.energy);
    const double delta_bulk_bulk = tau_bulk * 2.0 / 3.0;
    const double delta_pi_pi = tau_pi * 4.0 / 3.0;
    const double delta_q_q = tau_q;
    const double expansion = 2.0 * std::tanh(y.rho);

    k.energy = -4.0 * y.energy * expansion / 3.0 - (y.pi[3][3] / 2.0) * expansion;
    k.charge = -y.charge * expansion;
    k.bulk = -y.bulk / tau_bulk - (zeta / tau_bulk + delta_bulk_bulk * y.bulk / tau_bulk) * expansion;

    k.q[1] = -y.q[1] / tau_q - (delta_q_q * y.q[1] / tau_q) * expansion - y.q[1] * std::tanh(y.rho);
    k.q[2] = -y.q[2] / tau_q - (delta_q_q * y.q[2] / tau_q) * expansion - y.q[2] * std::tanh(y.rho);
    k.q[3] = -y.q[3] / tau_q - (delta_q_q * y.q[3] / tau_q) * expansion;
    k.b[3] = -2.0 * y.b[3] * std::tanh(y.rho);

    k.pi[1][1] = -y.pi[1][1] / tau_pi
        + (eta / (3.0 * tau_pi) - delta_pi_pi * y.pi[1][1] / tau_pi) * expansion;
    k.pi[2][2] = -y.pi[2][2] / tau_pi
        + (eta / (3.0 * tau_pi) - delta_pi_pi * y.pi[2][2] / tau_pi) * expansion;
    k.pi[3][3] = -y.pi[3][3] / tau_pi
        - (2.0 * eta / (3.0 * tau_pi) + delta_pi_pi * y.pi[3][3] / tau_pi) * expansion;
    return k;
}

HydroState rk2_step(const HydroState& y, double drho, const Config& cfg) {
    HydroState midpoint = y;
    if (cfg.legacy_rk_midpoint == 0) {
        const HydroDerivative k1 = derivative(y, cfg);
        midpoint = add_scaled(y, k1, 0.5 * drho);
    } else {
        midpoint.rho += 0.5 * drho;
    }
    enforce_tracelessness(midpoint);
    const HydroDerivative k2 = derivative(midpoint, cfg);
    HydroState out = add_scaled(y, k2, drho);
    enforce_tracelessness(out);
    return out;
}

std::vector<HydroState> solve_hydro_profile(const Config& cfg) {
    const int center = (cfg.n_rho - 1) / 2;
    const double drho = 2.0 * cfg.rho_max / static_cast<double>(cfg.n_rho - 1);
    std::vector<HydroState> profile(cfg.n_rho);

    HydroState initial;
    initial.rho = 0.0;
    initial.energy = cfg.energy_density_max / kHbarC;
    initial.charge = cfg.initial_charge_density;
    initial.bulk = cfg.initial_bulk;
    initial.pi[1][1] = cfg.initial_pi11;
    initial.pi[1][2] = cfg.initial_pi12;
    initial.pi[1][3] = cfg.initial_pi13;
    initial.pi[2][2] = cfg.initial_pi22;
    initial.pi[2][3] = cfg.initial_pi23;
    enforce_tracelessness(initial);
    profile[center] = initial;

    for (int i = center + 1; i < cfg.n_rho; ++i) {
        profile[i] = rk2_step(profile[i - 1], drho, cfg);
        profile[i].rho = -cfg.rho_max + i * drho;
    }
    for (int i = center - 1; i >= 0; --i) {
        profile[i] = rk2_step(profile[i + 1], -drho, cfg);
        profile[i].rho = -cfg.rho_max + i * drho;
    }
    return profile;
}

HydroState interpolate_profile(const std::vector<HydroState>& profile, double rho, const Config& cfg) {
    const double drho = 2.0 * cfg.rho_max / static_cast<double>(cfg.n_rho - 1);
    const double position = (rho + cfg.rho_max) / drho;
    const int i0 = std::clamp(static_cast<int>(std::floor(position)), 0, cfg.n_rho - 2);
    const double w = cfg.legacy_profile_average != 0
        ? 0.5
        : std::clamp(position - i0, 0.0, 1.0);

    const HydroState& a = profile[i0];
    const HydroState& b = profile[i0 + 1];
    HydroState out;
    out.rho = rho;
    out.energy = (1.0 - w) * a.energy + w * b.energy;
    out.charge = (1.0 - w) * a.charge + w * b.charge;
    out.bulk = (1.0 - w) * a.bulk + w * b.bulk;
    for (int mu = 0; mu < kDim; ++mu) {
        out.u[mu] = (1.0 - w) * a.u[mu] + w * b.u[mu];
        out.q[mu] = (1.0 - w) * a.q[mu] + w * b.q[mu];
        out.e[mu] = (1.0 - w) * a.e[mu] + w * b.e[mu];
        out.b[mu] = (1.0 - w) * a.b[mu] + w * b.b[mu];
        for (int nu = 0; nu < kDim; ++nu) {
            out.pi[mu][nu] = (1.0 - w) * a.pi[mu][nu] + w * b.pi[mu][nu];
        }
    }
    return out;
}

struct PointData {
    double tau = 0.0;
    double x = 0.0;
    double y = 0.0;
    double eta_s = 0.0;
    double ux = 0.0;
    double uy = 0.0;
    double uz = 0.0;
    double energy = 0.0; // fm^-4, PRAIA convention used by old generator
    double temperature = 0.0; // GeV
    double bulk = 0.0;
    double pi11 = 0.0;
    double pi12 = 0.0;
    double pi22 = 0.0;
    double pi13 = 0.0;
    double pi23 = 0.0;
    double pi33 = 0.0;
    double charge = 0.0;
    double ex = 0.0;
    double ey = 0.0;
    double eeta = 0.0;
    double bx = 0.0;
    double by = 0.0;
    double beta = 0.0;
    double switch_value = 0.0;
};

struct CylHydroData {
    double energy = 0.0;
    double bulk = 0.0;
    Vec4 u = {};
    Mat4 pi = {};
};

double safe_radius(double x, double y) {
    return std::sqrt(x * x + y * y);
}

double gubser_rho(double q, double tau, double r) {
    return std::asinh(-(1.0 - q * q * tau * tau + q * q * r * r) / (2.0 * q * tau));
}

double gubser_theta(double q, double tau, double r) {
    return std::atan2(2.0 * q * r, 1.0 + q * q * tau * tau - q * q * r * r);
}

bool gubser_inverse(double q, double rho, double theta, double& tau, double& r) {
    const double cosh_rho = std::cosh(rho);
    const double denom = q * (cosh_rho * std::cos(theta) - std::sinh(rho));
    if (!(denom > 0.0) || !std::isfinite(denom)) return false;
    tau = 1.0 / denom;
    r = cosh_rho * std::sin(theta) / denom;
    return std::isfinite(tau) && std::isfinite(r) && tau > 0.0 && r >= 0.0;
}

Mat4 zero_mat() {
    Mat4 m = {};
    return m;
}

CylHydroData evaluate_cyl_hydro(const std::vector<HydroState>& profile, const Config& cfg,
                                double tau, double r) {
    const double rho = gubser_rho(cfg.q, tau, r);
    const double theta = gubser_theta(cfg.q, tau, r);
    const HydroState h = interpolate_profile(profile, rho, cfg);
    const double q = cfg.q;
    const double div = std::sqrt(1.0 + 2.0 * q * q * (tau * tau + r * r)
        + std::pow(q * q * (tau * tau - r * r), 2.0));

    Mat4 jac_hat_cyl = zero_mat(); // d xhat^a / d x_cyl^mu
    jac_hat_cyl[0][0] = (1.0 + q * q * tau * tau + q * q * r * r) / (q * tau * div);
    jac_hat_cyl[0][1] = -2.0 * q * r / div;
    jac_hat_cyl[1][0] = -4.0 * q * q * tau * r / (div * div);
    jac_hat_cyl[1][1] = (1.0 + q * q * tau * tau + q * q * r * r) * 2.0 / (div * div);
    jac_hat_cyl[2][2] = 1.0;
    jac_hat_cyl[3][3] = 1.0;

    Mat4 ghat_cov = zero_mat();
    ghat_cov[0][0] = 1.0;
    ghat_cov[1][1] = -std::pow(std::cosh(rho), 2.0);
    ghat_cov[2][2] = -std::pow(std::sin(theta) * std::cosh(rho), 2.0);
    ghat_cov[3][3] = -1.0;

    Mat4 gcyl_con = zero_mat();
    gcyl_con[0][0] = 1.0;
    gcyl_con[1][1] = -1.0;
    gcyl_con[2][2] = r > 0.0 ? -1.0 / (r * r) : 0.0;
    gcyl_con[3][3] = -1.0 / (tau * tau);

    Mat4 gcyl_cov = zero_mat();
    gcyl_cov[0][0] = 1.0;
    gcyl_cov[1][1] = -1.0;
    gcyl_cov[2][2] = -r * r;
    gcyl_cov[3][3] = -tau * tau;

    CylHydroData out;
    out.energy = h.energy / std::pow(tau, 4.0);
    out.bulk = h.bulk / std::pow(tau, 4.0);

    for (int mu = 0; mu < kDim; ++mu) {
        for (int a = 0; a < kDim; ++a) {
            out.u[mu] += h.u[a] * gcyl_con[mu][mu] * jac_hat_cyl[a][mu] * ghat_cov[a][a] * tau;
        }
    }

    for (int mu = 0; mu < kDim; ++mu) {
        for (int nu = 0; nu < kDim; ++nu) {
            for (int a = 0; a < kDim; ++a) {
                for (int b = 0; b < kDim; ++b) {
                    out.pi[mu][nu] += h.pi[a][b] * gcyl_con[mu][mu] * jac_hat_cyl[a][mu]
                        * jac_hat_cyl[b][nu] * ghat_cov[a][a] / std::pow(tau, 2.0);
                }
            }
        }
    }
    return out;
}

PointData evaluate_point(const std::vector<HydroState>& profile, const Config& cfg,
                         double tau, double x, double y) {
    const double r = safe_radius(x, y);
    const double rho = gubser_rho(cfg.q, tau, r);
    const double theta = gubser_theta(cfg.q, tau, r);

    PointData p;
    p.tau = tau;
    p.x = x;
    p.y = y;
    p.eta_s = 0.0;

    CylHydroData cyl;
    if (cfg.legacy_radial_average != 0) {
        const double dr = cfg.radial_max / static_cast<double>(cfg.n_rho - 1);
        const int ir = std::clamp(static_cast<int>(r / dr), 0, cfg.n_rho - 2);
        const CylHydroData a = evaluate_cyl_hydro(profile, cfg, tau, (ir + cfg.grid_offset) * dr);
        const CylHydroData b = evaluate_cyl_hydro(profile, cfg, tau, (ir + 1 + cfg.grid_offset) * dr);
        cyl.energy = 0.5 * (a.energy + b.energy);
        cyl.bulk = 0.5 * (a.bulk + b.bulk);
        for (int mu = 0; mu < kDim; ++mu) {
            cyl.u[mu] = 0.5 * (a.u[mu] + b.u[mu]);
            for (int nu = 0; nu < kDim; ++nu) {
                cyl.pi[mu][nu] = 0.5 * (a.pi[mu][nu] + b.pi[mu][nu]);
            }
        }
    } else {
        cyl = evaluate_cyl_hydro(profile, cfg, tau, r);
    }

    Mat4 gcyl_cov = zero_mat();
    gcyl_cov[0][0] = 1.0;
    gcyl_cov[1][1] = -1.0;
    gcyl_cov[2][2] = -r * r;
    gcyl_cov[3][3] = -tau * tau;

    Mat4 gcart_con = zero_mat();
    gcart_con[0][0] = 1.0;
    gcart_con[1][1] = -1.0;
    gcart_con[2][2] = -1.0;
    gcart_con[3][3] = -1.0 / (tau * tau);

    Mat4 jac_cyl_cart = zero_mat(); // d x_cyl^a / d x_cart^mu
    jac_cyl_cart[0][0] = 1.0;
    jac_cyl_cart[3][3] = 1.0;
    if (r > 0.0) {
        jac_cyl_cart[1][1] = x / r;
        jac_cyl_cart[1][2] = y / r;
        jac_cyl_cart[2][1] = -y / (r * r);
        jac_cyl_cart[2][2] = x / (r * r);
    }

    p.energy = cyl.energy;
    p.temperature = temperature_from_energy_fm(cyl.energy) * kHbarC;
    p.bulk = cyl.bulk;
    p.ux = (r > 0.0) ? cyl.u[1] * x / r : 0.0;
    p.uy = (r > 0.0) ? cyl.u[1] * y / r : 0.0;
    p.uz = 0.0;

    Mat4 pi_cart_old = zero_mat();
    for (int mu = 0; mu < kDim; ++mu) {
        for (int nu = 0; nu < kDim; ++nu) {
            for (int a = 0; a < kDim; ++a) {
                for (int b = 0; b < kDim; ++b) {
                    pi_cart_old[mu][nu] += cyl.pi[a][b] * gcart_con[mu][mu]
                        * jac_cyl_cart[a][mu] * jac_cyl_cart[b][nu] * gcyl_cov[a][a];
                }
            }
        }
    }
    p.pi11 = gcart_con[1][1] * pi_cart_old[1][1];
    p.pi12 = gcart_con[2][2] * pi_cart_old[1][2];
    p.pi22 = gcart_con[2][2] * pi_cart_old[2][2];
    p.pi13 = gcart_con[3][3] * pi_cart_old[1][3];
    p.pi23 = gcart_con[3][3] * pi_cart_old[2][3];
    p.pi33 = gcart_con[3][3] * pi_cart_old[3][3];

    Mat4 fhat = zero_mat();
    Mat4 ghat = zero_mat();
    fhat[1][0] = cfg.em_a * std::sin(theta) / std::pow(std::cosh(rho), 2.0);
    ghat[3][0] = cfg.em_b / std::pow(std::cosh(rho), 2.0);

    p.charge = (2.0 / std::pow(tau, 3.0)) * cfg.em_a * std::cos(theta)
        / (kMu0 * std::pow(std::cosh(rho), 2.0));

    Vec4 e_cart = {};
    Vec4 b_cart = {};

    const double q = cfg.q;
    const double div = std::sqrt(1.0 + 2.0 * q * q * (tau * tau + r * r)
        + std::pow(q * q * (tau * tau - r * r), 2.0));
    Mat4 jac_hat_cyl = zero_mat();
    jac_hat_cyl[0][0] = (1.0 + q * q * tau * tau + q * q * r * r) / (q * tau * div);
    jac_hat_cyl[0][1] = -2.0 * q * r / div;
    jac_hat_cyl[1][0] = -4.0 * q * q * tau * r / (div * div);
    jac_hat_cyl[1][1] = (1.0 + q * q * tau * tau + q * q * r * r) * 2.0 / (div * div);
    jac_hat_cyl[2][2] = 1.0;
    jac_hat_cyl[3][3] = 1.0;

    Mat4 ghat_cov = zero_mat();
    ghat_cov[0][0] = 1.0;
    ghat_cov[1][1] = -std::pow(std::cosh(rho), 2.0);
    ghat_cov[2][2] = -std::pow(std::sin(theta) * std::cosh(rho), 2.0);
    ghat_cov[3][3] = -1.0;

    for (int mu = 0; mu < kDim; ++mu) {
        for (int cyl = 0; cyl < kDim; ++cyl) {
            for (int ahat = 0; ahat < kDim; ++ahat) {
                for (int bhat = 0; bhat < kDim; ++bhat) {
                    e_cart[mu] += jac_cyl_cart[cyl][mu] * jac_hat_cyl[ahat][cyl]
                        * ghat_cov[ahat][bhat] * fhat[bhat][0];
                    b_cart[mu] += jac_cyl_cart[cyl][mu] * jac_hat_cyl[ahat][cyl]
                        * ghat_cov[ahat][bhat] * ghat[bhat][0];
                }
            }
        }
        e_cart[mu] /= tau;
        b_cart[mu] /= tau;
    }

    p.ex = -e_cart[1];
    p.ey = -e_cart[2];
    p.eeta = -e_cart[3] / (tau * tau);
    p.bx = -b_cart[1];
    p.by = -b_cart[2];
    p.beta = -b_cart[3] / (tau * tau);

    if (cfg.switching == 1) {
        p.switch_value = p.temperature;
    } else if (cfg.switching == 2) {
        p.switch_value = p.energy * kHbarC;
    } else {
        p.switch_value = 0.0;
    }
    return p;
}

void write_point(std::ostream& out, const PointData& p) {
    out << p.x << ' ' << p.y << ' ' << p.eta_s << ' '
        << p.ux << ' ' << p.uy << ' ' << p.uz << ' '
        << p.energy << ' ' << p.bulk << ' '
        << p.pi11 << ' ' << p.pi12 << ' ' << p.pi22 << ' '
        << p.pi13 << ' ' << p.pi23 << ' ' << p.pi33 << ' '
        << p.charge << ' '
        << p.ex << ' ' << p.ey << ' ' << p.eeta << ' '
        << p.bx << ' ' << p.by << ' ' << p.beta << '\n';
}

std::vector<PointData> evaluate_grid(const std::vector<HydroState>& profile,
                                     const Config& cfg,
                                     double tau) {
    std::vector<PointData> grid(static_cast<std::size_t>(cfg.nx * cfg.ny));
    const double dx = (cfg.xmax - cfg.xmin) / static_cast<double>(cfg.nx - 1);
    const double dy = (cfg.ymax - cfg.ymin) / static_cast<double>(cfg.ny - 1);

    for (int ix = 0; ix < cfg.nx; ++ix) {
        const double x = cfg.xmin + (ix + cfg.grid_offset) * dx;
        for (int iy = 0; iy < cfg.ny; ++iy) {
            const double y = cfg.ymin + (iy + cfg.grid_offset) * dy;
            grid[static_cast<std::size_t>(iy * cfg.nx + ix)] = evaluate_point(profile, cfg, tau, x, y);
        }
    }
    return grid;
}

void write_snapshot(const std::vector<PointData>& grid, const Config& cfg, const std::string& file_name) {
    std::ofstream out(file_name);
    if (!out) throw std::runtime_error("Could not write output file: " + file_name);

    out << std::setprecision(16);
    for (int ix = 0; ix < cfg.nx; ++ix) {
        for (int iy = 0; iy < cfg.ny; ++iy) {
            write_point(out, grid[static_cast<std::size_t>(iy * cfg.nx + ix)]);
        }
    }
}

double switching_target(const Config& cfg);

PointData interpolate_point(const PointData& a, const PointData& b, double w) {
    const double wc = std::clamp(w, 0.0, 1.0);
    const auto lerp = [&](double x, double y) { return (1.0 - wc) * x + wc * y; };
    PointData p;
    p.tau = lerp(a.tau, b.tau);
    p.x = lerp(a.x, b.x);
    p.y = lerp(a.y, b.y);
    p.eta_s = lerp(a.eta_s, b.eta_s);
    p.ux = lerp(a.ux, b.ux);
    p.uy = lerp(a.uy, b.uy);
    p.uz = lerp(a.uz, b.uz);
    p.energy = lerp(a.energy, b.energy);
    p.temperature = lerp(a.temperature, b.temperature);
    p.bulk = lerp(a.bulk, b.bulk);
    p.pi11 = lerp(a.pi11, b.pi11);
    p.pi12 = lerp(a.pi12, b.pi12);
    p.pi22 = lerp(a.pi22, b.pi22);
    p.pi13 = lerp(a.pi13, b.pi13);
    p.pi23 = lerp(a.pi23, b.pi23);
    p.pi33 = lerp(a.pi33, b.pi33);
    p.charge = lerp(a.charge, b.charge);
    p.ex = lerp(a.ex, b.ex);
    p.ey = lerp(a.ey, b.ey);
    p.eeta = lerp(a.eeta, b.eeta);
    p.bx = lerp(a.bx, b.bx);
    p.by = lerp(a.by, b.by);
    p.beta = lerp(a.beta, b.beta);
    p.switch_value = lerp(a.switch_value, b.switch_value);
    return p;
}

PointData surface_crossing(const std::vector<HydroState>& profile,
                           const Config& cfg,
                           const PointData& a,
                           const PointData& b,
                           double w,
                           bool radial) {
    PointData p = interpolate_point(a, b, w);
    if (radial) {
        const double r = safe_radius(p.x, p.y);
        p.x = r;
        p.y = 0.0;
    }
    const PointData exact_fields = evaluate_point(profile, cfg, p.tau, p.x, p.y);
    p.charge = exact_fields.charge;
    p.ex = exact_fields.ex;
    p.ey = exact_fields.ey;
    p.eeta = exact_fields.eeta;
    p.bx = exact_fields.bx;
    p.by = exact_fields.by;
    p.beta = exact_fields.beta;
    p.switch_value = switching_target(cfg);
    return p;
}

PointData refine_crossing(const std::vector<HydroState>& profile,
                          const Config& cfg,
                          const PointData& a,
                          const PointData& b,
                          bool radial) {
    const double target = switching_target(cfg);
    const double denom = (a.switch_value - target) - (b.switch_value - target);
    const double w = std::abs(denom) > 1e-300 ? (a.switch_value - target) / denom : 0.5;
    return surface_crossing(profile, cfg, a, b, w, radial);
}

void write_surface_header(std::ostream& out) {
    out << "# segment_id tau x y eta_s ux uy uz energy_fm4 temperature_GeV bulk "
        << "pi11 pi12 pi22 pi13 pi23 pi33 nQ Ex Ey Eeta Bx By Beta switching_value\n";
}

void write_surface_point(std::ostream& out, const PointData& p, int segment_id) {
    out << segment_id << ' '
        << p.tau << ' ' << p.x << ' ' << p.y << ' ' << p.eta_s << ' '
        << p.ux << ' ' << p.uy << ' ' << p.uz << ' '
        << p.energy << ' ' << p.temperature << ' ' << p.bulk << ' '
        << p.pi11 << ' ' << p.pi12 << ' ' << p.pi22 << ' '
        << p.pi13 << ' ' << p.pi23 << ' ' << p.pi33 << ' '
        << p.charge << ' '
        << p.ex << ' ' << p.ey << ' ' << p.eeta << ' '
        << p.bx << ' ' << p.by << ' ' << p.beta << ' '
        << p.switch_value << '\n';
}

void write_radial_surface_header(std::ostream& out) {
    out << "# root_id tau r x y eta_s ux uy uz energy_fm4 temperature_GeV bulk "
        << "pi11 pi12 pi22 pi13 pi23 pi33 nQ Ex Ey Eeta Bx By Beta switching_value\n";
}

void write_radial_surface_point(std::ostream& out, const PointData& p, int root_id) {
    const double r = safe_radius(p.x, p.y);
    out << root_id << ' '
        << p.tau << ' ' << r << ' '
        << p.x << ' ' << p.y << ' ' << p.eta_s << ' '
        << p.ux << ' ' << p.uy << ' ' << p.uz << ' '
        << p.energy << ' ' << p.temperature << ' ' << p.bulk << ' '
        << p.pi11 << ' ' << p.pi12 << ' ' << p.pi22 << ' '
        << p.pi13 << ' ' << p.pi23 << ' ' << p.pi33 << ' '
        << p.charge << ' '
        << p.ex << ' ' << p.ey << ' ' << p.eeta << ' '
        << p.bx << ' ' << p.by << ' ' << p.beta << ' '
        << p.switch_value << '\n';
}

void write_tau_r_surface_header(std::ostream& out) {
    out << "# segment_id tau r x y eta_s ux uy uz energy_fm4 temperature_GeV bulk "
        << "pi11 pi12 pi22 pi13 pi23 pi33 nQ Ex Ey Eeta Bx By Beta switching_value\n";
}

void write_tau_r_surface_point(std::ostream& out, const PointData& p, int segment_id) {
    const double r = safe_radius(p.x, p.y);
    out << segment_id << ' '
        << p.tau << ' ' << r << ' '
        << p.x << ' ' << p.y << ' ' << p.eta_s << ' '
        << p.ux << ' ' << p.uy << ' ' << p.uz << ' '
        << p.energy << ' ' << p.temperature << ' ' << p.bulk << ' '
        << p.pi11 << ' ' << p.pi12 << ' ' << p.pi22 << ' '
        << p.pi13 << ' ' << p.pi23 << ' ' << p.pi33 << ' '
        << p.charge << ' '
        << p.ex << ' ' << p.ey << ' ' << p.eeta << ' '
        << p.bx << ' ' << p.by << ' ' << p.beta << ' '
        << p.switch_value << '\n';
}

void write_rho_theta_surface_header(std::ostream& out) {
    out << "# root_id rho theta tau r x y eta_s ux uy uz energy_fm4 temperature_GeV bulk "
        << "pi11 pi12 pi22 pi13 pi23 pi33 nQ Ex Ey Eeta Bx By Beta switching_value\n";
}

void write_rho_theta_surface_point(std::ostream& out,
                                   const PointData& p,
                                   double rho,
                                   double theta,
                                   int root_id) {
    const double r = safe_radius(p.x, p.y);
    out << root_id << ' '
        << rho << ' ' << theta << ' '
        << p.tau << ' ' << r << ' '
        << p.x << ' ' << p.y << ' ' << p.eta_s << ' '
        << p.ux << ' ' << p.uy << ' ' << p.uz << ' '
        << p.energy << ' ' << p.temperature << ' ' << p.bulk << ' '
        << p.pi11 << ' ' << p.pi12 << ' ' << p.pi22 << ' '
        << p.pi13 << ' ' << p.pi23 << ' ' << p.pi33 << ' '
        << p.charge << ' '
        << p.ex << ' ' << p.ey << ' ' << p.eeta << ' '
        << p.bx << ' ' << p.by << ' ' << p.beta << ' '
        << p.switch_value << '\n';
}

double switching_target(const Config& cfg) {
    if (cfg.switching == 1) return cfg.tsw;
    if (cfg.switching == 2) return cfg.esw;
    return 0.0;
}

double rho_theta_switch_value(const std::vector<HydroState>& profile,
                              const Config& cfg,
                              double rho,
                              double theta) {
    double tau = 0.0;
    double r = 0.0;
    if (!gubser_inverse(cfg.q, rho, theta, tau, r)) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    Config smooth_cfg = cfg;
    smooth_cfg.legacy_profile_average = 0;
    const HydroState h = interpolate_profile(profile, rho, smooth_cfg);
    const double energy = h.energy / std::pow(tau, 4.0);
    if (cfg.switching == 1) return temperature_from_energy_fm(energy) * kHbarC;
    if (cfg.switching == 2) return energy * kHbarC;
    return 0.0;
}

double rho_theta_residual(const std::vector<HydroState>& profile,
                          const Config& cfg,
                          double rho,
                          double theta) {
    return rho_theta_switch_value(profile, cfg, rho, theta) - switching_target(cfg);
}

bool newton_rho_root(const std::vector<HydroState>& profile,
                     const Config& cfg,
                     double theta,
                     double lo,
                     double hi,
                     double& root) {
    double flo = rho_theta_residual(profile, cfg, lo, theta);
    double fhi = rho_theta_residual(profile, cfg, hi, theta);
    if (!std::isfinite(flo) || !std::isfinite(fhi)) return false;
    if (flo == 0.0) {
        root = lo;
        return true;
    }
    if (fhi == 0.0) {
        root = hi;
        return true;
    }
    if (flo * fhi > 0.0) return false;

    double rho = 0.5 * (lo + hi);
    for (int iter = 0; iter < 40; ++iter) {
        const double f = rho_theta_residual(profile, cfg, rho, theta);
        if (!std::isfinite(f)) {
            rho = 0.5 * (lo + hi);
            continue;
        }
        if (std::abs(f) < 1e-12) {
            root = rho;
            return true;
        }

        if (flo * f <= 0.0) {
            hi = rho;
            fhi = f;
        } else {
            lo = rho;
            flo = f;
        }

        const double h = std::max(1e-6, 1e-6 * std::abs(rho));
        const double fp = rho_theta_residual(profile, cfg, std::min(rho + h, cfg.rho_max), theta);
        const double fm = rho_theta_residual(profile, cfg, std::max(rho - h, -cfg.rho_max), theta);
        const double df = (std::isfinite(fp) && std::isfinite(fm)) ? (fp - fm) / (2.0 * h) : 0.0;

        double next = 0.5 * (lo + hi);
        if (std::isfinite(df) && std::abs(df) > 1e-300) {
            const double candidate = rho - f / df;
            if (candidate > lo && candidate < hi && std::isfinite(candidate)) {
                next = candidate;
            }
        }

        rho = next;
        if (std::abs(hi - lo) < 1e-11 * std::max(1.0, std::abs(rho))) {
            root = rho;
            return true;
        }
    }

    root = 0.5 * (lo + hi);
    return true;
}

PointData rho_theta_surface_point(const std::vector<HydroState>& profile,
                                  const Config& cfg,
                                  double rho,
                                  double theta) {
    double tau = 0.0;
    double r = 0.0;
    if (!gubser_inverse(cfg.q, rho, theta, tau, r)) {
        throw std::runtime_error("Invalid rho-theta surface point");
    }

    Config smooth_cfg = cfg;
    smooth_cfg.legacy_profile_average = 0;
    smooth_cfg.legacy_radial_average = 0;
    PointData p = evaluate_point(profile, smooth_cfg, tau, r, 0.0);
    if (cfg.switching == 1) {
        p.temperature = cfg.tsw;
        p.energy = 3.0 * p0_eos() * std::pow(cfg.tsw / kHbarC, 4.0);
    } else if (cfg.switching == 2) {
        p.energy = cfg.esw / kHbarC;
        p.temperature = temperature_from_energy_fm(p.energy) * kHbarC;
    }
    p.switch_value = switching_target(cfg);
    return p;
}

void write_rho_theta_surface(std::ostream& out,
                             const std::vector<HydroState>& profile,
                             const Config& cfg) {
    if (cfg.switching == 0) return;

    const double drho = 2.0 * cfg.rho_max / static_cast<double>(cfg.n_rho - 1);
    const int ntheta = static_cast<int>(std::floor(kPi / cfg.surface_theta_step + 0.5)) + 1;
    int root_id = 0;

    for (int itheta = 0; itheta < ntheta; ++itheta) {
        const double theta = std::min(itheta * cfg.surface_theta_step, kPi);
        double rho_left = -cfg.rho_max;
        double f_left = rho_theta_residual(profile, cfg, rho_left, theta);

        for (int irho = 1; irho < cfg.n_rho; ++irho) {
            const double rho_right = std::min(-cfg.rho_max + irho * drho, cfg.rho_max);
            const double f_right = rho_theta_residual(profile, cfg, rho_right, theta);
            if (std::isfinite(f_left) && std::isfinite(f_right)
                && ((f_left <= 0.0 && f_right >= 0.0)
                    || (f_left >= 0.0 && f_right <= 0.0))) {
                double rho_root = 0.0;
                if (newton_rho_root(profile, cfg, theta, rho_left, rho_right, rho_root)) {
                    double tau = 0.0;
                    double r = 0.0;
                    if (gubser_inverse(cfg.q, rho_root, theta, tau, r)
                        && tau >= cfg.surface_initial_time - 1e-10
                        && tau <= cfg.surface_final_time + 1e-10
                        && r <= cfg.radial_max + 1e-10) {
                        const PointData p = rho_theta_surface_point(profile, cfg, rho_root, theta);
                        write_rho_theta_surface_point(out, p, rho_root, theta, root_id);
                        ++root_id;
                    }
                }
            }
            rho_left = rho_right;
            f_left = f_right;
        }
    }
}

void append_contour_segments(std::ostream& surface,
                             const std::vector<HydroState>& profile,
                             const std::vector<PointData>& grid,
                             const Config& cfg,
                             int& segment_id) {
    if (cfg.switching == 0) return;
    const double target = switching_target(cfg);

    auto at = [&](int ix, int iy) -> const PointData& {
        return grid[static_cast<std::size_t>(iy * cfg.nx + ix)];
    };

    for (int iy = 0; iy < cfg.ny - 1; ++iy) {
        for (int ix = 0; ix < cfg.nx - 1; ++ix) {
            const PointData corners[4] = {
                at(ix, iy), at(ix + 1, iy), at(ix + 1, iy + 1), at(ix, iy + 1)
            };
            const int edges[4][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
            std::vector<PointData> crossings;

            for (const auto& edge : edges) {
                const PointData& a = corners[edge[0]];
                const PointData& b = corners[edge[1]];
                const double fa = a.switch_value - target;
                const double fb = b.switch_value - target;
                if (fa == 0.0 && fb == 0.0) continue;
                if ((fa <= 0.0 && fb >= 0.0) || (fa >= 0.0 && fb <= 0.0)) {
                    crossings.push_back(refine_crossing(profile, cfg, a, b, false));
                }
            }

            if (crossings.size() == 2) {
                write_surface_point(surface, crossings[0], segment_id);
                write_surface_point(surface, crossings[1], segment_id);
                ++segment_id;
            } else if (crossings.size() == 4) {
                write_surface_point(surface, crossings[0], segment_id);
                write_surface_point(surface, crossings[1], segment_id);
                ++segment_id;
                write_surface_point(surface, crossings[2], segment_id);
                write_surface_point(surface, crossings[3], segment_id);
                ++segment_id;
            }
        }
    }
}

void write_tau_r_contour(std::ostream& out,
                         const std::vector<HydroState>& profile,
                         const Config& cfg) {
    if (cfg.switching == 0) return;

    const double target = switching_target(cfg);
    const double dt = cfg.surface_time_step > 0.0 ? cfg.surface_time_step : cfg.time_step;
    const double dr = cfg.surface_radial_step > 0.0 ? cfg.surface_radial_step : cfg.radial_max / 2000.0;
    const int nt = static_cast<int>(std::floor((cfg.surface_final_time - cfg.surface_initial_time) / dt + 0.5)) + 1;
    const int nr = static_cast<int>(std::floor(cfg.radial_max / dr + 0.5)) + 1;

    std::vector<PointData> grid(static_cast<std::size_t>(nt * nr));
    auto at = [&](int it, int ir) -> PointData& {
        return grid[static_cast<std::size_t>(it * nr + ir)];
    };
    auto cat = [&](int it, int ir) -> const PointData& {
        return grid[static_cast<std::size_t>(it * nr + ir)];
    };

    for (int it = 0; it < nt; ++it) {
        const double tau = std::min(cfg.surface_initial_time + it * dt, cfg.surface_final_time);
        for (int ir = 0; ir < nr; ++ir) {
            const double r = std::min(ir * dr, cfg.radial_max);
            at(it, ir) = evaluate_point(profile, cfg, tau, r, 0.0);
        }
    }

    int segment_id = 0;
    for (int it = 0; it < nt - 1; ++it) {
        for (int ir = 0; ir < nr - 1; ++ir) {
            const PointData corners[4] = {
                cat(it, ir), cat(it + 1, ir), cat(it + 1, ir + 1), cat(it, ir + 1)
            };
            const int edges[4][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
            std::vector<PointData> crossings;

            for (const auto& edge : edges) {
                const PointData& a = corners[edge[0]];
                const PointData& b = corners[edge[1]];
                const double fa = a.switch_value - target;
                const double fb = b.switch_value - target;
                if (fa == 0.0 && fb == 0.0) continue;
                if ((fa <= 0.0 && fb >= 0.0) || (fa >= 0.0 && fb <= 0.0)) {
                    crossings.push_back(refine_crossing(profile, cfg, a, b, true));
                }
            }

            if (crossings.size() == 2) {
                write_tau_r_surface_point(out, crossings[0], segment_id);
                write_tau_r_surface_point(out, crossings[1], segment_id);
                ++segment_id;
            } else if (crossings.size() == 4) {
                write_tau_r_surface_point(out, crossings[0], segment_id);
                write_tau_r_surface_point(out, crossings[1], segment_id);
                ++segment_id;
                write_tau_r_surface_point(out, crossings[2], segment_id);
                write_tau_r_surface_point(out, crossings[3], segment_id);
                ++segment_id;
            }
        }
    }
}

void append_radial_roots(std::ostream& out,
                         const std::vector<HydroState>& profile,
                         const Config& cfg,
                         double tau,
                         int& root_id) {
    if (cfg.switching == 0) return;

    double r_left = 0.0;
    PointData p_left = evaluate_point(profile, cfg, tau, r_left, 0.0);
    double f_left = p_left.switch_value - switching_target(cfg);
    const double dr = cfg.surface_radial_step;

    for (double r_right = dr; r_right <= cfg.radial_max + 0.5 * dr; r_right += dr) {
        r_right = std::min(r_right, cfg.radial_max);
        PointData p_right = evaluate_point(profile, cfg, tau, r_right, 0.0);
        const double f_right = p_right.switch_value - switching_target(cfg);

        if ((f_left <= 0.0 && f_right >= 0.0) || (f_left >= 0.0 && f_right <= 0.0)) {
            PointData p = refine_crossing(profile, cfg, p_left, p_right, true);
            write_radial_surface_point(out, p, root_id);
            ++root_id;
        }

        if (r_right >= cfg.radial_max) break;
        r_left = r_right;
        p_left = p_right;
        f_left = f_right;
    }
}

void write_config_used(const Config& cfg) {
    std::ofstream out(cfg.output_dir + "/gubser_config_used.cfg");
    out << "xmin = " << cfg.xmin << "\n"
        << "xmax = " << cfg.xmax << "\n"
        << "ymin = " << cfg.ymin << "\n"
        << "ymax = " << cfg.ymax << "\n"
        << "nx = " << cfg.nx << "\n"
        << "ny = " << cfg.ny << "\n"
        << "grid_offset = " << cfg.grid_offset << "\n"
        << "initial_time = " << cfg.initial_time << "\n"
        << "final_time = " << cfg.final_time << "\n"
        << "time_step = " << cfg.time_step << "\n"
        << "save_evolution_step = " << cfg.save_evolution_step << "\n"
        << "surface_initial_time = " << cfg.surface_initial_time << "\n"
        << "surface_final_time = " << cfg.surface_final_time << "\n"
        << "surface_time_step = " << cfg.surface_time_step << "\n"
        << "q = " << cfg.q << "\n"
        << "rho_max = " << cfg.rho_max << "\n"
        << "n_rho = " << cfg.n_rho << "\n"
        << "radial_max = " << cfg.radial_max << "\n"
        << "energy_density_max = " << cfg.energy_density_max << "\n"
        << "eta_over_s = " << cfg.eta_over_s << "\n"
        << "zeta_over_s = " << cfg.zeta_over_s << "\n"
        << "em_a = " << cfg.em_a << "\n"
        << "em_b = " << cfg.em_b << "\n"
        << "legacy_rk_midpoint = " << cfg.legacy_rk_midpoint << "\n"
        << "legacy_profile_average = " << cfg.legacy_profile_average << "\n"
        << "legacy_radial_average = " << cfg.legacy_radial_average << "\n"
        << "switching = " << cfg.switching << "\n"
        << "tsw = " << cfg.tsw << "\n"
        << "esw = " << cfg.esw << "\n"
        << "write_cartesian_surface = " << cfg.write_cartesian_surface << "\n"
        << "write_radial_surface = " << cfg.write_radial_surface << "\n"
        << "write_tau_r_surface = " << cfg.write_tau_r_surface << "\n"
        << "write_rho_theta_surface = " << cfg.write_rho_theta_surface << "\n"
        << "surface_radial_step = " << cfg.surface_radial_step << "\n"
        << "surface_theta_step = " << cfg.surface_theta_step << "\n"
        << "output_dir = " << cfg.output_dir << "\n"
        << "surface_path = " << cfg.surface_path << "\n"
        << "radial_surface_path = " << cfg.radial_surface_path << "\n"
        << "tau_r_surface_path = " << cfg.tau_r_surface_path << "\n"
        << "rho_theta_surface_path = " << cfg.rho_theta_surface_path << "\n";
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        const std::string config_path = argc > 1 ? argv[1] : "";
        Config cfg = Config::from_file(config_path);

        std::filesystem::create_directories(cfg.output_dir);
        if (!cfg.surface_path.empty()) {
            const std::filesystem::path surface_path(cfg.surface_path);
            if (surface_path.has_parent_path()) {
                std::filesystem::create_directories(surface_path.parent_path());
            }
        }
        if (!cfg.radial_surface_path.empty()) {
            const std::filesystem::path radial_surface_path(cfg.radial_surface_path);
            if (radial_surface_path.has_parent_path()) {
                std::filesystem::create_directories(radial_surface_path.parent_path());
            }
        }
        if (!cfg.tau_r_surface_path.empty()) {
            const std::filesystem::path tau_r_surface_path(cfg.tau_r_surface_path);
            if (tau_r_surface_path.has_parent_path()) {
                std::filesystem::create_directories(tau_r_surface_path.parent_path());
            }
        }
        if (!cfg.rho_theta_surface_path.empty()) {
            const std::filesystem::path rho_theta_surface_path(cfg.rho_theta_surface_path);
            if (rho_theta_surface_path.has_parent_path()) {
                std::filesystem::create_directories(rho_theta_surface_path.parent_path());
            }
        }
        write_config_used(cfg);

        std::cout << "Solving Gubser Israel-Stewart profile\n";
        const std::vector<HydroState> hydro_profile = solve_hydro_profile(cfg);

        std::ofstream surface;
        if (cfg.write_cartesian_surface != 0 && !cfg.surface_path.empty()) {
            surface.open(cfg.surface_path);
            if (!surface) {
                throw std::runtime_error("Could not write surface file: " + cfg.surface_path);
            }
            write_surface_header(surface);
        }

        std::ofstream radial_surface;
        if (cfg.write_radial_surface != 0 && !cfg.radial_surface_path.empty()) {
            radial_surface.open(cfg.radial_surface_path);
            if (!radial_surface) {
                throw std::runtime_error("Could not write radial surface file: " + cfg.radial_surface_path);
            }
            radial_surface << std::setprecision(16);
            write_radial_surface_header(radial_surface);
        }

        if (cfg.write_tau_r_surface != 0 && !cfg.tau_r_surface_path.empty()) {
            std::ofstream tau_r_surface(cfg.tau_r_surface_path);
            if (!tau_r_surface) {
                throw std::runtime_error("Could not write tau-r surface file: " + cfg.tau_r_surface_path);
            }
            tau_r_surface << std::setprecision(16);
            write_tau_r_surface_header(tau_r_surface);
            write_tau_r_contour(tau_r_surface, hydro_profile, cfg);
            std::cout << "Wrote tau-r switching/level curve to " << cfg.tau_r_surface_path << "\n";
        }

        if (cfg.write_rho_theta_surface != 0 && !cfg.rho_theta_surface_path.empty()) {
            std::ofstream rho_theta_surface(cfg.rho_theta_surface_path);
            if (!rho_theta_surface) {
                throw std::runtime_error("Could not write rho-theta surface file: " + cfg.rho_theta_surface_path);
            }
            rho_theta_surface << std::setprecision(16);
            write_rho_theta_surface_header(rho_theta_surface);
            write_rho_theta_surface(rho_theta_surface, hydro_profile, cfg);
            std::cout << "Wrote rho-theta Newton switching/level curve to "
                      << cfg.rho_theta_surface_path << "\n";
        }

        int surface_segment_id = 0;
        int radial_root_id = 0;
        const double surface_dt = cfg.surface_time_step > 0.0 ? cfg.surface_time_step : cfg.time_step;
        for (double tau = cfg.surface_initial_time;
             tau <= cfg.surface_final_time + 0.5 * surface_dt;
             tau += surface_dt) {
            if (surface.is_open()) {
                std::vector<PointData> grid = evaluate_grid(hydro_profile, cfg, tau);
                append_contour_segments(surface, hydro_profile, grid, cfg, surface_segment_id);
            }
            if (radial_surface.is_open()) {
                append_radial_roots(radial_surface, hydro_profile, cfg, tau, radial_root_id);
            }
        }
        if (surface.is_open()) {
            std::cout << "Wrote switching/level curves to " << cfg.surface_path << "\n";
        }
        if (radial_surface.is_open()) {
            std::cout << "Wrote radial switching/level curve to " << cfg.radial_surface_path << "\n";
        }

        int snapshot = 0;
        int saved = 0;
        for (double tau = cfg.initial_time; tau <= cfg.final_time + 0.5 * cfg.time_step; tau += cfg.time_step) {
            if (snapshot % cfg.save_evolution_step != 0) {
                ++snapshot;
                continue;
            }

            const std::string file_name = cfg.output_dir + "/" + std::to_string(saved) + ".csv";
            std::vector<PointData> grid = evaluate_grid(hydro_profile, cfg, tau);
            write_snapshot(grid, cfg, file_name);
            std::cout << "Wrote " << file_name << " at tau = " << tau << " fm\n";
            ++saved;
            ++snapshot;
        }

        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "gubser: " << ex.what() << "\n";
        return 1;
    }
}
