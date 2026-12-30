#include "axial_tubes.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>

namespace {
    // Inelastic nucleon-nucleon cross section (mb): 7.7 to 39 GeV from arXiv:1906.03732, 62.4 and 200 GeV
    // from arXiv:nucl-ex/0701025. Linear in ln(sqrt(s)).
    double inelasticCrossSection(double energy){
        const int n = 7;
        const double root_s[n] = {7.7, 11.5, 19.6, 27., 39., 62.4, 200.},
                     sigma[n]  = {30.8, 31.2, 32., 33., 34., 35.6, 42.};
        const double x = std::log(std::min(std::max(energy, root_s[0]), root_s[n-1]));
        int i = 0;
        while(i < n - 2 && x > std::log(root_s[i+1])) i++;
        const double w = (x - std::log(root_s[i]))/std::log(root_s[i+1]/root_s[i]);
        return (1. - w)*sigma[i] + w*sigma[i+1];
    }
}

AxialTubes::AxialTubes(const Globals &globals){
    tau0 = globals.initial_time;
    width = globals.axial_tube_radius/2.;
    sigma_nn = globals.sigma_nn > 0. ? globals.sigma_nn : inelasticCrossSection(globals.energy);
    qs2 = globals.axial_qs2 > 0. ? globals.axial_qs2 : 1.25*std::pow(globals.energy/200., 0.3);

    const double m_p = 0.938;
    eta_beam = std::acosh(std::max(globals.energy/2./m_p, 1.));

    // int_0^tau0 dtau tau f(tau)
    const double qs = std::sqrt(qs2)/hbarc, z = qs*tau0, t = std::min(globals.axial_tube_time, tau0),
                 integral = globals.axial_initial_mode == 2 ? t*t/2. : (1. - std::exp(-z)*(1. + z))/(qs*qs);
    charge = Nf*pi*globals.axial_tube_radius*globals.axial_tube_radius*qs*qs*qs*qs/(8.*pi*pi)*integral;

    // Participants of the two nuclei. In the file: x y number(< 0 in the target) status(0: spectator) z part1 part2
    std::ifstream file(globals.spec_path);
    if(!file.is_open()){
        std::cerr << "Error: axial_initial_mode = " << globals.axial_initial_mode << " needs the file of the nucleons, "
                  << globals.spec_path << " cannot be opened." << std::endl;
        exit(1);
    }
    file.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
    std::vector<AxialTube> nucleus[2];
    double x, y, number, status, z_, part1, part2;
    while(file >> x >> y >> number >> status >> z_ >> part1 >> part2)
        if(status != 0) nucleus[number < 0 ? 1 : 0].push_back({x, y, 0});

    // Two nucleons collide if their transverse distance is below sqrt(sigma_NN/pi)
    std::mt19937_64 random(globals.axial_seed);
    const double d2_max = 0.1*sigma_nn/pi;
    for(const AxialTube &a : nucleus[0]) for(const AxialTube &b : nucleus[1]){
        const double dx = a.x - b.x, dy = a.y - b.y;
        if(dx*dx + dy*dy < d2_max) tubes.push_back({(a.x + b.x)/2., (a.y + b.y)/2., (random() & 1ULL) ? 1 : -1});
    }
}

double AxialTubes::current(double x, double y, double eta) const {
    const double cut = 36.*width*width, edge = 0.5;
    double sum = 0.;
    for(const AxialTube &tube : tubes){
        const double dx = x - tube.x, dy = y - tube.y, r2 = dx*dx + dy*dy;
        if(r2 < cut) sum += tube.sign*std::exp(-r2/(2.*width*width));
    }
    const double profile = (std::tanh((eta + eta_beam)/edge) - std::tanh((eta - eta_beam)/edge))/2.;
    return charge/tau0*sum/(2.*pi*width*width)*profile;
}

void AxialTubes::save(const std::string &path) const {
    std::ofstream file(path);
    file << "# dN_5/deta of a tube = " << charge << ", radius = " << 2.*width << " fm. Columns: x (fm) y (fm) sign\n";
    for(const AxialTube &tube : tubes) file << tube.x << " " << tube.y << " " << tube.sign << "\n";
}
