/*#include "globals.h"
#include <boost/program_options.hpp>
#include <fstream>
#include <string>

namespace po = boost::program_options;

Globals::Globals(int argc, char** argv){
    po::options_description params("Flag Options");
    params.add_options()
        ("help, h", ("PRAIA is a 3D hydrodynamics simulator based SPH method. Usage: type\n\n"
                    + std::string(argv[0]) + " <config_file.cfg>] \n\n"+
                    "where <config_file.cfg> can have the following args\n").c_str())

        ("hydrodynamic_mode", po::value<int>(), 
            "Hydrodynamic Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Hydrodynamic Test\n"
            "1 - AMPT Genesis Initial Conditions\n")

        ("reset_velocity", po::value<int>(), 
            "Resets initial velocities to 0\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n")

        ("bulk_viscosity_mode", po::value<int>(), 
            "Bulk Viscosity Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On, but resets to 0 \n")

        ("shear_viscosity_mode", po::value<int>(), 
            " Shear Viscosity Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On, but resets to 0 \n")

        ("baryon_density_mode", po::value<int>(), 
            "Baryon Density Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On, but resets to 0 \n")
        
        ("baryon_diffusion_mode", po::value<int>(), 
            "Baryon Diffusion Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On, but resets to 0 \n")

        ("electric_density_mode", po::value<int>(), 
            "Electric Density Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On, but resets to 0 \n")
        
        ("electric_diffusion_mode", po::value<int>(), 
            "Electric Diffusion Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n")

        ("strangeness_density_mode", po::value<int>(), 
            "Strangeness Density Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On, but resets to 0 \n")
        
        ("strangeness_diffusion_mode", po::value<int>(), 
            "Strangeness Diffusion Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On, but resets to 0 \n")

        ("axial_density_mode", po::value<int>(), 
            "Axial Density Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On, but resets to 0 \n")
        
        ("axial_diffusion_mode", po::value<int>(), 
            "Axial Diffusion Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On, but resets to 0 \n")

        ("electromagnetic_field_mode", po::value<int>(), 
            "Electromagnetic Field Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On + External Field\n")

        ("nucleon_field_mode", po::value<int>(), 
            "Nucleon Field Mode\n" 
            "[DEFAULT = 0] \n\n"
            "0 - Off\n"
            "1 - On\n"
            "2 - On + External Field\n")


        ("eos", po::value<int>(), 
            "Equation of State Kind \n"
            "[DEFAULT = 0]\n\n"
            "0 - 1D Ideal Gas EOS\n"
            "1 - 1D Table Format EOS \n"
            "2 - 2D Table Format EOS (Only for baryon evolution)\n\n"
            "The eos = 2 only work when evolve_baryon is 1. The units must be fm\n")

        ("integrator", po::value<int>(),
            "ODE Integrator Method\n"
            "[DEFAULT = 1]\n\n"
            "1 - Second Order Runge Kutta\n"
            "2 - Fourth Order Runge Kutta\n"
            "3 - Implicity Mehtod [Not Implemented]\n")

        ("switching", po::value<int>(),
            "This flag indicates if PRAIA must calculate and output the switching surface\n"
            "[DEFAULT = 1]\n\n"
            "0 - No\n"
            "1 - Yes [with Temperature]\n"
            "2 - Yes [with Energy Density]\n"
            "When this flag is 1, you can define the output path using surface_path flag\n")

        ("save_evolution", po::value<int>(),
            "This flag indicates if PRAIA must save hydro data\n"
            "[DEFAULT = 0]\n\n"
            "0 - No\n"
            "1 - Yes\n\n"
            "When this flag is 1, you can pass the output time step range using save_evolution\n")
        
        ("initial_time", po::value<double>(), "Initial Time (fm) [Default = 1]\n")
        ("final_time", po::value<double>(), "Final Time (fm) [Default = 10.]\n")
        ("time_step", po::value<double>(), "Time Step (fm) [Default = 0.1]\n")
        ("x_min", po::value<double>(), "Minimum Grid Size in X dim (fm) [Default = -10]\n")
        ("y_min", po::value<double>(), "Maximum Grid Size in Y dim (fm) [Default = -10]\n")
        ("eta_min", po::value<double>(), "Minimum Grid Size in ETA dim [No Default = -6]\n")
        ("x_max", po::value<double>(), "Maximum Grid Size in X dim (fm) [No Default = 10]\n")
        ("y_max", po::value<double>(), "Minimum Grid Size in Y dim (fm) [No Default = 10]\n")
        ("eta_max", po::value<double>(), "Maximum Grid Size in ETA dim [No Default = 6]\n")
        ("tsw", po::value<double>(), "Switching Temperature (GeV) [Default = 0.14]\n")
        ("esw", po::value<double>(), "Switching Energy (GeV) [Default = 0.14]\n")
        ("save_evolution_step", po::value<int>(), "Switching Temperature (GeV) [No Default]\n")

        ("energy", po::value<double>(), "Collision Energy (GeV) [Default = 200]\n")

        ("hx", po::value<double>(), "smoothing length (fm) [Default = 0.1]\n")
        ("hy", po::value<double>(), "smoothing length (fm) [Default = 0.1]\n")
        ("heta", po::value<double>(), "smoothing length (fm) [Default = 0.1]\n")

        ("eos_path", po::value<std::string>(), "Equation of State File Path")
        ("ic_path", po::value<std::string>(), "Initial Condition File Path")
        ("spec_path", po::value<std::string>(), "Nucleons File Path")
        ("surface_path", po::value<std::string>(), "Switching Hypersurface OutFile")
        ("data_path", po::value<std::string>(), "Data path")

        ("sigmat", po::value<double>(), ".")
        ("tauvt", po::value<double>(), ".");
        

    //std::cout<<"A"<<std::endl;

    po::variables_map vm;

    //std::cout<<"B"<<std::endl;
    
    po::store(po::parse_command_line(argc, argv, params), vm);

    //std::cout<<"C"<<std::endl;

    if (vm.count("help")) {
         std::cout << params << "\n";
         exit(1);
    } else {
        if(argc == 1){
            std::cout<<"No input file. Usage: type"<<std::endl;
            std::cout<<"[ "<<argv[0]<<" <config_file.cfg>]"<<std::endl;
            std::cout<<" For more informations, see the README.d or type"<<std::endl;
            std::cout<<"[ "<<argv[0]<<" --help]"<<std::endl;
            exit(1);
        }

        std::string config_path = argv[1];
        std::ifstream config_file(config_path);
        if (config_file) {
            po::store(po::parse_config_file(config_file, params), vm);
            config_file.close();
        } 
    }

    //std::cout<<"D"<<std::endl;

    if(vm.count("hydrodynamic_mode")) 
        this->hydrodynamic_mode = vm["hydrodynamic_mode"].as<int>();

    if(vm.count("reset_velocity")) 
        this->reset_velocity = vm["reset_velocity"].as<int>();

    if(vm.count("bulk_viscosity_mode")) 
        this->bulk_viscosity_mode = vm["bulk_viscosity_mode"].as<int>();

    if(vm.count("shear_viscosity_mode")) 
        this->shear_viscosity_mode = vm["shear_viscosity_mode"].as<int>();

    if(vm.count("baryon_density_mode")) 
        this->baryon_density_mode = vm["baryon_density_mode"].as<int>();

    if(vm.count("baryon_diffusion_mode")) 
        this->baryon_diffusion_mode = vm["baryon_diffusion_mode"].as<int>();
    
    if(vm.count("electric_density_mode")) 
        this->electric_density_mode = vm["electric_density_mode"].as<int>();

    if(vm.count("electric_diffusion_mode")) 
        this->electric_diffusion_mode = vm["electric_diffusion_mode"].as<int>();

    if(vm.count("strangeness_density_mode")) 
        this->strangeness_density_mode = vm["strangeness_density_mode"].as<int>();

    if(vm.count("strangeness_diffusion_mode"))
        this->strangeness_diffusion_mode = vm["strangeness_diffusion_mode"].as<int>();

    if(vm.count("axial_density_mode")) 
        this->axial_density_mode = vm["axial_density_mode"].as<int>();

    if(vm.count("axial_diffusion_mode")) 
        this->axial_diffusion_mode = vm["axial_diffusion_mode"].as<int>();

    if(vm.count("electromagnetic_field_mode")) 
        this->electromagnetic_field_mode = vm["electromagnetic_field_mode"].as<int>();

    if(vm.count("nucleon_field_mode")) 
        this->nucleon_field_mode = vm["nucleon_field_mode"].as<int>();

    if (vm.count("eos")) 
        this->eos = vm["eos"].as<int>();
    
    if (vm.count("integrator")) 
        this->integrator = vm["integrator"].as<int>();

    if (vm.count("switching")) 
        this->switching = vm["switching"].as<int>();

    if (vm.count("save_evolution")) 
        this->save_evolution = vm["save_evolution"].as<int>();

    if (vm.count("save_evolution_step")) 
        this->save_evolution_step = vm["save_evolution_step"].as<int>();



    if (vm.count("initial_time")) 
        this->initial_time = vm["initial_time"].as<double>();

    if (vm.count("final_time")) 
        this->final_time = vm["final_time"].as<double>();

    if (vm.count("time_step")) 
        this->time_step = vm["time_step"].as<double>();

    if (vm.count("x_min")) 
        this->x_min = vm["x_min"].as<double>();

    if (vm.count("y_min")) 
        this->y_min = vm["y_min"].as<double>();

    if (vm.count("eta_min")) 
        this->eta_min = vm["eta_min"].as<double>();

    if (vm.count("x_max")) 
        this->x_max = vm["x_max"].as<double>();

    if (vm.count("y_max")) 
        this->y_max= vm["y_max"].as<double>();

    if (vm.count("eta_max")) 
        this->eta_max = vm["eta_max"].as<double>();

    if (vm.count("hx")) 
        this->hx = vm["hx"].as<double>();

    if (vm.count("hy")) 
        this->hy = vm["hy"].as<double>();

    if (vm.count("heta")) 
        this->heta = vm["heta"].as<double>();

    if (vm.count("tsw")) 
        this->tsw = vm["tsw"].as<double>()/hbarc;

    if (vm.count("esw")) 
        this->esw = vm["esw"].as<double>()/hbarc;

    if (vm.count("energy")) 
        this->energy = vm["energy"].as<double>();

    
    if (vm.count("eos_path")) 
        this->eos_path = vm["eos_path"].as<std::string>();

    if (vm.count("ic_path")) 
        this->ic_path = vm["ic_path"].as<std::string>();

    if (vm.count("surface_path")) 
        this->surface_path = vm["surface_path"].as<std::string>();

    if (vm.count("spec_path")) 
        this->spec_path = vm["spec_path"].as<std::string>();

    if (vm.count("data_path")) {
        this->data_path = vm["data_path"].as<std::string>();
        system(("mkdir -p "+this->data_path).c_str());
    }
    // ELETOROMAGNTEST

    if (vm.count("sigmat")) 
        this->sigmaT = vm["sigmat"].as<double>();

    if (vm.count("tauvt")) 
        this->tauvT = vm["tauvt"].as<double>();


    //std::cout<<"E"<<std::endl;
    if(this->integrator == 0){
        rkn = 1;
    
        rk1 = new double[rkn];
        rk1[0] = 1.;

        rk2 = new double[rkn];
        rk2[0] = 1.;
    }


    if(this->integrator == 1){
        rkn = 2;
    
        rk1 = new double[rkn];
        rk1[0] = 0.;
        rk1[1] = 1.;

        rk2 = new double[rkn];
        rk2[0] = 1./2.;
        rk2[1] = 1./2.;    
    }
    
    
    if(this->integrator == 2){
        rkn = 4;
    
        rk1 = new double[rkn];
        rk1[0] = 0.;
        rk1[1] = 1./2.;
        rk1[2] = 1./2.;
        rk1[3] = 1.;

        rk2 = new double[rkn];
        rk2[0] = 1./6.;
        rk2[1] = 1./3.;
        rk2[2] = 1./3.;
        rk2[3] = 1./6.;
    }

    std::cout <<" Selected Parameters: \n";
    std::cout <<" hydrodynamic_mode = " << hydrodynamic_mode << " \n"
              <<" reset_velocity = " << reset_velocity << " \n"
              <<" bulk_viscosity_mode = " << bulk_viscosity_mode << " \n"
              <<" shear_viscosity_mode = " << shear_viscosity_mode << " \n"
              <<" baryon_density_mode = " << baryon_density_mode << " \n"
              <<" baryon_diffusion_mode = " << baryon_diffusion_mode << " \n"
              <<" electric_density_mode = " << electric_density_mode << " \n"
              <<" electric_diffusion_mode = " << electric_diffusion_mode << " \n"
              <<" electromagnetic_field_mode = " << electromagnetic_field_mode << " \n"
              <<" eos = " << eos << " \n"
              <<" integrator = " << integrator << " \n"
              <<" switching = " << switching << " \n"
              <<" save_evolution = " << save_evolution << " \n"
              <<" initial_time = " << initial_time << " \n"
              <<" final_time = " << final_time << " \n"
              <<" time_step = " << time_step << " \n"
              <<" x_min = " << x_min << " \n"
              <<" y_min = " << y_min << " \n"
              <<" eta_min = " << eta_min << " \n"
              <<" x_max = " << x_max << " \n"
              <<" y_max = " << y_max << " \n"
              <<" eta_max = " << eta_max << " \n"
              <<" tsw = " << tsw*hbarc << " \n"
              <<" save_evolution_step = " << save_evolution_step  << " \n"
              <<" hx = " << hx << " \n"
              <<" hy = " << hy << " \n"
              <<" heta = "<< heta << " \n"
              <<" eos_path = " << eos_path << " \n"
              <<" ic_path = " << ic_path << " \n"
              <<" surface_path = " << surface_path << " \n"
              <<" data_path = "<< data_path << "\n"
              <<" sigmat = " << sigmaT << " \n"
              <<" tauvt = " << tauvT << std::endl;
    std::cout<<"#######################################################################################"<<std::endl;
    std::cout<<"#######################################################################################"<<std::endl;
}*/

// src/globals.cpp
#include "globals.h"

#include "cxxopts.h"
#include <fstream>
#include <string>
#include <iostream>
#include <unordered_map>
#include <cctype>
#include <algorithm>

// Note: Globals members must be declared in globals.h.
// This file implements the Globals constructor and keeps behavior similar to the original.

Globals::Globals(int argc, char** argv){
    // ----------------------------
    // Define command-line options
    // ----------------------------
    cxxopts::Options options("PRAIA",
        "PRAIA is a viscous Resistive mAgnetohydrodynamIc simulAtor\n\n"
        "Usage:\n  " + std::string(argv[0]) + " <config_file.cfg>\n\n"
        "where <config_file.cfg> can have the following args (also accept command-line overrides):\n"
    );
    // add options (kept short and long names same as original)
    options.add_options()
        ("help", "Show help")

        ("hydrodynamic_mode", R"(
    Hydrodynamic Mode
    [DEFAULT = 0]

    0 - Hydrodynamic Test
    1 - AMPT Genesis Initial Conditions
    )", cxxopts::value<int>())

        ("backreaction", R"(
    Backreaction of fields on the fluid
    [DEFAULT = 1]

    0 - Off
    1 - On
    )", cxxopts::value<int>())

        ("system_dynamics_mode", R"(
    System Dynamics Mode
    [DEFAULT = 0]

    0 - Original implementation
    2 - Experimental matrix implementation in systemdynamics_2
    3 - Reduced matrix implementation in systemdynamics_3
    )", cxxopts::value<int>())

        ("reset_velocity", R"(
    Resets initial velocities to 0
    [DEFAULT = 0]

    0 - Off
    1 - On
    )", cxxopts::value<int>())

        ("bulk_viscosity_mode", R"(
    Bulk Viscosity Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On, but resets to 0
    )", cxxopts::value<int>())

        ("shear_viscosity_mode", R"(
    Shear Viscosity Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On, but resets to 0
    )", cxxopts::value<int>())

        ("baryon_density_mode", R"(
    Baryon Density Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On, but resets to 0
    )", cxxopts::value<int>())

        ("baryon_diffusion_mode", R"(
    Baryon Diffusion Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On, but resets to 0
    )", cxxopts::value<int>())

        ("electric_density_mode", R"(
    Electric Density Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On, but resets to 0
    )", cxxopts::value<int>())

        ("electric_diffusion_mode", R"(
    Electric Diffusion Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    )", cxxopts::value<int>())

        ("strangeness_density_mode", R"(
    Strangeness Density Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On, but resets to 0
    )", cxxopts::value<int>())

        ("strangeness_diffusion_mode", R"(
    Strangeness Diffusion Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On, but resets to 0
    )", cxxopts::value<int>())

        ("axial_density_mode", R"(
    Axial Density Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On, but resets to 0
    )", cxxopts::value<int>())

        ("axial_diffusion_mode", R"(
    Axial Diffusion Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On, but resets to 0
    )", cxxopts::value<int>())

        ("electromagnetic_field_mode", R"(
    Electromagnetic Field Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On + External Field
    )", cxxopts::value<int>())

        ("nucleon_field_mode", R"(
    Nucleon Field Mode
    [DEFAULT = 0]

    0 - Off
    1 - On
    2 - On + External Field
    )", cxxopts::value<int>())

        ("eos", R"(
    Equation of State Kind
    [DEFAULT = 0]

    0 - 1D Ideal Gas EOS
    1 - 1D Table Format EOS
    2 - 2D Table Format EOS (Only for baryon evolution)
    3 - 4D Table in e, n_B, n_Q and n_5, written by EoS_Q5 (BEST_EOS_Q5). eos_path is the file
    4 - Massless quarks and gluons with mu_B, mu_Q and mu_5, for tests

    Note: eos = 2 only works when evolve_baryon is 1. Units must be fm
    )", cxxopts::value<int>())

        ("integrator", R"(
    ODE Integrator Method
    [DEFAULT = 1]

    1 - Second Order Runge Kutta
    2 - Fourth Order Runge Kutta
    3 - Implicit Method [Not Implemented]
    )", cxxopts::value<int>())

        ("switching", R"(
    This flag indicates if PRAIA must calculate and output the switching surface
    [DEFAULT = 1]

    0 - No
    1 - Yes [with Temperature]
    2 - Yes [with Energy Density]

    When this flag is 1, you can define the output path using surface_path flag
    )", cxxopts::value<int>())

        ("save_evolution", R"(
    This flag indicates if PRAIA must save hydro data
    [DEFAULT = 0]

    0 - No
    1 - Yes

    When this flag is 1, you can pass the output time step range using save_evolution
    )", cxxopts::value<int>())

        ("save_evolution_step", R"(
    Save evolution step (integer)
    [No Default]
    )", cxxopts::value<int>())

        ("transport_diagnostics_mode", R"(
    Export diffusion Knudsen/inverse-Reynolds numbers and field projections
    [DEFAULT = 0]

    0 - Off (preserve the legacy evolution-file columns)
    1 - On
    )", cxxopts::value<int>())

        ("initial_time", R"(
    Initial Time (fm)
    [Default = 1]
    )", cxxopts::value<double>())

        ("final_time", R"(
    Final Time (fm)
    [Default = 10.]
    )", cxxopts::value<double>())

        ("time_step", R"(
    Time Step (fm)
    [Default = 0.1]
    )", cxxopts::value<double>())

        ("x_min", R"(
    Minimum Grid Size in X dim (fm)
    [Default = -10]
    )", cxxopts::value<double>())

        ("y_min", R"(
    Minimum Grid Size in Y dim (fm)
    [Default = -10]
    )", cxxopts::value<double>())

        ("eta_min", R"(
    Minimum Grid Size in ETA dim
    [Default = -6]
    )", cxxopts::value<double>())

        ("x_max", R"(
    Maximum Grid Size in X dim (fm)
    [Default = 10]
    )", cxxopts::value<double>())

        ("y_max", R"(
    Maximum Grid Size in Y dim (fm)
    [Default = 10]
    )", cxxopts::value<double>())

        ("eta_max", R"(
    Maximum Grid Size in ETA dim
    [Default = 6]
    )", cxxopts::value<double>())

        ("tsw", R"(
    Switching Temperature (GeV)
    [Default = 0.14]
    )", cxxopts::value<double>())

        ("esw", R"(
    Switching Energy (GeV)
    [Default = 0.14]
    )", cxxopts::value<double>())

        ("energy", R"(
    Collision Energy (GeV)
    [Default = 200]
    )", cxxopts::value<double>())

        ("hx", R"(
    smoothing length (fm)
    [Default = 0.1]
    )", cxxopts::value<double>())

        ("hy", R"(
    smoothing length (fm)
    [Default = 0.1]
    )", cxxopts::value<double>())

        ("heta", R"(
    smoothing length (fm)
    [Default = 0.1]
    )", cxxopts::value<double>())

        ("eos_path", R"(
    Equation of State File Path
    (use when eos points to table)
    )", cxxopts::value<std::string>())

        ("ic_path", R"(
    Initial Condition File Path
    )", cxxopts::value<std::string>())

        ("spec_path", R"(
    Nucleons File Path
    )", cxxopts::value<std::string>())

        ("surface_path", R"(
    Switching Hypersurface OutFile
    )", cxxopts::value<std::string>())

        ("data_path", R"(
    Data path for outputs (will be created if missing)
    )", cxxopts::value<std::string>())

        ("sigmat", R"(
    sigma^E_Q/T, electric conductivity of the electric current (conductivity_mode = 0)
    [DEFAULT = 1]
    )", cxxopts::value<double>())

        ("sigmab", R"(
    sigma^B_Q/T, magnetic conductivity of the electric current
    [DEFAULT = 0]
    )", cxxopts::value<double>())

        ("tauvt", R"(
    C in tau_V = C/T, default for tauvt_b, tauvt_q and tauvt_5
    [DEFAULT = 1]
    )", cxxopts::value<double>())

        ("sigmat_b", R"(
    sigma^E_B/T, electric conductivity of the baryon current (conductivity_mode = 0)
    [DEFAULT = 0]
    )", cxxopts::value<double>())

        ("sigmab_b", R"(
    sigma^B_B/T, magnetic conductivity of the baryon current
    [DEFAULT = 0]
    )", cxxopts::value<double>())

        ("kappa_bb", R"(
    kappa_BB/T^2, charge diffusion matrix (symmetric)
    [DEFAULT = 0]
    )", cxxopts::value<double>())

        ("kappa_bq", R"(
    kappa_BQ/T^2
    [DEFAULT = 0]
    )", cxxopts::value<double>())

        ("kappa_qq", R"(
    kappa_QQ/T^2
    [DEFAULT = 0]
    )", cxxopts::value<double>())

        ("kappa_b_mode", R"(
    Baryon diffusion coefficient kappa_BB
    [DEFAULT = 0]
    0 - kappa_BB = kappa_bb T^2
    1 - Kinetic, kappa_BB = C_B/T |n_B| max(0, coth(|mu_B|/T)/3 - |n_B| T/(e+P))
    )", cxxopts::value<int>())

        ("kappa_b_coeff", R"(
    C_B of the kinetic kappa_BB (kappa_b_mode = 1)
    [DEFAULT = tauvt_b]
    )", cxxopts::value<double>())

        ("surface_format", R"(
    Columns of the switching hypersurface file
    [DEFAULT = 1]
    0 - The 54 original columns
    1 - 75 columns, with vorticity, kappa and tau_V at the end
    )", cxxopts::value<int>())

        ("vd2_max", R"(
    Causal floor of tau_V: tau_V is multiplied by max(1, v_d^2/vd2_max), 0 < vd2_max < 1
    [DEFAULT = 0]
    0 - Off
    )", cxxopts::value<double>())

        ("participant_field_mode", R"(
    Initial electromagnetic field and current of the participant protons
    [DEFAULT = 1]
    0 - Point proton, smoothed with a spline (field_smearing_t, field_smearing_eta)
    1 - Gaussian proton of width proton_sigma, also used for the spectators
    )", cxxopts::value<int>())

        ("proton_sigma", R"(
    Width of the Gaussian proton per axis, in its rest frame (fm), participant_field_mode = 1
    [DEFAULT = 0.485]
    )", cxxopts::value<double>())

        ("field_smearing_t", R"(
    h of the smoothing spline in x and y (fm), participant_field_mode = 0
    [DEFAULT = 0.8]
    )", cxxopts::value<double>())

        ("field_smearing_eta", R"(
    h of the smoothing spline in eta, participant_field_mode = 0
    [DEFAULT = 0.8]
    )", cxxopts::value<double>())

        ("field_gradient_mode", R"(
    SPH derivatives of the electromagnetic field
    [DEFAULT = 1]
    0 - Symmetric form in both Maxwell equations
    1 - Energy-conserving form
    )", cxxopts::value<int>())

        ("vacuum_field_mode", R"(
    Field-only particles around the fluid, for hydrodynamic_mode = 1 and field_gradient_mode = 1
    [DEFAULT = 1]
    0 - Off
    1 - On
    )", cxxopts::value<int>())

        ("vacuum_radius", R"(
    Transverse radius of the vacuum (fm)
    [DEFAULT = 0: fluid radius + final_time - initial_time + 1 fm]
    )", cxxopts::value<double>())

        ("vacuum_absorb_width", R"(
    Width of the outer layer that absorbs the field (fm)
    [DEFAULT = 3]
    )", cxxopts::value<double>())

        ("vacuum_absorb_rate", R"(
    Absorption rate at the outer boundary (1/fm)
    [DEFAULT = 4]
    )", cxxopts::value<double>())

        ("tauvt_b", R"(
    C_B in tau_V = C_B/T for the baryon diffusion
    [DEFAULT = tauvt]
    )", cxxopts::value<double>())

        ("tauvt_q", R"(
    C_Q in tau_V = C_Q/T for the electric diffusion
    [DEFAULT = tauvt]
    )", cxxopts::value<double>())

        ("anomalous_current_mode", R"(
    Anomalous currents: CME, CSE and the axial source C E.B (needs axial_density_mode >= 1)
    Independent of sigmab and sigmab_b
    [DEFAULT = 0]
    0 - Off
    1 - On
    )", cxxopts::value<int>())

        ("n5_over_s", R"(
    Initial axial charge density, n_5 = n5_over_s*s (axial_initial_mode = 0)
    [DEFAULT = 0]
    )", cxxopts::value<double>())

        ("axial_initial_mode", R"(
    Initial axial charge, with hydrodynamic_mode = 1 and axial_density_mode >= 1
    [DEFAULT = 0]
    0 - n_5 = n5_over_s*s
    1 - One flux tube of gluon fields per nucleon-nucleon collision, with a random sign. The fields last 1/Q_s
    2 - The same, with the fields constant for axial_tube_time (arXiv:1711.02496, Eq. 23)
    3 - Fluctuations of the glasma, with random signs over distances of 1/Q_s and Q_s from the energy density
        of the fluid (arXiv:1708.08625, Eq. 5.3)
    )", cxxopts::value<int>())

        ("axial_seed", R"(
    Seed of the signs of the flux tubes, or of the random field of axial_initial_mode = 3
    [DEFAULT = 1]
    )", cxxopts::value<int>())

        ("axial_tube_radius", R"(
    Radius of the flux tubes (fm)
    [DEFAULT = 1]
    )", cxxopts::value<double>())

        ("axial_tube_time", R"(
    Duration of the color fields (fm), axial_initial_mode = 2
    [DEFAULT = 0.6]
    )", cxxopts::value<double>())

        ("axial_qs2", R"(
    Saturation scale Q_s^2 (GeV^2), axial_initial_mode = 1 and 2
    [DEFAULT = 0: 1.25 (energy/200)^0.3]
    )", cxxopts::value<double>())

        ("axial_alpha_s", R"(
    Strong coupling of the glasma, axial_initial_mode = 3
    [DEFAULT = 0.3]
    )", cxxopts::value<double>())

        ("sigma_nn", R"(
    Inelastic nucleon-nucleon cross section (mb), for the number of flux tubes
    [DEFAULT = 0: from the collision energy, 30.8 mb at 7.7 GeV to 42 mb at 200 GeV]
    )", cxxopts::value<double>())

        ("tauvt_5", R"(
    C_5 in tau_V = C_5/T for the axial diffusion
    [DEFAULT = tauvt]
    )", cxxopts::value<double>())

        ("conductivity_mode", R"(
    Electric conductivity of the diffusion currents
    [DEFAULT = 0]
    0 - Free, from sigmat and sigmat_b
    1 - Equilibrium consistent, sigma^E_X = kappa_XQ/T
    )", cxxopts::value<int>())

        ("charge_eos_mode", R"(
    Chemical potentials of the charges that the EoS does not provide
    [DEFAULT = 0]
    0 - Only from the EoS
    1 - Linear closure, mu_X/T = n_X/(chi_X T^3)
    )", cxxopts::value<int>())

        ("chi_b", R"(
    chi_B/T^2 of the linear closure
    [DEFAULT = 1/3]
    )", cxxopts::value<double>())

        ("chi_q", R"(
    chi_Q/T^2 of the linear closure
    [DEFAULT = 2/3]
    )", cxxopts::value<double>())

        ("bulk_zeta_over_s_amplitude", R"(
    Bulk zeta/s amplitude used in the hydrodynamic_mode = 1 parametrization
    )", cxxopts::value<double>())

        ("eta_shear_over_s", R"(
    Shear eta/s used in the hydrodynamic_mode = 1 parametrization
    )", cxxopts::value<double>())

        ("K", R"(
    K (double)
    )", cxxopts::value<double>())

        ("K_nb", R"(
    K_nb (double)
    )", cxxopts::value<double>())
    ;

    
    
    /*options.add_options()
        ("help", "Show help")
        ("hydrodynamic_mode", "Hydrodynamic Mode", cxxopts::value<int>())
        ("reset_velocity", "Resets initial velocities to 0", cxxopts::value<int>())
        ("bulk_viscosity_mode", "Bulk Viscosity Mode", cxxopts::value<int>())
        ("shear_viscosity_mode", "Shear Viscosity Mode", cxxopts::value<int>())
        ("baryon_density_mode", "Baryon Density Mode", cxxopts::value<int>())
        ("baryon_diffusion_mode", "Baryon Diffusion Mode", cxxopts::value<int>())
        ("electric_density_mode", "Electric Density Mode", cxxopts::value<int>())
        ("electric_diffusion_mode", "Electric Diffusion Mode", cxxopts::value<int>())
        ("strangeness_density_mode", "Strangeness Density Mode", cxxopts::value<int>())
        ("strangeness_diffusion_mode", "Strangeness Diffusion Mode", cxxopts::value<int>())
        ("axial_density_mode", "Axial Density Mode", cxxopts::value<int>())
        ("axial_diffusion_mode", "Axial Diffusion Mode", cxxopts::value<int>())
        ("electromagnetic_field_mode", "Electromagnetic Field Mode", cxxopts::value<int>())
        ("nucleon_field_mode", "Nucleon Field Mode", cxxopts::value<int>())

        ("eos", "Equation of State Kind", cxxopts::value<int>())
        ("integrator", "ODE Integrator Method", cxxopts::value<int>())
        ("switching", "Calculate switching surface", cxxopts::value<int>())
        ("save_evolution", "Save hydro data", cxxopts::value<int>())
        ("save_evolution_step", "Save evolution step", cxxopts::value<int>())

        ("initial_time", "Initial Time (fm)", cxxopts::value<double>())
        ("final_time", "Final Time (fm)", cxxopts::value<double>())
        ("time_step", "Time Step (fm)", cxxopts::value<double>())

        ("x_min", "Minimum Grid Size in X (fm)", cxxopts::value<double>())
        ("y_min", "Minimum Grid Size in Y (fm)", cxxopts::value<double>())
        ("eta_min", "Minimum Grid Size in ETA", cxxopts::value<double>())
        ("x_max", "Maximum Grid Size in X (fm)", cxxopts::value<double>())
        ("y_max", "Maximum Grid Size in Y (fm)", cxxopts::value<double>())
        ("eta_max", "Maximum Grid Size in ETA", cxxopts::value<double>())

        ("hx", "smoothing length hx (fm)", cxxopts::value<double>())
        ("hy", "smoothing length hy (fm)", cxxopts::value<double>())
        ("heta", "smoothing length heta (fm)", cxxopts::value<double>())

        ("tsw", "Switching Temperature (GeV)", cxxopts::value<double>())
        ("esw", "Switching Energy (GeV)", cxxopts::value<double>())
        ("energy", "Collision Energy (GeV)", cxxopts::value<double>())

        ("eos_path", "Equation of State File Path", cxxopts::value<std::string>())
        ("ic_path", "Initial Condition File Path", cxxopts::value<std::string>())
        ("spec_path", "Nucleons File Path", cxxopts::value<std::string>())
        ("surface_path", "Switching Hypersurface OutFile", cxxopts::value<std::string>())
        ("data_path", "Data path", cxxopts::value<std::string>())

        ("sigmat", "sigmaT", cxxopts::value<double>())
        ("bulk_zeta_over_s_amplitude", "Bulk zeta/s amplitude", cxxopts::value<double>())
        ("eta_shear_over_s", "Shear eta/s", cxxopts::value<double>())
        ("tauvt", "tauvT", cxxopts::value<double>())
    ;*/

    // parse command-line
    cxxopts::ParseResult result;
    try {
        result = options.parse(argc, argv);
    } catch (const std::exception &ex) {
        std::cerr << "Error parsing command line: " << ex.what() << std::endl;
        std::cerr << options.help() << std::endl;
        exit(1);
    }

    if (result.count("help")) {
        std::cout << options.help() << std::endl;
        exit(0);
    }

    if (argc == 1) {
        std::cout << "No input file. Usage:\n  " << argv[0] << " <config_file.cfg>\n";
        std::cout << "For more informations, see the README or type\n";
        std::cout << "  " << argv[0] << " --help\n";
        exit(1);
    }

    // ------------------------
    // parse config file into map
    // ------------------------
    std::unordered_map<std::string,std::string> cfg;
    {
        std::string cfg_path = argv[1];
        std::ifstream cfg_file(cfg_path);
        if (cfg_file) {
            auto trim = [&](std::string &s) {
                // trim both ends
                while (!s.empty() && std::isspace((unsigned char)s.front())) s.erase(0,1);
                while (!s.empty() && std::isspace((unsigned char)s.back())) s.pop_back();
            };

            std::string line;
            while (std::getline(cfg_file, line)) {
                // remove comments after '#'
                auto pos = line.find('#'); if (pos != std::string::npos)
                    line = line.substr(0, pos);

                trim(line);
                if (line.empty()) continue;

                auto eq = line.find('=');
                if (eq == std::string::npos) continue;

                std::string key = line.substr(0, eq);
                std::string val = line.substr(eq + 1);

                trim(key);
                trim(val);

                if (!key.empty() && !val.empty()) {
                    // normalize key: remove surrounding spaces (already trimmed)
                    cfg[key] = val;
                }
            }
            cfg_file.close();
        }
    }

    // ------------------------
    // helper accessors: prefer cmdline, then config file, then default
    // ------------------------
    auto has_opt = [&](const std::string &s)->bool {
        return result.count(s) || (cfg.find(s) != cfg.end());
    };

    auto getInt = [&](const std::string &s, int default_val = 0)->int {
        try {
            if (result.count(s)) return result[s].as<int>();
            if (cfg.find(s) != cfg.end()) return std::stoi(cfg[s]);
        } catch (...) {}
        return default_val;
    };

    auto getDbl = [&](const std::string &s, double default_val = 0.0)->double {
        try {
            if (result.count(s)) return result[s].as<double>();
            if (cfg.find(s) != cfg.end()) return std::stod(cfg[s]);
        } catch (...) {}
        return default_val;
    };

    auto getStr = [&](const std::string &s, const std::string &default_val = std::string())->std::string {
        try {
            if (result.count(s)) return result[s].as<std::string>();
            if (cfg.find(s) != cfg.end()) return cfg[s];
        } catch (...) {}
        return default_val;
    };

    // ------------------------
    // assign values to members (keeps same names as your original code)
    // ------------------------

    // integer flags and modes
    this->hydrodynamic_mode       = getInt("hydrodynamic_mode");
    this->backreaction            = getInt("backreaction", 1);
    this->system_dynamics_mode    = getInt("system_dynamics_mode");
    this->reset_velocity          = getInt("reset_velocity");
    this->bulk_viscosity_mode     = getInt("bulk_viscosity_mode");
    this->shear_viscosity_mode    = getInt("shear_viscosity_mode");
    this->baryon_density_mode     = getInt("baryon_density_mode");
    this->baryon_diffusion_mode   = getInt("baryon_diffusion_mode");
    this->electric_density_mode   = getInt("electric_density_mode");
    this->electric_diffusion_mode = getInt("electric_diffusion_mode");
    this->strangeness_density_mode= getInt("strangeness_density_mode");
    this->strangeness_diffusion_mode = getInt("strangeness_diffusion_mode");
    this->axial_density_mode      = getInt("axial_density_mode");
    this->axial_diffusion_mode    = getInt("axial_diffusion_mode");
    this->electromagnetic_field_mode = getInt("electromagnetic_field_mode");
    this->nucleon_field_mode    = getInt("nucleon_field_mode");

    // main params
    this->eos                = getInt("eos");
    this->integrator         = getInt("integrator", 1); // default 1 as in original comment
    this->switching          = getInt("switching", 0);
    this->save_evolution     = getInt("save_evolution");
    this->save_evolution_step= getInt("save_evolution_step");
    this->transport_diagnostics_mode = getInt("transport_diagnostics_mode");

    // doubles
    this->initial_time = getDbl("initial_time", 1.0);
    this->final_time   = getDbl("final_time", 10.0);
    this->time_step    = getDbl("time_step", 0.1);

    this->x_min = getDbl("x_min", -10.0);
    this->y_min = getDbl("y_min", -10.0);
    this->eta_min = getDbl("eta_min", -6.0);
    this->x_max = getDbl("x_max", 10.0);
    this->y_max = getDbl("y_max", 10.0);
    this->eta_max = getDbl("eta_max", 6.0);

    this->hx = getDbl("hx", 0.1);
    this->hy = getDbl("hy", 0.1);
    this->heta = getDbl("heta", 0.1);

    hy = hx;
    heta = hx;

    // switching temps (converted using hbarc constant)
    if (has_opt("tsw")) this->tsw = getDbl("tsw")/hbarc;
    if (has_opt("esw")) this->esw = getDbl("esw")/hbarc;

    this->energy = getDbl("energy", 200.0);

    // string paths
    this->eos_path = getStr("eos_path");
    this->ic_path  = getStr("ic_path");
    this->spec_path= getStr("spec_path");
    this->surface_path = getStr("surface_path");
    this->data_path = getStr("data_path");

    if (!this->data_path.empty()) {
        system(("mkdir -p " + this->data_path).c_str());
    }

    // other doubles
    this->sigmaT = getDbl("sigmat", 1.);
    this->sigmaB = getDbl("sigmab", 0.);
    this->bulk_zeta_over_s_amplitude = getDbl("bulk_zeta_over_s_amplitude", 8.*pi/15.);
    this->eta_shear_over_s = getDbl("eta_shear_over_s", 0.08);
    this->K = getDbl("K", 1.);
    this->K_nb = getDbl("K_nb", 1.);
    this->tauvT  = getDbl("tauvt", 1.);

    // charge diffusion
    this->tauvT_b = getDbl("tauvt_b", this->tauvT);
    this->tauvT_q = getDbl("tauvt_q", this->tauvT);
    this->tauvT_5 = getDbl("tauvt_5", this->tauvT);
    this->n5_over_s = getDbl("n5_over_s", 0.);
    this->axial_initial_mode = getInt("axial_initial_mode", 0);
    this->axial_seed = getInt("axial_seed", 1);
    this->axial_tube_radius = getDbl("axial_tube_radius", 1.);
    this->axial_tube_time = getDbl("axial_tube_time", 0.6);
    this->axial_qs2 = getDbl("axial_qs2", 0.);
    this->axial_alpha_s = getDbl("axial_alpha_s", 0.3);
    this->sigma_nn = getDbl("sigma_nn", 0.);
    this->anomalous_current_mode = getInt("anomalous_current_mode", 0);
    this->sigmaT_b = getDbl("sigmat_b", 0.);
    this->sigmaB_b = getDbl("sigmab_b", 0.);
    this->kappa_bb = getDbl("kappa_bb", 0.);
    this->kappa_bq = getDbl("kappa_bq", 0.);
    this->kappa_qq = getDbl("kappa_qq", 0.);
    this->kappa_b_mode = getInt("kappa_b_mode", 0);
    this->kappa_b_coeff = getDbl("kappa_b_coeff", this->tauvT_b);
    this->vd2_max = getDbl("vd2_max", 0.);
    this->surface_format = getInt("surface_format", 1);
    this->participant_field_mode = getInt("participant_field_mode", 1);
    this->proton_sigma = getDbl("proton_sigma", 0.485);
    this->field_smearing_t = getDbl("field_smearing_t", 0.8);
    this->field_smearing_eta = getDbl("field_smearing_eta", 0.8);
    this->field_gradient_mode = getInt("field_gradient_mode", 1);
    this->vacuum_field_mode = getInt("vacuum_field_mode",
        hydrodynamic_mode == 1 && electromagnetic_field_mode >= 1 && field_gradient_mode == 1 && participant_field_mode == 1);
    this->vacuum_radius = getDbl("vacuum_radius", 0.);
    this->vacuum_absorb_width = getDbl("vacuum_absorb_width", 3.);
    this->vacuum_absorb_rate = getDbl("vacuum_absorb_rate", 4.);
    this->conductivity_mode = getInt("conductivity_mode", 0);
    this->charge_eos_mode = getInt("charge_eos_mode", 0);
    this->chi_b = getDbl("chi_b", 1./3.);
    this->chi_q = getDbl("chi_q", 2./3.);

    if(eos < 0 || eos > 4){
        std::cerr << "Error: eos must be between 0 and 4." << std::endl;
        exit(1);
    }
    validateChargeDiffusion();
    validateAxialCharge();

    if(surface_format != 0 && surface_format != 1){
        std::cerr << "Error: surface_format must be 0 (54 columns) or 1 (75 columns)." << std::endl;
        exit(1);
    }

    if(participant_field_mode != 0 && participant_field_mode != 1){
        std::cerr << "Error: participant_field_mode must be 0 (point proton) or 1 (Gaussian proton)." << std::endl;
        exit(1);
    }
    if(!(proton_sigma > 0.) || !(field_smearing_t > 0.) || !(field_smearing_eta > 0.)){
        std::cerr << "Error: proton_sigma, field_smearing_t and field_smearing_eta must be positive." << std::endl;
        exit(1);
    }

    if(field_gradient_mode != 0 && field_gradient_mode != 1){
        std::cerr << "Error: field_gradient_mode must be 0 (symmetric) or 1 (energy-conserving)." << std::endl;
        exit(1);
    }
    if(vacuum_field_mode >= 1 && electromagnetic_field_mode >= 1
       && (hydrodynamic_mode != 1 || field_gradient_mode != 1 || participant_field_mode != 1)){
        std::cerr << "Error: vacuum_field_mode = 1 needs hydrodynamic_mode = 1, field_gradient_mode = 1 "
                     "and participant_field_mode = 1." << std::endl;
        exit(1);
    }

    if(this->conductivity_mode == 1 && has_opt("sigmat"))
        std::cout << "Warning: sigmat is ignored because conductivity_mode = 1 "
                     "(sigma^E_X = kappa_XQ/T)." << std::endl;

    // ------------------------
    // setup integrator (Runge-Kutta) arrays (keeps original logic)
    // ------------------------
    if(this->integrator == 0){
        rkn = 1;
        rk1 = new double[rkn];
        rk1[0] = 1.;
        rk2 = new double[rkn];
        rk2[0] = 1.;
    }
    else if(this->integrator == 1){
        rkn = 2;
        rk1 = new double[rkn];
        rk1[0] = 0.; rk1[1] = 1.;
        rk2 = new double[rkn];
        rk2[0] = 1./2.; rk2[1] = 1./2.;
    }
    else if(this->integrator == 2){
        rkn = 4;
        rk1 = new double[rkn];
        rk1[0] = 0.;    rk1[1] = 1./2.; rk1[2] = 1./2.; rk1[3] = 1.;
        rk2 = new double[rkn];
        rk2[0] = 1./6.; rk2[1] = 1./3.; rk2[2] = 1./3.; rk2[3] = 1./6.;
    } else {
        // fallback
        rkn = 2;
        rk1 = new double[rkn];
        rk1[0] = 0.; rk1[1] = 1.;
        rk2 = new double[rkn];
        rk2[0] = 1./2.; rk2[1] = 1./2.;
    }

    // ------------------------
    // Print selected parameters (keeps same layout as original)
    // ------------------------
    std::cout <<" Selected Parameters: \n";
    std::cout <<" hydrodynamic_mode = " << hydrodynamic_mode << " \n"
              <<" system_dynamics_mode = " << system_dynamics_mode << " \n"
              <<" reset_velocity = " << reset_velocity << " \n"
              <<" bulk_viscosity_mode = " << bulk_viscosity_mode << " \n"
              <<" shear_viscosity_mode = " << shear_viscosity_mode << " \n"
              <<" baryon_density_mode = " << baryon_density_mode << " \n"
              <<" baryon_diffusion_mode = " << baryon_diffusion_mode << " \n"
              <<" electric_density_mode = " << electric_density_mode << " \n"
              <<" electric_diffusion_mode = " << electric_diffusion_mode << " \n"
              <<" axial_density_mode = " << axial_density_mode << " \n"
              <<" axial_diffusion_mode = " << axial_diffusion_mode << " \n"
              <<" electromagnetic_field_mode = " << electromagnetic_field_mode << " \n"
              <<" backreaction = " << backreaction << " \n"
              <<" nucleon_field_mode = " << nucleon_field_mode << " \n"
              <<" eos = " << eos << " \n"
              <<" integrator = " << integrator << " \n"
              <<" switching = " << switching << " \n"
              <<" save_evolution = " << save_evolution << " \n"
              <<" transport_diagnostics_mode = " << transport_diagnostics_mode << " \n"
              <<" initial_time = " << initial_time << " \n"
              <<" final_time = " << final_time << " \n"
              <<" time_step = " << time_step << " \n"
              <<" x_min = " << x_min << " \n"
              <<" y_min = " << y_min << " \n"
              <<" eta_min = " << eta_min << " \n"
              <<" x_max = " << x_max << " \n"
              <<" y_max = " << y_max << " \n"
              <<" eta_max = " << eta_max << " \n"
              <<" tsw = " << tsw*hbarc << " \n"
              <<" esw = " << esw*hbarc << " \n"
              <<" save_evolution_step = " << save_evolution_step  << " \n"
              <<" hx = " << hx << " \n"
              //<<" hy = " << hy << " \n"
              //<<" heta = "<< heta << " \n"
              <<" eos_path = " << eos_path << " \n"
              <<" ic_path = " << ic_path << " \n"
              <<" surface_path = " << surface_path << " \n"
              <<" data_path = "<< data_path << "\n"
              <<" sigmat = " << sigmaT << " \n"
              <<" sigmab = " << sigmaB << " \n"
              <<" bulk_zeta_over_s_amplitude = " << bulk_zeta_over_s_amplitude << " \n"
              <<" eta_shear_over_s = " << eta_shear_over_s << " \n"
              <<" K = " << K << " \n"
              <<" K_nb = " << K_nb << " \n"
              <<" sigmat_b = " << sigmaT_b << " \n"
              <<" sigmab_b = " << sigmaB_b << " \n"
              <<" kappa_bb = " << kappa_bb << " \n"
              <<" kappa_bq = " << kappa_bq << " \n"
              <<" kappa_qq = " << kappa_qq << " \n"
              <<" kappa_b_mode = " << kappa_b_mode << " \n"
              <<" kappa_b_coeff = " << kappa_b_coeff << " \n"
              <<" vd2_max = " << vd2_max << " \n"
              <<" surface_format = " << surface_format << " \n"
              <<" participant_field_mode = " << participant_field_mode << " \n"
              <<" proton_sigma = " << proton_sigma << " \n"
              <<" field_gradient_mode = " << field_gradient_mode << " \n"
              <<" vacuum_field_mode = " << vacuum_field_mode << " \n"
              <<" vacuum_radius = " << vacuum_radius << " \n"
              <<" vacuum_absorb_width = " << vacuum_absorb_width << " \n"
              <<" vacuum_absorb_rate = " << vacuum_absorb_rate << " \n"
              <<" field_smearing_t = " << field_smearing_t << " \n"
              <<" field_smearing_eta = " << field_smearing_eta << " \n"
              <<" tauvt_b = " << tauvT_b << " \n"
              <<" tauvt_q = " << tauvT_q << " \n"
              <<" tauvt_5 = " << tauvT_5 << " \n"
              <<" n5_over_s = " << n5_over_s << " \n"
              <<" axial_initial_mode = " << axial_initial_mode << " \n"
              <<" axial_seed = " << axial_seed << " \n"
              <<" axial_tube_radius = " << axial_tube_radius << " \n"
              <<" axial_tube_time = " << axial_tube_time << " \n"
              <<" axial_qs2 = " << axial_qs2 << " \n"
              <<" axial_alpha_s = " << axial_alpha_s << " \n"
              <<" sigma_nn = " << sigma_nn << " \n"
              <<" anomalous_current_mode = " << anomalous_current_mode << " \n"
              <<" conductivity_mode = " << conductivity_mode << " \n"
              <<" charge_eos_mode = " << charge_eos_mode << " \n"
              <<" chi_b = " << chi_b << " \n"
              <<" chi_q = " << chi_q << " \n"
              <<" tauvt = " << tauvT << std::endl;
    std::cout<<"#######################################################################################"<<std::endl;

    std::ofstream outfile(data_path+"/config.cfg");

    outfile   <<"#Selected Parameters: \n";
    outfile   <<"hydrodynamic_mode = " << hydrodynamic_mode << " \n"
              <<"system_dynamics_mode = " << system_dynamics_mode << " \n"
              <<"reset_velocity = " << reset_velocity << " \n"
              <<"bulk_viscosity_mode = " << bulk_viscosity_mode << " \n"
              <<"shear_viscosity_mode = " << shear_viscosity_mode << " \n"
              <<"baryon_density_mode = " << baryon_density_mode << " \n"
              <<"baryon_diffusion_mode = " << baryon_diffusion_mode << " \n"
              <<"electric_density_mode = " << electric_density_mode << " \n"
              <<"electric_diffusion_mode = " << electric_diffusion_mode << " \n"
              <<"axial_density_mode = " << axial_density_mode << " \n"
              <<"axial_diffusion_mode = " << axial_diffusion_mode << " \n"
              <<"electromagnetic_field_mode = " << electromagnetic_field_mode << " \n"
              <<"backreaction = " << backreaction << " \n"
              <<"nucleon_field_mode = " << nucleon_field_mode << " \n"
              <<"eos = " << eos << " \n"
              <<"integrator = " << integrator << " \n"
              <<"switching = " << switching << " \n"
              <<"save_evolution = " << save_evolution << " \n"
              <<"transport_diagnostics_mode = " << transport_diagnostics_mode << " \n"
              <<"initial_time = " << initial_time << " \n"
              <<"final_time = " << final_time << " \n"
              <<"time_step = " << time_step << " \n"
              <<"x_min = " << x_min << " \n"
              <<"y_min = " << y_min << " \n"
              <<"eta_min = " << eta_min << " \n"
              <<"x_max = " << x_max << " \n"
              <<"y_max = " << y_max << " \n"
              <<"eta_max = " << eta_max << " \n"
              <<"tsw = " << tsw*hbarc << " \n"
              <<"esw = " << esw*hbarc << " \n"
              <<"save_evolution_step = " << save_evolution_step  << " \n"
              <<"hx = " << hx << " \n"
              //<<"hy = " << hy << " \n"
              //<<"heta = "<< heta << " \n"
              <<"eos_path = " << eos_path << " \n"
              <<"ic_path = " << ic_path << " \n"
              <<"surface_path = " << surface_path << " \n"
              <<"data_path = "<< data_path << "\n"
              <<"sigmat = " << sigmaT << " \n"
              <<"sigmab = " << sigmaB << " \n"
              <<"bulk_zeta_over_s_amplitude = " << bulk_zeta_over_s_amplitude << " \n"
              <<"eta_shear_over_s = " << eta_shear_over_s << " \n"
              <<"K = " << K << " \n"
              <<"K_nb = " << K_nb << " \n"
              <<"sigmat_b = " << sigmaT_b << " \n"
              <<"sigmab_b = " << sigmaB_b << " \n"
              <<"kappa_bb = " << kappa_bb << " \n"
              <<"kappa_bq = " << kappa_bq << " \n"
              <<"kappa_qq = " << kappa_qq << " \n"
              <<"kappa_b_mode = " << kappa_b_mode << " \n"
              <<"kappa_b_coeff = " << kappa_b_coeff << " \n"
              <<"vd2_max = " << vd2_max << " \n"
              <<"surface_format = " << surface_format << " \n"
              <<"participant_field_mode = " << participant_field_mode << " \n"
              <<"proton_sigma = " << proton_sigma << " \n"
              <<"field_gradient_mode = " << field_gradient_mode << " \n"
              <<"vacuum_field_mode = " << vacuum_field_mode << " \n"
              <<"vacuum_radius = " << vacuum_radius << " \n"
              <<"vacuum_absorb_width = " << vacuum_absorb_width << " \n"
              <<"vacuum_absorb_rate = " << vacuum_absorb_rate << " \n"
              <<"field_smearing_t = " << field_smearing_t << " \n"
              <<"field_smearing_eta = " << field_smearing_eta << " \n"
              <<"tauvt_b = " << tauvT_b << " \n"
              <<"tauvt_q = " << tauvT_q << " \n"
              <<"tauvt_5 = " << tauvT_5 << " \n"
              <<"n5_over_s = " << n5_over_s << " \n"
              <<"axial_initial_mode = " << axial_initial_mode << " \n"
              <<"axial_seed = " << axial_seed << " \n"
              <<"axial_tube_radius = " << axial_tube_radius << " \n"
              <<"axial_tube_time = " << axial_tube_time << " \n"
              <<"axial_qs2 = " << axial_qs2 << " \n"
              <<"axial_alpha_s = " << axial_alpha_s << " \n"
              <<"sigma_nn = " << sigma_nn << " \n"
              <<"anomalous_current_mode = " << anomalous_current_mode << " \n"
              <<"conductivity_mode = " << conductivity_mode << " \n"
              <<"charge_eos_mode = " << charge_eos_mode << " \n"
              <<"chi_b = " << chi_b << " \n"
              <<"chi_q = " << chi_q << " \n"
              <<"tauvt = " << tauvT << std::endl;

    outfile.close();

}

// Rejects charge-diffusion settings that are inconsistent, acausal by construction or unsupported.
void Globals::validateChargeDiffusion() const {
    auto fail = [](const std::string &message){
        std::cerr << "Error in the charge diffusion parameters: " << message << std::endl;
        exit(1);
    };

    const bool B_on = baryon_density_mode >= 1 && baryon_diffusion_mode >= 1,
               Q_on = electric_density_mode >= 1 && electric_diffusion_mode >= 1,
               any_kappa = kappa_bb != 0. || kappa_bq != 0. || kappa_qq != 0. || kappa_b_mode == 1;

    if(conductivity_mode != 0 && conductivity_mode != 1)
        fail("conductivity_mode must be 0 or 1.");
    if(charge_eos_mode != 0 && charge_eos_mode != 1)
        fail("charge_eos_mode must be 0 or 1.");

    if(kappa_b_mode != 0 && kappa_b_mode != 1)
        fail("kappa_b_mode must be 0 or 1.");
    if(kappa_b_mode == 1){
        if(kappa_bb != 0. || kappa_bq != 0. || kappa_qq != 0.)
            fail("kappa_b_mode = 1 only supports the baryon charge: kappa_bb, kappa_bq and kappa_qq must be zero.");
        if(!B_on)
            fail("kappa_b_mode = 1 needs baryon_density_mode and baryon_diffusion_mode turned on.");
        if(!(kappa_b_coeff > 0.))
            fail("kappa_b_coeff must be positive.");
        if(eos < 2 && charge_eos_mode != 1)
            fail("kappa_b_mode = 1 with eos = 0 or 1 needs charge_eos_mode = 1, because these EoS do not provide mu_B.");
    }

    if(!(vd2_max >= 0. && vd2_max < 1.))
        fail("vd2_max must be 0 (off) or between 0 and 1, exclusive.");

    // The relative slack only absorbs the rounding of the product.
    if(!(kappa_bb >= 0.) || !(kappa_qq >= 0.) ||
       !(kappa_bq*kappa_bq <= kappa_bb*kappa_qq*(1. + 1e-12)))
        fail("the kappa matrix must be positive semidefinite "
             "(kappa_bb >= 0, kappa_qq >= 0, kappa_bq^2 <= kappa_bb*kappa_qq).");

    if(kappa_bb != 0. && !B_on)
        fail("kappa_bb needs baryon_density_mode and baryon_diffusion_mode turned on.");
    if(kappa_qq != 0. && !Q_on)
        fail("kappa_qq needs electric_density_mode and electric_diffusion_mode turned on.");
    if(kappa_bq != 0. && !(B_on && Q_on))
        fail("kappa_bq needs the density and diffusion modes of both B and Q turned on.");

    if(baryon_diffusion_mode >= 1 && !(tauvT_b > 0.))
        fail("tauvt_b must be positive when baryon_diffusion_mode is on.");
    if(electric_diffusion_mode >= 1 && !(tauvT_q > 0.))
        fail("tauvt_q must be positive when electric_diffusion_mode is on.");
    if(anomalous_current_mode >= 1 && axial_density_mode < 1)
        fail("anomalous_current_mode needs axial_density_mode >= 1.");
    if(axial_diffusion_mode >= 1 && !(tauvT_5 > 0.))
        fail("tauvt_5 must be positive when axial_diffusion_mode is on.");

    // eos >= 3 provides mu_B, mu_Q and mu_5
    if(eos >= 3 && charge_eos_mode == 1)
        fail("charge_eos_mode = 1 cannot be used with eos = 3 or 4, which already provide the chemical potentials.");

    if(charge_eos_mode == 1){
        if(baryon_density_mode >= 1 && eos != 2 && !(chi_b > 0.))
            fail("chi_b must be positive when the linear closure is used for B.");
        if(electric_density_mode >= 1 && !(chi_q > 0.))
            fail("chi_q must be positive when the linear closure is used for Q.");
    } else if(eos <= 2){
        if(kappa_qq != 0. || kappa_bq != 0.)
            fail("kappa_qq and kappa_bq need charge_eos_mode = 1, because this EoS does not provide mu_Q (eos = 3 does).");
        if(kappa_bb != 0. && eos != 2)
            fail("kappa_bb with eos = 0 or 1 needs charge_eos_mode = 1, because these EoS do not provide mu_B.");
    }

    if(eos <= 2 && any_kappa && axial_density_mode >= 1)
        fail("kappa cannot be used with axial_density_mode, because mu_Q then comes from the "
             "axial cubic equation and not from the linear closure. eos = 3 has no such limit.");

    if((system_dynamics_mode == 2 || system_dynamics_mode == 3) &&
       (baryon_diffusion_mode >= 1 || electric_diffusion_mode >= 1 ||
        strangeness_diffusion_mode >= 1 || axial_diffusion_mode >= 1))
        fail("charge diffusion is not supported by system_dynamics_mode = 2 or 3 "
             "(the local matrix is singular). Use system_dynamics_mode = 1.");
}

void Globals::validateAxialCharge() const {
    auto fail = [](const std::string &message){
        std::cerr << "Error in the initial axial charge: " << message << std::endl;
        exit(1);
    };

    if(axial_initial_mode < 0 || axial_initial_mode > 3)
        fail("axial_initial_mode must be 0, 1, 2 or 3.");
    if(axial_initial_mode == 0) return;

    if(axial_density_mode < 1 || hydrodynamic_mode != 1)
        fail("axial_initial_mode = 1, 2 and 3 need axial_density_mode >= 1 and hydrodynamic_mode = 1.");
    if(n5_over_s != 0.)
        fail("n5_over_s must be zero with axial_initial_mode = 1, 2 or 3.");
    if(!(axial_tube_radius > 0.) || !(axial_tube_time > 0.) || !(axial_qs2 >= 0.) || !(sigma_nn >= 0.))
        fail("axial_tube_radius and axial_tube_time must be positive, axial_qs2 and sigma_nn cannot be negative.");
    if(!(axial_alpha_s > 0.)) fail("axial_alpha_s must be positive.");
}
