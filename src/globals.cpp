#include "globals.hpp"
#include <boost/program_options.hpp>
#include <fstream>
#include <string>

namespace po = boost::program_options;

Globals::Globals(int argc, char** argv){
    po::options_description params("Flag Options");
    params.add_options()
        ("help, h", ("SPACE is a 3D hydrodynamics simulator based SPH method. Usage: type\n\n"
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

        ("spectator_field_mode", po::value<int>(), 
            "Spectator Field Mode\n" 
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

        ("freezeout", po::value<int>(),
            "This flag indicates if SPACE must calculate and output the freezeout/switching surface\n"
            "[DEFAULT = 1]\n\n"
            "0 - No\n"
            "1 - Yes [with Temperature]\n"
            "2 - Yes [with Energy Density]\n"
            "When this flag is 1, you can define the output path using surface_path flag\n")

        ("save_evolution", po::value<int>(),
            "This flag indicates if SPACE must save hydro data\n"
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
        ("tfo", po::value<double>(), "Freeze-Out Temperature (GeV) [Default = 0.14]\n")
        ("efo", po::value<double>(), "Freeze-Out Temperature (GeV) [Default = 0.14]\n")
        ("save_evolution_step", po::value<int>(), "Freezeout Temperature (GeV) [No Default]\n")

        ("energy", po::value<double>(), "Collision Energy (GeV) [Default = 200]\n")

        ("hx", po::value<double>(), "smoothing length (fm) [Default = 0.1]\n")
        ("hy", po::value<double>(), "smoothing length (fm) [Default = 0.1]\n")
        ("heta", po::value<double>(), "smoothing length (fm) [Default = 0.1]\n")

        ("eos_path", po::value<std::string>(), "Equation of State File Path")
        ("ic_path", po::value<std::string>(), "Initial Condition File Path")
        ("spec_path", po::value<std::string>(), "Spectators File Path")
        ("surface_path", po::value<std::string>(), "Freeze-Out Hypersurface OutFile")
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

    if(vm.count("spectator_field_mode")) 
        this->spectator_field_mode = vm["spectator_field_mode"].as<int>();

    if (vm.count("eos")) 
        this->eos = vm["eos"].as<int>();
    
    if (vm.count("integrator")) 
        this->integrator = vm["integrator"].as<int>();

    if (vm.count("freezeout")) 
        this->freezeout = vm["freezeout"].as<int>();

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

    if (vm.count("tfo")) 
        this->tfo = vm["tfo"].as<double>()/hbarc;

    if (vm.count("efo")) 
        this->efo = vm["efo"].as<double>()/hbarc;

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
              <<" freezeout = " << freezeout << " \n"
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
              <<" tfo = " << tfo*hbarc << " \n"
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
}