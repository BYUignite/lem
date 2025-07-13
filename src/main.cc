#include <iostream>
#include <cmath>
#include <string>
#include <filesystem>
#include "yaml-cpp/yaml.h"
#include "lem.h"

using namespace std;
using namespace std::filesystem;

///////////////////////////////////////////////////////////////////////////////

int main(int nargs, char* argv[]) {

    //-------------- create data file
    // in run directory, run code as: ./lem.x caseName
    // will put output in data/caseName

    if(nargs == 1) {
        cerr << "\n\nERROR: run code with caseName argument\n" << endl;
        return 0;
    }
    string dataDir = "../data/" + string(argv[1]) + "/";
    if (exists(dataDir)) remove_all(dataDir);
    create_directory(dataDir);
    
    //-------------- read input file parameters and copy input file

    YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");

    string caseType = inputFile["caseType"].as<string>(); // to use data_combustion or data_scalar
    double Ldomain  = inputFile["Ldomain"].as<double>();  // domain length (m)
    double Li       = inputFile["Li"].as<double>();       // integral scale (m)
    double k        = inputFile["k"].as<double>();        // turbulent kinetic energy (m2/s2)
    double nu       = inputFile["nu"].as<double>();       // kinematic viscosity: (m2/s)
    double tRun     = inputFile["tRun"].as<double>();     // run time (s)
    double N_eta    = inputFile["N_eta"].as<double>();    // T. Smith, S. Menon; CST 128:99-130 1997, https://doi.org/10.1080/00102209708935706
    double C_lambda = inputFile["C_lambda"].as<double>(); // ibid.
    double dtFactor = inputFile["dtFactor"].as<double>(); // timestep size factor
    double dtWrite  = inputFile["dtWrite"].as<double>();  // time between output files

    copy_file("../input/input.yaml", dataDir+"input.yaml", copy_options::overwrite_existing);

    //-------------- setup LEM object

    LEM lem(Ldomain, Li, k, nu, N_eta, C_lambda, dtFactor, dataDir, caseType);

    lem.ldata->writeDataFile("../data/test/", 0.0);

    //-------------- Solve LEM

    //lem.solve(tRun, dtWrite);

    //--------------

    return 0;
}
