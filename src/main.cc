#include <iostream>
#include <cmath>
#include "yaml-cpp/yaml.h"
#include "lem.h"

using namespace std;

///////////////////////////////////////////////////////////////////////////////

int main() {
    
    //////////////////////////////

    YAML::Node inputFile = YAML::LoadFile("../input/input.yaml");

    double Ldomain  = inputFile["params"]["Ldomain"].as<double>();  // domain length (m)
    double Li       = inputFile["params"]["Li"].as<double>();       // integral scale (m)
    double k        = inputFile["params"]["k"].as<double>();        // turbulent kinetic energy (m2/s2)
    double nu       = inputFile["params"]["nu"].as<double>();       // kinematic viscosity: (m2/s)
    double trun     = inputFile["params"]["trun"].as<double>();     // run time (s)
    double N_eta    = inputFile["params"]["N_eta"].as<double>();    // T. Smith, S. Menon; CST 128:99-130 1997, https://doi.org/10.1080/00102209708935706
    double C_lambda = inputFile["params"]["C_lambda"].as<double>(); // ibid.
    double dtfactor = inputFile["params"]["dtfactor"].as<double>(); // timestep size factor

    //////////////////////////////

    LEM lem(Ldomain, Li, k, nu, N_eta, C_lambda, dtfactor);

    //////////////////////////////

    lem.solve(trun);

    return 0;
}

