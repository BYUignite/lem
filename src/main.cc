#include <iostream>
#include <cmath>
#include "lem.h"

using namespace std;

///////////////////////////////////////////////////////////////////////////////

int main() {
    
    //////////////////////////////

    double Ldomain  = 0.01;         // domain length (m)
    double Li       = Ldomain;      // integral scale (m)
    double k        = 25.0;         // turbulent kinetic energy (m2/s2)
    double nu       = 1.5E-5;       // kinematic viscosity: (m2/s)
    double up = sqrt(2.0/3.0*k);    // uprime (m/s) intermediate for trun  
    double trun     = 5*Li/up;      // run time (s)
    double N_eta    = 10.76;        // T. Smith, S. Menon; CST 128:99-130 1997, https://doi.org/10.1080/00102209708935706
    double C_lambda = 15;           // ibid.

    LEM lem(Ldomain, Li, k, nu, trun, N_eta, C_lambda);

    //////////////////////////////

    //for(size_t i=0; i<lem.ngrd; i++ )
    //    cout << endl << lem.cells[i]->mixf;

    lem.tripletMap(3,12);

    cout << endl;
    for(int i=0; i<50; i++) {
        auto [istart, ne] = lem.sampleEddyLocationSize();
        cout << endl << istart << "  " << ne;
    }
    cout << endl;

    return 0;
}

