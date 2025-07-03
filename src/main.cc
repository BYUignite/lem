#include <iostream>
#include "lem.h"

using namespace std;

int main() {
    
    size_t N = 19;
    double Ldomain = 100.0;
    double Li = Ldomain;
    double eta = Ldomain/N*6;
    LEM lem(N, Ldomain, eta, Li);

    //for(size_t i=0; i<lem.ngrd; i++ )
    //    cout << endl << lem.cells[i]->mixf;

    lem.tripletMap(3,12);

    cout << endl;
    for(int i=0; i<100; i++) {
        auto [istart, ne] = lem.sampleEddyLocationSize();
        cout << endl << istart << "  " << ne;
    }
    cout << endl;

    cout << endl << Li << " " << eta << endl;

    return 0;
}

