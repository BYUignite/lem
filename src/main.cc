#include <iostream>
#include "lem.h"

using namespace std;

int main() {
    
    size_t N = 18;
    double Ldomain = 1.0;
    LEM lem(N, Ldomain);

    //for(size_t i=0; i<lem.ngrd; i++ )
    //    cout << endl << lem.cells[i]->mixf;

    lem.tripletMap(3,12);
    auto [istart, ne] = lem.sampleEddy();

    return 0;
}

