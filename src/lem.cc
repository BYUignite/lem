
#include "lem.h"
#include <iostream>

using namespace std;

////////////////////////////////////////////////////////////////////////////////

LEM::LEM(size_t _ngrd, double _Ldomain) :
    ngrd(_ngrd),
    Ldomain(_Ldomain),
    cells(vector<shared_ptr<cell>>(ngrd)),
    rand01(uniform_real_distribution<double>(0.0, 1.0)) {

    //----------- set cells

    double dx = Ldomain / ngrd;
    for(size_t i=0; i<ngrd; i++) 
        cells[i] = make_shared<cell>(cell(i*dx, i));
        //if(i<ngrd/2)
        //    cells[i] = make_shared<cell>(cell(i*dx, 0.0));
        //else
        //    cells[i] = make_shared<cell>(cell(i*dx, 1.0));

    int seed = -33;
    random_device rd;
    MT = seed<0 ? mt19937(rd()) : mt19937(seed);
}

////////////////////////////////////////////////////////////////////////////////
// Triplet map the vector of cells
// @param istart is the starting cell index of the eddy
// @param ntm is the number of cells in the eddy (should be a multiple of three)
//
// 0   1 | 2  3 | 4   5    initial cells
// 0   3 | 1  4 | 2   5    rearranged, but center is not reversed yet
// 0   3 | 4  1 | 2   5    reverse the center cell
// 
// 0   1   2 | 3   4   5 | 6   7   8
// 0   3   6 | 1   4   7 | 2   5   8
// 0   3   6 | 7   4   1 | 2   5   8
// 
// 0   1   2   3 | 4   5   6   7  | 8  9  10  11
// 0   3   6   9 | 1   4   7   10 | 2  5   8  11
// 0   3   6   9 | 10  7   4    1 | 2  5   8  11

void LEM::tripletMap(size_t istart, size_t ntm) {

    if(ntm %3 != 0) {
        cout << endl << "Error: LEM::tripletMap ntm must be a multiple of 3" << endl;
        exit(0);
    }

    size_t j=0;
    vector<shared_ptr<cell>> bkp(ntm);

    for(size_t i=0;  i<ntm; i+=3, j++)
        bkp[j] = cells[i+istart];
    for(int i=ntm-2; i>0;   i-=3, j++)
        bkp[j] = cells[i+istart];
    for(size_t i=2;  i<ntm; i+=3, j++)
        bkp[j] = cells[i+istart];

    for(size_t i=0; i<ntm; i++)
        cells[i+istart] = bkp[i];

}

////////////////////////////////////////////////////////////////////////////////
// Sample an eddy position (cell index) and size (in cells), which is a multiple of three.
// @return a tuple of the starting index, and number of cells in the eddy.

tuple<size_t, size_t> LEM::sampleEddyLocationSize() {

    uniform_int_distribution<> randi(1, (ngrd-ngrd%3)/3);
    size_t ncellsInEddy = randi(MT)*3;

    randi = uniform_int_distribution<>(0, ngrd-ncellsInEddy);
    size_t eddyLeftCell = randi(MT);

    return {eddyLeftCell, ncellsInEddy};
}

////////////////////////////////////////////////////////////////////////////////
// Sample time of next eddy event
// @return time of next eddy event

double LEM::sampleEddyTime() {

    return 0.0;

}
