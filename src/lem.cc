
#include "lem.h"
#include <iostream>

using namespace std;

////////////////////////////////////////////////////////////////////////////////

LEM::LEM(size_t _ngrd, double _Ldomain) :
    ngrd(_ngrd),
    Ldomain(_Ldomain),
    cells(vector<shared_ptr<cell>>(ngrd)) {

    //----------- set cells

    double dx = Ldomain / ngrd;
    for(size_t i=0; i<ngrd; i++) 
        cells[i] = make_shared<cell>(cell(i*dx, i));
        //if(i<ngrd/2)
        //    cells[i] = make_shared<cell>(cell(i*dx, 0.0));
        //else
        //    cells[i] = make_shared<cell>(cell(i*dx, 1.0));
}

////////////////////////////////////////////////////////////////////////////////

// 0   1 | 2  3 | 4   5 
// 0   3 | 1  4 | 2   5 
// 0   3 | 4  1 | 2   5 
// 
// 0   1   2 | 3   4   5 | 6   7   8
// 0   3   6 | 1   4   7 | 2   5   8
// 0   3   6 | 7   4   1 | 2   5   8
// 
// 0   1   2   3 | 4   5   6   7  | 8  9  10  11
// 0   3   6   9 | 1   4   7   10 | 2  5   8  11
// 0   3   6   9 | 10  7   4    1 | 2  5   8  11


void LEM::tripletMap(size_t istart, size_t ntm) {

    cout << endl;
    for(size_t i=0; i<ngrd; i++)
        cout << cells[i]->mixf << "   ";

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

    cout << endl;
    for(size_t i=0; i<ngrd; i++)
        cout << cells[i]->mixf << "   ";
    cout << endl;








    //vector<size_t> a(ntm);
    //cout << endl;
    //for(size_t i=0; i<ntm; i++) {
    //    a[i] = i;
    //    cout << a[i] << "   ";
    //}

    //vector<size_t> b(ntm);
    //size_t i=0;
    //for(size_t j=0; j<ntm; j+=3, i++)
    //    b[i] = j;
    //for(int j=ntm-2; j>0; j-=3, i++)
    //    b[i] = j;
    //for(size_t j=2; j<ntm; j+=3, i++)
    //    b[i] = j;

    //cout << endl;
    //for(size_t i=0; i<ntm; i++)
    //    cout << b[i] << "   ";
    //cout << endl;


}
