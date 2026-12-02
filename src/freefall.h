#ifndef _freefall_
#define _freefall_

#include "ODEpoint.h"
#include <map>
#include <functional>
#include <vector>
#include <string>
#include <cmath>
#include "TApplication.h"
#include "TGraph.h"
#include "TRootCanvas.h"
#include "TCanvas.h"
#include "TMultiGraph.h"
#include <iostream>

class freefall{
    public:
        freefall(double,double,double, Xvar);

        void StormerVerletSolver(double, double,int);
        void EulerSolver(double, double,int);
        void RungeKuttaSolver(double, double,int);
        map<string,vector<ODEpoint>> GetDataMap();

        double GetTime(double, int);
        //double GetLimitVelocity(double, int);
    private:
        map<string,vector<ODEpoint>> MS; //Solutions!; key: "Verlet" or "Euler" or "Runge" (trapezoidal??)
        function<double(double, double)> f[2]; //Two functions associated with the two 1st order ODEs
        double m; //mass
        double k; //air resistance coeff
        double g; //gravitiy acc
        Xvar x0; //initial conditions
};

#endif
