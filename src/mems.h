#ifndef _mems_
#define _mems_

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
#include "TLatex.h"
#include <iostream>
#include <fstream>
#include <iomanip>

class mems{
    public:
        mems(double, double, double, double, double, double, double, double, Xvar);

        void StormerVerletSolver(double, double,int);
        void EulerSolver(double, double,int);
        void RungeKuttaSolver(double, double,int,int);
        map<string,vector<ODEpoint>> GetDataMap();
        void ChangeParameters(double, double, double, double, double, double, double, double, Xvar);
        double CalcAvg(double, double);
        void Subtract(double);
        double GetMaximum();
        void Abs();
        double GetTime(double, int);
        void ClearMemory();
        //double GetLimitVelocity(double, int);
    private:
        map<string,vector<ODEpoint>> MS; //Solutions!; key: "Verlet" or "Euler" or "Runge" (trapezoidal??)
        function<double(double, double, double)> f[2]; //Two functions associated with the two 1st order ODEs
        double e0; //viscosity constant
        double l; //length
        double r; //radius
        double A; //amplitude (V)
        double w; //freq
        double m; //mass
        double k; //spring constant
        double lambda; //damp coeff
        Xvar x0; //initial conditions
};

#endif
