#ifndef __Interpolator__
#define __Interpolator__
#include <iostream>
#include <vector>
#include <string>
#include <utility>
#include <fstream>
#include "TGraph.h"
#include "TF1.h"
#include "DataPoints.h"
#include "EqSolver.h"

#include <Eigen/Core>
#include <Eigen/Dense>
using namespace Eigen;

using namespace std;

class Interpolator : public DataPoints {
    public:

        // constructors, destructor
        Interpolator() = default; //default constructor (nothing to be done?)
        Interpolator(int N, double* x, double* y); // build DataPoints from C-arrays of x and y values
        Interpolator(const std::vector< std::pair<double,double> >&);
        Interpolator(const std::vector< double>& x, const std::vector< double>& y);
        ~Interpolator(){P.clear();};

        // interpolation methods
        double InterpolateLagrange(double*, double*); // Lagrange interpolation
        double InterpolateNewton(double*, double*); // Newton interpolation
        void InterpolateSpline3(); // spline3
        //double InterpolateSpline3(double*, double*);

        // devolve o valores do polinómio do spline3
        double Polynomial(double*, double*); //override se na classe mãe estiver um virtual
        //double Polynomial(double);
        unsigned int FindInterval(double); //vai dizer entre que pontos é que vai ser feita a interpolação
        void Interpolate();
        // draw points and function
        void Draw(std::string s); // s="Lagrange", "Neville", "Spline3"

        // getters
        TF1* GetFunction(std::string); // s="Neville", "Spline3"

    private:

        std::map<std::string,TF1*> MI; // key="Lagrange", "Newton", "Spline3"
        vector<double> Ksol;
        TF1* interpol_polynomial;
};
#endif
