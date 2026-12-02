#ifndef _EqSolver_
#define _EqSolver_

#include <eigen3/Eigen/Dense>
#include <iostream>
#include <new>
#include <cstdlib>
#include <math.h>
using namespace Eigen;
using namespace std;

class EqSolver {
public:

EqSolver(MatrixXd&, // matrix coeffs
         VectorXd&); // vector of constants
~EqSolver() = default;

void SystemSet(MatrixXd&,VectorXd&);

VectorXd GaussSolver(bool pivot=false);

VectorXd LUSolver(bool pivot=false);

void IterativeJacobiSolver(Eigen::Matrix<double,Eigen::Dynamic,1>&, // starting solution
                           int itmax, //nb of max iterations
                           double tol); // tolerance on convergence

Eigen::Matrix<double,Eigen::Dynamic,1> IterativeGaussSeidelSolver(Eigen::Matrix<double,Eigen::Dynamic,1>&,int itmax,double tol);

private:
Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic> A; // coefficients matrix
Eigen::Matrix<double,Eigen::Dynamic,1> b; // constants vector
};

#endif
