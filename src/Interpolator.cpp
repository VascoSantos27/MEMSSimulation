#include <iostream>
#include <vector>
#include <cstdio>
#include <string.h>
#include <algorithm>
#include <fstream>
#include "TF1.h"
#include "TROOT.h"
#include "TApplication.h"
#include "TCanvas.h"
#include "TRootCanvas.h"
#include "DataPoints.h"
#include "Interpolator.h"
#include "TGraph.h"
#include "TMultiGraph.h"

using namespace Eigen;
using namespace std;

Interpolator::Interpolator(const vector<pair<double,double>> &DataSet)  {
  P = DataSet;
}

Interpolator::Interpolator(const std::vector<double> &data_x, const std::vector< double> &data_y)
{
    int n = sizeof(data_x)/sizeof(data_x[0]) + 1;

    for (int i = 0; i < n; i++)
    {
        P[i].first  = data_x[i];
        P[i].second = data_y[i];
    }
}

Interpolator::Interpolator(int N, double* x, double* y)
{
    for (int i = 0; i < N; i++)
    {
        P[i].first  = x[i];
        P[i].second = y[i];
    }
}

TF1* Interpolator::GetFunction(string s)
{
  TF1* F;

  F = MI[s];

  return F;
}

double Interpolator::InterpolateLagrange(double* x, double* par)
{
    int n = P.size();
    double w = 0, term = 1, t = *x;

    for (int j = 0; j < n; j++)
    {
        term = P[j].second;

        for(int k = 0; k < n; k++)
        {
            if (k != j)
            {
                term = term*(t - P[k].first)/(P[j].first - P[k].first);
            }

        }
        w += term;
    }
    return w;
}

double Interpolator::InterpolateNewton(double* x, double* par)
{
    double w = 0;
    int n = P.size(); //Número de pontos
    double a[n], X[n]; //Vetores que guardam os pontos e os coeficientes

    for(int i=0; i<n; i++) //Store Data points in array form
    {
      X[i] = P[i].first;
      a[i] = P[i].second;
    }

    for(int k=1; k<n; k++) //Get coefficients
    {
      for(int i=k; i<n; i++)
      {
        a[i] = (a[i]-a[k-1])/(X[i]-X[k-1]);
      }
    }

    //Get y value at some x
    w=a[n-1];

    for(int k=1;k<n;k++)
    {
      w = a[n-1-k] + (*x-X[n-1-k])*w;
    }
    return w;
}
void Interpolator::Interpolate() {
    int n = P.size();
    double point_x[n], point_y[n];
    //this->InterpolateSpline3();

    for(int i=0; i<n; i++) //Store Data points in array form
    {
        point_x[i] = P[i].first;
        point_y[i] = P[i].second;
    }

	float Xmin=point_x[0];
	float Xmax=point_x[n-1];

	this->InterpolateSpline3();

	interpol_polynomial = new TF1("InterpolatorPolynomial", this, &Interpolator::Polynomial, Xmin, Xmax, 0);
}

double Interpolator::Polynomial(double *x, double *par) {
//double Interpolator::Polynomial(double xx) {
    double A;
    int k = this->FindInterval(x[0]);
	//int k = this->FindInterval(xx);
    int n = P.size();
    double point_x[n], point_y[n];
    //this->InterpolateSpline3();

    for(int i=0; i<n; i++) //Store Data points in array form
    {
        point_x[i] = P[i].first;
        point_y[i] = P[i].second;
    }

	double deltaX=point_x[k]-point_x[k+1];
	A=  (Ksol[k]/6.0) * (pow(x[0] - point_x[k + 1], 3) / deltaX - (x[0] - point_x[k + 1])*deltaX )
	     -  (Ksol[k + 1]/6.0) * (pow(x[0] - point_x[k], 3) / deltaX - (x[0] - point_x[k])*deltaX )
		 +(point_y[k]*(x[0] - point_x[k+1])-point_y[k+1]*(x[0] - point_x[k]))/deltaX;
    return A;
}

void Interpolator::InterpolateSpline3()
{
    int n = P.size(); //Número de pontos
    double X[n], Y[n]; //Vetores que guardam os pontos e os coeficientes
    MatrixXd matrizA(n,n);
    VectorXd matrizb(n);
    VectorXd K(n);

    for(int i=0; i<n; i++) //Store Data points in array form
    {
      X[i] = P[i].first;
      Y[i] = P[i].second;
    }

    matrizA.setZero();

    for (int row = 1; row < n-1; ++row) {
		for (int col = 1; col < n-1; ++col) {
			if(col==row){
				matrizA(row,col) = 2*(X[row-1]-X[row+1]);
			}
			if(col==row+1){
				matrizA(row,col) = (X[row]-X[row+1]);
			}
			if(col==row-1){
				matrizA(row,col) = (X[row-1]-X[row]);
			}
		}
	}
    matrizA(0,0)=1;
    matrizA(n-1,n-1)=1;

    for (int row = 1; row < n-1; row++) {
		matrizb(row)= 6.0*((Y[row-1]-Y[row])/(X[row-1]-X[row]) - (Y[row]-Y[row+1])/(X[row]-X[row+1]));
	}

    matrizb(0)=0;
    matrizb(n-1)=0;

    K=matrizA.lu().solve(matrizb);
    for (int i = 0; i < n; i++) { //copiar a soluçao para o Ksol
		Ksol.push_back(K(i));
        cout<<"K"<<i<<" = "<<Ksol[i]<<endl;

	}
}

unsigned int Interpolator::FindInterval(double x) {
    int n = P.size();
    double X[n], Y[n];
    for(int i=0; i<n; i++) //Store Data points in array form
    {
      X[i] = P[i].first;
      Y[i] = P[i].second;
    }
    int left_index=0;
    for (int i = 0; i < n; i++) {
        if(x>=X[i] && x < X[i+1] ){
            left_index=i;
        }
    }
    return left_index;
}


void Interpolator::Draw(string s)
{
    TCanvas* c = new TCanvas("c", "Interpolation", 0, 0, 800, 600);
    string answer;

    if (s == "L")
    {
        TF1* interpFunc1 = new TF1("interpFunc", this, &Interpolator::InterpolateLagrange, 0.65, 9.711, 0);
        MI.insert(make_pair(s, interpFunc1));
        MI[s]->SetLineColor(kBlue+1);
        MI[s]->SetTitle("Lagrange Interpolation ;t(s); Angular Velocity (rad/s)");

        TGraph* dots = new TGraph();
        dots->SetMarkerColor(2);
        dots->SetMarkerStyle(21);

        for(int i=0; i<sizeof(P); i++)
        {
          dots->SetPoint(i, P[i].first, P[i].second);
        }

        MI[s]->Draw("L");
        dots->Draw("P");

        c->Print("./plots/Lagrange_Interpolation.png");
    }
    else if (s == "N")
    {
      TF1* interpFunc2 = new TF1("interpFunc", this, &Interpolator::InterpolateNewton, 0.65, 9.711, 0);
      MI.insert(make_pair(s, interpFunc2));
      MI[s]->SetLineColor(kBlue+1);
      MI[s]->SetTitle("Newton Interpolation ;t(s); Angular Velocity (rad/s)");

      TGraph* dots = new TGraph();
      dots->SetMarkerColor(2);
      dots->SetMarkerStyle(21);

      for(int i=0; i<sizeof(P); i++)
      {
        dots->SetPoint(i, P[i].first, P[i].second);
      }

      MI[s]->Draw("L");
      dots->Draw("P");

      c->Print("./plots/Newton_Interpolation.png");
    }
    else if(s == "S")
    {
        //TF1* interpFunc3 = new TF1("interpFunc", this, interpol_polynomial, 0.65, 9.711, 0);
        //MI.insert(make_pair(s, interpFunc3));
        //MI[s]->SetLineColor(kBlue+1);
        //MI[s]->SetTitle("Cubic Spline Interpolation ;t(s); Angular Velocity (rad/s)");
        TGraph* dots = new TGraph();
        dots->SetMarkerColor(2);
        dots->SetMarkerStyle(21);

        for(int i=0; i<sizeof(P); i++)
        {
          dots->SetPoint(i, P[i].first, P[i].second);
        }

        //MI[s]->Draw("L");
        interpol_polynomial->Draw();
        dots->Draw("P");

        c->Print("./plots/Spline3_Interpolation.png");
    }
    else
    {
        cout << "A opção não é válida!! \n";
    }
}


//Spline 3 código extra
/*for(int l=1; l<=(n-2); l++){
  //matrizb(l)=0; //Arranjar forma de inicializar b a 0, com ::Zero()
  /*if(l==0){matrizb(l)=6*(Y[l+1]-Y[l])/(X[l+1]-X[l]);}
  else if(l==n){matrizb(l)=6*(Y[l+1]-Y[l-1])/(X[l+1]-X[l-1]);}
  else{matrizb(l)=6*(Y[l+1]-Y[l-1])/(X[l+1]-X[l-1]);}*/
  /*if(l==1){matrizb(l)=6*((Y[l+1]-Y[l])/((X[l+1]-X[l-1])*(X[l+1]-X[l-1])));}
  else if(l==(n-2)){matrizb(l)=(-6)*(Y[l]-Y[l-1])/((X[l]-X[l-1])*(X[l]-X[l-1]));}

  else{
    //matrizb(l)=6*((Y[l+1]-Y[l])/((X[l+1]-X[l])*(X[l+1]-X[l-1]))-(Y[l]-Y[l-1])/((X[l]-X[l-1])*(X[l+1]-X[l-1])));
    matrizb(l)=6*(((Y[l-1]-Y[l])/(X[l-1]-X[l]))-((Y[l]-Y[l+1])*(X[l]-X[l+1])));
}

  for(int c=1; c<=(n-2); c++){
    if(l==c){
        //matrizA(l,c)=7;
        matrizA(l,c)=2*(X[l-1]-X[l+1]);
    }
    else if(fabs(l-c)==1){
        if(l<c){
            matrizA(l,c)=(X[l]-X[l+1]);
        }
        else matrizA(l,c)=(X[c]-X[l]);
        //matrizA(l,c)=5;
    }
    }
}*/
//cout<<"Matriz de constantes: \n"<<matrizA<<endl;
//cout<<"Matriz solução: \n"<<matrizb<<endl;
//cout<<"Vetor Solução: \n"<< Ksol<<endl;

//EqSolver Solver = EqSolver(matrizA,matrizb);
//Solver.SystemSet(matrizA,matrizb);
//Eigen::Matrix<double,Eigen::Dynamic,1> sol= Solver.IterativeGaussSeidelSolver(matrizb,10e5,10e-5);


/*
for(int i=1;i<n-1;i++){
  w = sol(i,1)*(pow((*x-X[i+1]),3)/(X[i]-X[i+1])-(*x-X[i+1])*(X[i]-X[i+1]))/6-sol(i+1,1)*(pow((*x-X[i]),3)/(X[i]-X[i+1])-(*x-X[i])*(X[i]-X[i+1]))/6+((Y[i]*(*x-X[i+1]))-(Y[i+1]*(*x-X[i])))/(X[i]-X[i+1]);
}

//cout<<"Matriz de constantes: \n"<<matrizA<<endl;

//cout<<"Vetor posições: "<<P[0].first<<","<<P[0].second<<endl;
*/
