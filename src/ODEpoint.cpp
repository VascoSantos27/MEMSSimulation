#include "ODEpoint.h"
#include <iostream>

//Xvar definitions
//Xvar::Xvar(int n): _________ {;}
Xvar::Xvar(vector<double> v): x(v) {;}
Xvar::Xvar(const initializer_list<double>& v): x(v) {;}

Xvar::~Xvar(){;}

//Copy constructor
Xvar::Xvar(const Xvar& cp)
{
  x = cp.x;
}

//Assignment operator
Xvar& Xvar::operator = (const Xvar& v)
{
  if(this != &v)
  {
    x=v.x;
  }
  return *this;
}

/*
//Plus operation
Xvar& Xvar::operator + (const Xvar& v)
{

}
*/

double& Xvar::operator [] (int i)
{
  return x[i];
  /*
  if(i==0||i==1)
  {
    return x[i];
  }
  else
  {
    cout << "Apenas pode aceder a valores iniciais com ODEpoint[i], i=0,1" << endl;
    return 0.0;
  }
  */
}

/*

Xvar Xvar::operator * (double d, const Xvar& v)
{

}

ostream& Xvar::operator << (ostream& s, const Xvar& v)
{

}

*/
vector<double>& Xvar::X()
{
  return x;
}

//--------------FALTA DEFINIÇÕES DO XVAR---------------------------------


//ODEpoint definitions
ODEpoint::ODEpoint(): t(-1) {;}
ODEpoint::ODEpoint(double t_, Xvar a_): t(t_), Xvar(a_){;}
ODEpoint::ODEpoint(double t_, const vector<double>& v): t(t_), Xvar(v) {;}
ODEpoint::ODEpoint(double t_, const initializer_list<double>& v): t(t_), Xvar(v) {;}

ODEpoint::~ODEpoint() {;}

void ODEpoint::SetODEpoint(double t_, Xvar& v)
{

}

void ODEpoint::SetODEpoint(double t_, const initializer_list<double>& v)
{

}

void ODEpoint::SetODEpoint(double t_, vector<double> v)
{
  x[0]=v[0];
  x[1]=v[1];
  t=t_;
}

double& ODEpoint::T()
{
  return t;
}
