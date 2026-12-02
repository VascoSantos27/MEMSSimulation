#ifndef __Xvar__
#define __Xvar__

#include <vector>
#include <ostream>

using namespace std;

class Xvar {
    public:
        Xvar() = default;
        Xvar(int); //Number of independent vars
        Xvar(vector<double>);
        Xvar(const initializer_list<double>&);
        ~Xvar();

        Xvar(const Xvar&); //Copy constructor
        Xvar& operator = (const Xvar&); //assignment op
        Xvar& operator + (const Xvar&); //+ op
        double& operator [] (int); //Accessor
        //friend Xvar operator * (double, const Xvar&); // scalar*X
        //friend ostream& operator << (ostream&, const Xvar&);

        vector<double>& X(); // Get x

    protected:
        vector<double> x; //x[0] initial angle, x[1] initial angular velocity
};

#endif

#ifndef __ODEpoint__
#define __ODEpoint__

class ODEpoint: public Xvar{
public:
  ODEpoint();
  ODEpoint(double, Xvar);
  ODEpoint(double, const vector<double>&);
  ODEpoint(double, const initializer_list<double>&);
  ~ODEpoint();

  void SetODEpoint(double, Xvar&);
  void SetODEpoint(double, const initializer_list<double>&);
  void SetODEpoint(double, vector<double>);

  double& T(); //Get time

private:
  double t = 0; //time

};

#endif
