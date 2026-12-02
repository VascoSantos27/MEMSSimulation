#ifndef __Fourier__
#define __Fourier__

#include <string>
#include "ODEpoint.h"
#include "mems.h"
#include "TH1D.h"
#include "TSystem.h"

class Fourier{
    public:
        Fourier();                                     //Constructor default
        Fourier(mems, double, double, int); //Constructor
        ~Fourier()=default;                            //Destructor

        Fourier(const Fourier&);                       //Copy Constructor

        vector<double> DFT();                          //Run Discrete Fourier Transform
        void DrawSpectrum(vector<double>, string);     //Draw Frequency Spectrum graph
        void DrawFirstRecurrenceMap(string);           //Draw First Recurrence Map
        void MaximaFinder();                           //Find maxima
        vector<ODEpoint> GetPath();                    //Returns the path
        vector<double> GetMaxima();                    //Returns the maxima

    private:
        vector<double> maxima;      //Store maxima
        double DT;                  //Store time step
        double time_scale;          //Store time scale
        int s_size;                 //Sample size
        vector<ODEpoint> path;      //Store path
};

#endif
