#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <vector>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TF1.h>
#include <TApplication.h>
#include <TRootCanvas.h>
using namespace std;

void root_example() {

    char filename[] = "txts/amp1khz (cópia).txt";
    char title[] = "Gain 1kHz; Voltage supplied (mV); Output Voltage (mV)";
    char savetitle[] = "plots/amp1khz (cópia).png";
    int errorbars = 1;
    int do_fit=1; //1 to fit, 0 to not fit
    float fit_under_limit=105;
    float fit_upper_limit=784;

//-----------------------------------------------------------READ FILE------------------------------------------------------------//

    ifstream file;
    file.open(filename);

    vector <float> x, y, ey;

    // Ignore first line
    file.ignore(LLONG_MAX, '\n');

    string line, delimiter = "\t";      //write "\t" for tab
    float val;
    int pos=0;

    while(getline(file, line)){
        pos = line.find(delimiter);
        // Parse the string and store the desired values
        x.push_back(stof(line.substr(0, pos)));
        //cout << x[x.size()-1]<< endl;
        line.erase(0, pos + delimiter.length());
        pos = line.find(delimiter);
        y.push_back(stof(line.substr(0, pos)));
        //cout << y[y.size()-1]<< endl;
        line.erase(0, pos + delimiter.length());
        pos = line.find(delimiter);

        if(errorbars==1){
            ey.push_back(stof(line));
        }
        if(errorbars==0){
            ey.push_back(0);
        }
        //cout << "valor" << endl;
    }

    file.close();

//--------------------------------------------------------------PLOT---------------------------------------------------------------//

    TApplication app("app", NULL, NULL);
    auto c = new TCanvas("Example", "", 0, 0, 1200, 800);
    c->SetGrid();
    c->SetCanvasSize(1200,800);

    // Convert vec to array to use in TGraph
    float ax [x.size()];
    float ay [x.size()];
    float aey [x.size()];
    float aex [x.size()];

    for (int i = 0; i < x.size(); i++){
        ax[i] = x[i];
        //cout << ax[i] << "  ";
        ay[i] = y[i];
        //cout << ay[i] << "  ";
        aex[i] = 0;
        aey[i] = ey[i];
        //cout << aey[i] << endl;
    }

//----------------------------------------------------------------PLOT--------------------------------------------------------------//
    auto g = new TGraphErrors(x.size(), ax, ay, aex, aey);
    g-> SetMarkerStyle(8);
    g-> SetMarkerSize(1);
    g-> SetLineColor(kBlue);
    g-> SetLineStyle(1);
    g-> SetLineWidth(1);
    g-> SetTitle(title);
    //----------------------------------------------------------------FIT---------------------------------------------------------------//
        if(do_fit==1){
            /*
            //Gaussian fit
            auto f = new TF1("Gaussian fit","[0]*exp(-(x-[1])*(x-[1])/(2*[2]*[2]))",ax[0],ax[x.size()]);
            f->SetParameters(37,119,1);
            g->Fit(f,"fit","",fit_under_limit,fit_upper_limit);
            */
            /*
            //Parabolic fit
            auto f = new TF1("Parabolic fit","[0]*(x*x)+[1]",ax[0],ax[x.size()]);
            f->SetParameters(37,119);
            g->Fit(f,"fit","",fit_under_limit,fit_upper_limit);
            */

            //Linear fit
            auto f = new TF1("Linear fit","[0]*x+[1]",ax[0],ax[x.size()]);
            f->SetParameters(0.684,0);
            g->Fit(f,"fit","",fit_under_limit,fit_upper_limit);

            /*
            //Linear fit with inverted a
            auto f = new TF1("Linear fit","1/[d]*(x+[c])+[b]",ax[0],ax[x.size()]);
            f->SetParameters(0,0.11,0.02);
            g->Fit(f,"fit","",fit_under_limit,fit_upper_limit);
            */
            /*
            //Intensitiy fit
            auto f = new TF1("Intensitiy fit","[A]*(sin(pi*x*[a])*sin(pi*x*[a])*sin(pi*[M]*[d]*x)*sin(pi*[M]*[d]*x))/(pi*pi*x*x*sin(pi*[d]*x)*sin(pi*[d]*x))+[B]",ax[0],ax[x.size()]);
            f->SetParameters(0.05,3,430,0.75,1.55);
            g->Fit(f,"fit","",fit_under_limit,fit_upper_limit);
            */
            /*
            //Intensitiy fit w/o fine structure
            auto f = new TF1("Intensitiy fit","[A]*(sin(pi*x*[a])*sin(pi*x*[a]))/(pi*pi*x*x)",ax[0],ax[x.size()]);
            f->SetParameters(0.05,0.75);
            g->Fit(f,"fit","",fit_under_limit,fit_upper_limit);
            */
        }
        if((do_fit!=1)&&(do_fit!=0)){std::cout << "O PARÂMETRO DO_FIT TEM DE TER VALOR 0 OU 1!!" << '\n';}
    g->Draw("APL");
    c->SaveAs(savetitle);

    TRootCanvas *rc = (TRootCanvas *)c->GetCanvasImp();
   rc->Connect("CloseWindow()", "TApplication", gApplication, "Terminate()");
   app.Run("true");

}

int main(int argc, char const *argv[]) {
    root_example();
    return 0;
}
