#include "../src/ODEpoint.h"
#include "../src/mems.h"
#include "../src/Fourier.h"
#include <iostream>
#include <fstream>
#include <iomanip>

using namespace std;

#define TIME 1 //ms
#define DT   1e-4  //ms
#define E0   8.85e-3   //
#define R    96211   //um         //raio 7B = raio 9B = 175      <- agora isto é a área
#define L 2   //um
#define A 27.6 //V  (se estiver em modo ciclo, este é o valor inicial da voltagem)
#define M 2.24//mg
#define K 619  //kg/s^2         <-isto é w0! //w0=616,51=98,121khz     //w09B=136.6*2*PI   //w07B=619
#define W 600 //khz
#define LAMBDA 72
#define X0   0    //um
#define V0   0      //um/ms
#define PLOT 0
#define WRITE 1

#define CYCLE 0     //0 for no cycle, 1 for voltage cycle, 2 for freq cycle
#define A_MIN 1
#define A_STEP 0.5
#define W_MIN 80*2*3.1416
#define W_STEP 0.5*2*3.1416
#define N_CYCLE 61

int main(){
//=========================RUNGE-KUTTA==========================================

    vector <double> ini {X0,V0};
    cout << "initial conditions: " << "x= " << ini[0] << "; v= " << ini[1] << endl;
    Xvar inicial(ini);
    cout << "Xvar created" << endl;
    mems speaker(E0, L, R, A, W, M, K, LAMBDA, ini);
    cout << "Simulation initialized" << endl;

    int method;
    double avg = 0;
    double new_avg = 0;
    vector<double> avgs;
    vector<double> volt;
    vector<double> freq;
    vector<double> amp_max;
    ofstream fileAV;
    ofstream fileAW;

    if(CYCLE==0){
    cout << "Insert the desired method" << endl;
    cout << "1 - Stormer-Verlet\n2 - Euler\n3 - Runge-Kutta" << endl;
    cin >> method;
    cout << "Time step= " << DT << "| Total time= " << TIME << endl;

    if(method==1){
        cout << "Applying Stormer-Verlet Method" << endl;
        speaker.StormerVerletSolver(DT,TIME,PLOT);
    }
    if(method==2){
        cout << "Applying Euler Method" << endl;
        speaker.EulerSolver(DT,TIME,PLOT);
    }
    if(method==3){
        cout << "Applying 4th order Runge-Kutta Method" << endl;
        speaker.RungeKuttaSolver(DT,TIME,PLOT,WRITE);
    }
    if((method!=1)&&(method!=2)&&(method!=3)){
        cout << "Não inseriu uma opção válida!" << endl;
    }
    }
    if(CYCLE==1){
        fileAV.open("./cycle_results/amplitudeV.txt");
        fileAV << "Voltage[V]   Amplitude Média[um]" << endl;
        for(int i=0;i<N_CYCLE;i++){
            cout << "v= " << fixed << A_MIN+i*A_STEP << endl;
            volt.push_back(A_MIN+i*A_STEP);
            speaker.ChangeParameters(E0, L, R, A_MIN+i*A_STEP, W, M, K, LAMBDA, ini);
            speaker.RungeKuttaSolver(DT,TIME,PLOT,WRITE);
            cout << "max= " << speaker.GetMaximum() << endl;
            if(speaker.GetMaximum()<L){};
            if((speaker.GetMaximum()>=L)||(speaker.GetDataMap()["Runge"].size()<0)){}

            if(speaker.GetDataMap()["Runge"].size()==(TIME/DT)){
            amp_max.push_back(speaker.GetMaximum());
            avg = speaker.CalcAvg(0.5,1);
            speaker.Subtract(avg);
            speaker.Abs();
            new_avg = speaker.CalcAvg(0.5,1);
            avgs.push_back(new_avg);
            }
            else{cout << "simulation exploded" << endl;
            amp_max.push_back(0);
            avgs.push_back(0);
            }
            fileAV << volt[i] << "\t" << avgs[i] << endl;
            speaker.ClearMemory();
        }
        fileAV.close();
        auto c = new TCanvas("ODE", "ODE", 0, 0, 1200, 800);
        TGraph* graph = new TGraph();

        //float ax [c1.size()];
        //float av [c1.size()];

        for(int i=0; i<volt.size(); i++){
            //ax[i]=c1[i].X()[0];
            //av[i]=-3.14*R*R*E0*A*A*cos(W*DT*i)*cos(W*DT*i)/(2*(L+ax[i])*(L+ax[i])*M);
            graph->SetPoint(i,volt[i], avgs[i]);
        }

        //Position/time

        graph->SetTitle("9B 137.5kHz; Voltagem [V]; Amplitude media [#mum]");
        graph->Draw();
        c->Print("./cycle_results/AmplitudeV.png");
    }
    if(CYCLE==2){
        fileAW.open("./cycle_results/amplitudeW.txt");
        fileAW << "Frequency[kHz]   Amplitude*(2/pi)[um]" << endl;
        for(int i=0;i<N_CYCLE;i++){
            cout << "w= " << fixed << W_MIN+i*W_STEP << endl;
            freq.push_back(W_MIN+i*W_STEP);
            speaker.ChangeParameters(E0, L, R, A, W_MIN+i*W_STEP, M, K, LAMBDA, ini);
            speaker.RungeKuttaSolver(DT,TIME,PLOT,WRITE);
            avg = speaker.CalcAvg(0.5,1);
            speaker.Subtract(avg);
            speaker.Abs();
            new_avg = speaker.CalcAvg(0.5,1);
            avgs.push_back(new_avg*2/3.1416);
            fileAW << freq[i] << "\t" << avgs[i] << endl;
            speaker.ClearMemory();
        }
        fileAW.close();
        auto c = new TCanvas("ODE", "ODE", 0, 0, 1200, 800);
        TGraph* graph = new TGraph();

        //float ax [c1.size()];
        //float av [c1.size()];

        for(int i=0; i<freq.size(); i++){
            //ax[i]=c1[i].X()[0];
            //av[i]=-3.14*R*R*E0*A*A*cos(W*DT*i)*cos(W*DT*i)/(2*(L+ax[i])*(L+ax[i])*M);
            graph->SetPoint(i,freq[i], avgs[i]);
        }

        //Position/time

        graph->SetTitle("7B 27.6V; Freq. angular [rad/s]; Amplitude media *(#frac{2}{#pi}) [#mum]");
        graph->Draw();
        c->Print("./cycle_results/AmplitudeW.png");
    }
/*
    map<string,vector<ODEpoint>> data_map = speaker.GetDataMap();
    vector<ODEpoint> RKdata = data_map["Runge"];
    //cout << typeid(RKdata).name() << endl;
    vector<double> tVec;
    vector<double> xVec;
    vector<double> vVec;
    */
/*
    for(int i=0;i<data_map["Runge"].size();i++){
        tVec.push_back(data_map["Runge"][i].T());
        xVec.push_back(data_map["Runge"][i].X()[0]);
        vVec.push_back(data_map["Runge"][i].X()[1]);
        //cout << "t= " << tVec[i] << "; x= " << xVec[i] << "; v= " << vVec[i] << endl;
    }
*/

    //super-ciclo de RK4 com médias e cenas





//==========================DFT==================================
/*
    int sample_size=xVec.size();

    Fourier F(speaker,TIME,DT,sample_size);

    /*for(int i=0;i<data_map["Runge"].size();i++){
        cout << "t= " << F.GetPath()[i].T() << "; x= " << F.GetPath()[i].X()[0] << "; v= " << F.GetPath()[i].X()[1] << endl;
    }


    vector<double> transform = F.DFT();
    F.DrawSpectrum(transform,"plots/DFTSpectrum");
    F.MaximaFinder();
    vector<double> maxima = F.GetMaxima();

    for(int i=0;i<maxima.size();i++){
        cout << maxima[i] << endl;
    }
*/


/*
    map<string,vector<ODEpoint>> cmap1 = speaker.GetDataMap();

    auto c1=cmap1["Runge"];
*/




    return 0;
}
