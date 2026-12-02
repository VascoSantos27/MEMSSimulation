#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <vector>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TAxis.h>
#include <TF1.h>
#include <TLegend.h>
using namespace std;

void root_example() {

//-----------------------------------------------------------READ FILE------------------------------------------------------------//

    ifstream file1;
    file1.open("./cycle_results/7Bnew/amplitudeW.txt");

    vector <float> x1, y1, ey1;

    // Ignore first line
    file1.ignore(LLONG_MAX, '\n');


    string line, delimiter = "\t";
    float val;
    int pos=0;

    while(getline(file1, line)){
        pos = line.find(delimiter);

        // Parse the string and store the desired values
        x1.push_back(stof(line.substr(0, pos)));
        line.erase(0, pos + delimiter.length());
        pos = line.find(delimiter);
        //y1.push_back(stof(line.substr(0, pos)));
        y1.push_back(stof(line));
        //line.erase(0, pos + delimiter.length());
        //pos = line.find(delimiter);
        //ey1.push_back(stof(line));
        ey1.push_back(0);
        //cout << "valor" << endl;
    }

    file1.close();

    ifstream file2;
    file2.open("txts/Freq_pts7B.txt");

    vector <float> x2, y2, ey2;

    // Ignore first line
    file2.ignore(LLONG_MAX, '\n');
    int i=0;

    while(getline(file2, line)){
        pos = line.find(delimiter);

        // Parse the string and store the desired values
        x2.push_back(stof(line.substr(0, pos)));
        line.erase(0, pos + delimiter.length());
        pos = line.find(delimiter);
        y2.push_back(stof(line.substr(0, pos)));
        line.erase(0, pos + delimiter.length());
        pos = line.find(delimiter);
        ey2.push_back(stof(line));
        //cout << "valor" << endl;
    }

    file2.close();
/*
    ifstream file3;
    file3.open("EspetrosEnergia/2OBIS3PL.csv");

    vector <float> x3, y3, ey3;

    // Ignore first line
    file3.ignore(LLONG_MAX, '\n');


    while(getline(file3, line)){
        pos = line.find(delimiter);

        // Parse the string and store the desired values
        x3.push_back(stof(line.substr(0, pos)));
        line.erase(0, pos + delimiter.length());
        pos = line.find(delimiter);
        y3.push_back(stof(line.substr(0, pos)));
        line.erase(0, pos + delimiter.length());
        pos = line.find(delimiter);
        ey3.push_back(stof(line));
        //cout << "valor" << endl;
    }

    file3.close();
    ifstream file4;
    file4.open("EspetrosEnergia/2OBIS3VI.csv");

    vector <float> x4, y4, ey4;

    // Ignore first line
    file4.ignore(LLONG_MAX, '\n');

    while(getline(file4, line)){
        pos = line.find(delimiter);

        // Parse the string and store the desired values
        x4.push_back(stof(line.substr(0, pos)));
        line.erase(0, pos + delimiter.length());
        pos = line.find(delimiter);
        y4.push_back(stof(line.substr(0, pos)));
        line.erase(0, pos + delimiter.length());
        pos = line.find(delimiter);
        ey4.push_back(stof(line));
        //cout << "valor" << endl;
    }

    file4.close();
*/
//--------------------------------------------------------------PLOT---------------------------------------------------------------//

    auto c = new TCanvas("Example", "", 0, 0, 1500, 1500);
    c-> SetGrid();
    c->SetCanvasSize(1200,800);

    // Convert vec to array to use in TGraph
    float ax1 [x1.size()];
    float ay1 [x1.size()];
    float aex1 [x1.size()];
    float aey1 [x1.size()];
    float ax2 [x2.size()];
    float ay2 [x2.size()];
    float aex2 [x2.size()];
    float aey2 [x2.size()];
/*    float ax3 [x3.size()];
    float ay3 [x3.size()];
    float aex3 [x3.size()];
    float aey3 [x3.size()];
    float ax4 [x4.size()];
    float ay4 [x4.size()];
    float aex4 [x4.size()];
    float aey4 [x4.size()];*/
    for (int i = 0; i < x1.size(); i++){
        ax1[i] = x1[i];
        ay1[i] = y1[i];
        aex1[i] = 0;
        aey1[i] = ey1[i];
    }
    for (int i = 0; i < x2.size(); i++){
        ax2[i] = x2[i]*2*3.1416;
        //cout << ax2[i] << endl;
        ay2[i] = y2[i]*20;
        cout << ay2[i] << endl;
        aex2[i] = 0;
        aey2[i] = ey2[i];
    }
    /*for (int i = 0; i < x3.size(); i++){
        ax3[i] = x3[i];
        ay3[i] = y3[i];
        aex3[i] = 0;
        aey3[i] = ey3[i];
    }
    for (int i = 0; i < x4.size(); i++){
        ax4[i] = x4[i];
        ay4[i] = y4[i];
        aex4[i] = 0;
        aey4[i] = ey4[i];
    }*/

    auto g1 = new TGraphErrors(x1.size(), ax1, ay1, aex1, aey1);
    auto g2 = new TGraphErrors(x2.size(), ax2, ay2, aex2, aey2);
    /*auto g3 = new TGraphErrors(x3.size(), ax3, ay3, aex3, aey3);
    auto g4 = new TGraphErrors(x4.size(), ax4, ay4, aex4, aey4);*/
    auto mg = new TMultiGraph();
    auto l = new TLegend(0.1,0.6,0.5,0.9,"#bf{Legenda}");
    mg->Add(g1,"PL");
    mg->Add(g2,"PL");
    /*mg->Add(g3,"PL");
    mg->Add(g4,"PL");*/
    mg-> SetTitle("Amplitude media vs Freq. angular - 7B 27.6 V; Freq. angular [rad/s]; Amplitude media [#mum]");
    g1-> SetMarkerStyle(7);
    g1-> SetMarkerSize(0.8);
    g1-> SetLineColor(kRed);
    g2-> SetMarkerStyle(7);
    g2-> SetMarkerSize(0.8);
    g2-> SetLineColor(kBlue);
    /*g3-> SetMarkerStyle(7);
    g3-> SetMarkerSize(0.8);
    g3-> SetLineColor(kGreen+2);
    g4-> SetMarkerStyle(7);
    g4-> SetMarkerSize(0.8);
    g4-> SetLineColor(kOrange);*/
    //mg->GetXaxis()->SetLimits(0,1300);
    l->AddEntry(g1,"Curva teorica","l");
    l->AddEntry(g2,"Pontos experimentais x 20","l");
    mg->Draw("AP");
    l->Draw();
    c->SaveAs("./cycle_results/7Bnew/AmplitudeW_7B.png");
}

int main(int argc, char const *argv[]) {
    root_example();
    return 0;
}
