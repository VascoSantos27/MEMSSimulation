#include "Fourier.h"

Fourier::Fourier()
{
    //Set default values
    maxima      = {0};
    DT          = 0.01;
    time_scale  = 0.32;
    s_size      = 50;
}

Fourier::Fourier(mems speaker, double tc, double dt, int sample_size)
{
    time_scale=tc;
    DT=dt;
    s_size=sample_size;
    maxima = {0};
    //map<string,vector<ODEpoint>> data_map = speaker.GetDataMap();
    path = speaker.GetDataMap()["Runge"];

}

Fourier::Fourier(const Fourier& f)
{
    maxima = f.maxima;
    DT = f.DT;
    time_scale = f.time_scale;
    s_size = f.s_size;
}

vector<double> Fourier::DFT()
{
    int N = path.size();
    double sum_a, sum_b, A;

    vector<double> output;
    output.reserve(N);
    double realpart = 0;
    double imgpart = 0;

    for (double k = 0; k < N/2; k++)
    {
        for (int n = 0; n < N; n++)
        {
            realpart = cos(2*M_PI*k*n/N);
            imgpart = -sin(2*M_PI*k*n/N);

            sum_a += path[n].X()[0] * realpart;
            sum_b += path[n].X()[0] * imgpart;
        }
        A = 2*sqrt(sum_a*sum_a + sum_b*sum_b)/N;
        output.push_back(A);
        sum_a = 0;
        sum_b = 0;
    }
    return output;
}

void Fourier::DrawSpectrum(vector<double> amps, string s)
{
    TCanvas *c1 = new TCanvas("FreqSpectrum", "Frequency Spectrum", 0, 0, 1100, 900);
    TGraph *graph = new TGraph();
    TString fname = s+".png";

    int N = amps.size();
    cout << amps.size() << endl;
    cout << N/(2.*s_size) << endl; //<- isto está a dar bué pequeno, tenho de perceber como resolver amanhã!

    for (double k = 0; k < N/(2*s_size); k++)
    {
        graph->SetPoint(k, k/(N*DT*time_scale), amps[k]);
    }

    graph->SetTitle("Frequency Spectrum");
    graph->GetXaxis()->SetTitle("#scale[1.7]{Frequency(Hz)}");
    graph->GetYaxis()->SetTitle("#scale[1.7]{Amplitude}");
    graph->SetLineColor(2);
    graph->Draw("AL");
    //gSystem->cd("./rootANA");
    c1->Print(fname);
    //delete c1;
}

void Fourier::DrawFirstRecurrenceMap(string s)
{
    TCanvas *c2 = new TCanvas("mpr", "Mapa de Primeira Recorrencia", 0, 0, 1280, 720);
    TGraph *graph = new TGraph();
    TString fname = s+".png";

    int N = maxima.size();

    for (int k = 1; k < N - 1; k++)
    {
        graph->SetPoint(k-1, maxima[k], maxima[k+1]);
    }
    graph->SetTitle("Diagrama de Poincare");
    graph->GetXaxis()->SetTitle("#scale[1.7]{Maxima[i]}");
    graph->GetYaxis()->SetTitle("#scale[1.7]{Maxima[i+1]}");
    graph->SetMarkerColor(2);
    graph->SetMarkerStyle(21);
    graph->Draw("AP");
    gSystem->cd("./rootANA");
    c2->Print(fname);
    delete c2;
}

void Fourier::MaximaFinder()
{
    int N = path.size();

    for(int i = 1; i < N - 1; i++)
    {
        if (path[i - 1].X()[0] < path[i].X()[0] && path[i + 1].X()[0] < path[i].X()[0])
        {
            maxima.push_back(path[i].X()[0]);
        }
    }
}

vector<ODEpoint> Fourier::GetPath()
{
    return path;
}

vector<double> Fourier::GetMaxima()
{
    return maxima;
}
