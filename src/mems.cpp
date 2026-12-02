#include "mems.h"

mems::mems(double e0_, double l_, double r_, double A_, double w_, double m_,double k_, double lambda_, Xvar x0_)
{
    e0=e0_;
    l=l_;
    r=r_;
    x0=x0_;
    A=A_;
    w=w_;
    m=m_;
    k=k_;
    lambda=lambda_;
    f[0]=[=](double x,double v,double t){return v;};
    f[1]=[=](double x,double v,double t){//if(t<0.2){cout << (3.14*r*r*e0*A/2.*A/2.*(cos(w*t)+1)*(cos(w*t)+1))/(2.*(l-x)*(l-x)*m) << endl;}
        return (r*e0*A/2.*A/2.*(cos(w*t)+1)*(cos(w*t)+1))/(2.*(l-x)*(l-x)*m) - lambda*v - k*k*x;}; //v for velocity, x for position and t for time
}

void mems::StormerVerletSolver(double dt, double time,int plot)
{
  ODEpoint inicial(0.0, x0);
  vector<ODEpoint> points;
  vector<double> ini=inicial.X();
  points.push_back(ODEpoint(0.0,ini));
  int i=0;
  int it_num=time/dt;
  double x1=0,x2=0,t=0;
  double x0=inicial.X()[0];
  double v=inicial.X()[1];

  //First iteration
  x1=points[0].X()[0]-dt*points[0].X()[1]+dt*dt*f[1](points[0].X()[0],v,t)/2;

  points.push_back(ODEpoint(0.0,ini));
  for(i=2;i<(it_num-1);i++){
     if((dt*i)>time){break;}
     else{t=dt*i;}
     x2 = x1*2-x0+dt*dt*f[1](x1,v,t);
     v= (x2-x0)/(2*dt);
     ini[0]=x1;
     ini[1]=v;
     //cout << v;
     points.push_back(ODEpoint(t,ini));
     x0=x1;
     x1=x2;
 }

 MS["Verlet"]=points;

  //root plot
  double timeVec[points.size()];
  double xVec[points.size()];
  double vVec[points.size()];

  for(i=0;i<points.size();i++){
    timeVec[i]=points[i].T();
    xVec[i]=points[i].X()[0];
    vVec[i]=points[i].X()[1];
    //cout << points[i].X()[1];
  }
  if(plot==1){
    TGraph* graph = new TGraph(points.size(), timeVec, xVec);
    TApplication app("app", nullptr, nullptr);
    auto c = new TCanvas("ODE", "ODE", 0, 0, 800, 800);
    graph->SetTitle("ODE - Stormer-Verlet");
    TRootCanvas *rc = (TRootCanvas*) c->GetCanvasImp();
    rc->Connect("CloseWindow()", "TApplication", gApplication, "Terminate()");
        graph->Draw();
        app.Run();
    }
    else{
        //Position/time
        TGraph* graph = new TGraph(points.size(), timeVec, xVec);
        auto c = new TCanvas("ODE", "ODE", 0, 0, 800, 800);
        c->Divide(1,2);
        c->cd(1);

        graph->SetTitle("Position");
        graph->Draw();

        //Velocity/time
        c->cd(2);
        TGraph* graphv = new TGraph(points.size(), timeVec, vVec);
        graphv->SetTitle("Velocity");
        graphv->Draw();
        c->Print("./plots/PlotStormerVerlet.png");
    }
}


void mems::EulerSolver(double dt, double time,int plot)
{
    ODEpoint inicial(0.0,x0);
    std::vector<double> ini;//para transportar as cond. iniciais
    double x=0,v=0,t=0;
    int i=0;
    int it_num=0;
    vector<ODEpoint> points;
    it_num=time/dt;
    ini=inicial.X();
    points.push_back(inicial);//colocar as condições iniciais na primeira posição do vetor
    for(i=1;i<it_num;i++){
      if((dt*i)>time){break;}
      else{t=dt*i;}
      x=points[i-1].X()[0];
      v=points[i-1].X()[1];
      ini[0]=x+dt*f[0](x,v,t);
      ini[1]=v+dt*f[1](x,v,t);
      points.push_back(ODEpoint(t,ini));
    }

    MS["Euler"]=points;

    //root plot
    double timeVec[points.size()];
    double xVec[points.size()];
    double vVec[points.size()];

    for(i=0;i<points.size();i++){
        timeVec[i]=points[i].T();
        xVec[i]=points[i].X()[0];
        vVec[i]=points[i].X()[1];
    }

if(plot==1){
    TGraph* graph = new TGraph(points.size(), timeVec, xVec);
    TApplication app("app", nullptr, nullptr);
    auto c = new TCanvas("ODE", "ODE", 0, 0, 800, 800);
    graph->SetTitle("ODE - Euler");
    TRootCanvas *rc = (TRootCanvas*) c->GetCanvasImp();
    rc->Connect("CloseWindow()", "TApplication", gApplication, "Terminate()");
        graph->Draw();
        app.Run();
    }
    else{
        //Position/time
        TGraph* graph = new TGraph(points.size(), timeVec, xVec);
        auto c = new TCanvas("ODE", "ODE", 0, 0, 800, 800);
        c->Divide(1,2);
        c->cd(1);

        graph->SetTitle("Position");
        graph->Draw();

        //Velocity/time
        c->cd(2);
        TGraph* graphv = new TGraph(points.size(), timeVec, vVec);
        graphv->SetTitle("Velocity");
        graphv->Draw();
        c->Print("./plots/PlotEuler.png");
    }

}

void mems::RungeKuttaSolver(double dt, double time, int plot, int write)
{
    double k11,k12,k21,k22,k31,k32,k41,k42;
    int it_num=time/dt;
    int i=0;
    double v,x,t;
    ODEpoint inicial(0.0,x0);
    vector<ODEpoint> points;
    points.clear();
    vector<double> ini;
    ini=inicial.X();
    points.push_back(ODEpoint(0.0,ini));

    for(i=1;i<it_num;i++){
        if((dt*i)>time){break;}
        else{t=dt*(double)i;}
        x=points[i-1].X()[0];
        if(abs(x)>abs(l)){break;}
        v=points[i-1].X()[1];
        k11=v;
        k12=f[1](x,v,t);
        k21=f[0](x,v + dt*k12/2.,t);
        k22=f[1](x+dt*k11/2.,v,t);
        k31=f[0](x,v+dt*k22/2.,t);
        k32=f[1](x+dt*k21/2.,v,t);
        k41=f[0](x,v+dt*k32,t);
        k42=f[1](x+dt*k31,v,t);
        ini[0]=x+dt*(k11+2.*k21+2.*k31+k41)/6.;
        ini[1]=v+dt*(k12+2.*k22+2.*k32+k42)/6.;
        points.push_back(ODEpoint(t,ini));
    }
    MS["Runge"]=points;

    //root plot
    double timeVec[points.size()];
    double xVec[points.size()];
    double vVec[points.size()];

    ofstream file_points_x;
    ofstream file_points_v;
    ofstream file_x;
    ofstream file_v;

    file_points_x.open("results/RungeKuttaX.txt");
    file_x.open("results/Xdata.txt");
    file_points_v.open("results/RungeKuttaV.txt");
    file_v.open("results/Vdata.txt");
    cout << fixed;
    if((!file_points_x)||(!file_points_v)){cout << "error" << endl;}
    else{
        if(write==1){
            cout << "Runge-Kutta data text files created" << endl;
        file_points_x << "E0= " << e0 << "; R= " << r << "; L= " << l << "; A= " << A << "; M= " << m << "; K= " << k << "; W= " << w << "; lambda= "<< lambda << "; x0= " << points[0].X()[1] << "; v0= " << points[0].X()[1] << endl;
        file_points_x << "Time[ms]    X[um]" << endl;
        file_points_v << "E0= " << e0 << "; R= " << r << "; L= " << l << "; A= " << A << "; M= " << m << "; K= " << k << "; W= " << w << "; lambda= "<< lambda << "; x0= " << points[0].X()[1] << "; v0= " << points[0].X()[1] << endl;
        file_points_v << "Time[ms]    V[um/ms]" << endl;
    }
        else{cout << "The results won't be stored in text files" << endl;}
        for(i=0;i<points.size();i++){
            //cout << points[i].T() << endl;
            timeVec[i]=points[i].T();
            xVec[i]=points[i].X()[0];
            vVec[i]=points[i].X()[1];

            if(write==1){
                file_points_x << fixed << timeVec[i] << "\t" << setprecision(9) << xVec[i] << endl;
                file_x << fixed << setprecision(9) << xVec[i] << endl;
                file_points_v << fixed << timeVec[i] << "\t" << vVec[i] << endl;
                file_v << fixed << setprecision(9) << vVec[i] << endl;
            }
            else{}
            //x=points[i].X()[0];
            //v=points[i].X()[1];
            //vVec[i]=f[1](x,v,i*dt);
        }
        cout << scientific;
        file_points_x.close();
        file_points_v.close();
        file_x.close();
        file_v.close();
    }

    if(plot==1){
        /*
    TGraph* graph = new TGraph(points.size(), timeVec, xVec);
    TApplication app("app", nullptr, nullptr);
    auto c = new TCanvas("ODE", "ODE", 0, 0, 800, 1200);
    graph->SetTitle("ODE - Runge-Kutta 4a Ordem");
    TRootCanvas *rc = (TRootCanvas*) c->GetCanvasImp();
    rc->Connect("CloseWindow()", "TApplication", gApplication, "Terminate()");
        graph->Draw();
        app.Run();
        */
    }
    else{
        //Position/time
        TGraph* graph = new TGraph(points.size(), timeVec, xVec);
        auto c = new TCanvas("ODE", "ODE", 0, 0, 3000, 2000);
        c->Divide(1,2);
        c->cd(1);
        graph->SetTitle("#scale[2]{Position}; #scale[2]{Time[ms]}; #scale[2]{z[#mum]}");
        //graph->GetXaxis()->SetLabelSize(2);
        //graph->SetLineColor(kRed);
        graph->Draw();

        /*
        //Velocity/time
        c->cd(2);
        TGraph* graphv = new TGraph(points.size(), timeVec, vVec);
        graphv->SetTitle("#scale[2]{Velocity}; #scale[2]{Time[ms]}; #scale[2]{z[#mum/ms]}");
        //graphv->SetLineColor(kRed);
        graphv->Draw();
        */

        c->cd(2);
        TGraph* graphp = new TGraph(points.size(), xVec, vVec);
        graphp->SetTitle("#scale[2]{Phase space}; #scale[2]{z[#mum]}; #scale[2]{z[#mum/ms]}");
        //graphp->SetLineColor(kRed);
        graphp->Draw();

        c->Print("./results/PlotRungeKutta4.png");
    }
}

map<string,vector<ODEpoint>> mems::GetDataMap(){
  return MS;
}

void mems::ChangeParameters(double e0_, double l_, double r_, double A_, double w_, double m_,double k_, double lambda_, Xvar x0_)
{
    e0=e0_;
    l=l_;
    r=r_;
    x0=x0_;
    A=A_;
    w=w_;
    m=m_;
    k=k_;
    lambda=lambda_;
}


void mems::ClearMemory(){
    MS.clear();
}

double mems::CalcAvg(double li, double lf)
{
    int limI, limF;
    int n = MS["Runge"].size();
    for(int i=0; i<n; i++) //Limite inferior
    {
        if(MS["Runge"][i].T()>li)
        {
            limI = i;
            break;
        }
    }
    for(int i=n-1; i>limI; i--) //Limite superior
    {
        if(MS["Runge"][i].T()<lf)
        {
            limF = i;
            break;
        }
    }
    int dim = limF-limI+1; //Size of data sample

    double total = 0.0;

    for(int i=limI; i<=limF; i++)
    {
        total += MS["Runge"][i].X()[0];
    }
    cout << "\nAverage of " << dim << " values = " << total/(double)dim << endl;
    return total/(double)dim;
}

void mems::Subtract(double sub){
    for(int i=0; i<MS["Runge"].size(); i++)
    {
        MS["Runge"][i].X()[0] -= sub;
    }
}

double mems::GetMaximum(){
    double max=0;
    if(MS["Runge"].size()>1){
        for(int i=0; i<MS["Runge"].size(); i++)
        {
            if(abs(MS["Runge"][i].X()[0]<l)){
                if(abs(MS["Runge"][i].X()[0])>max){
                max=abs(MS["Runge"][i].X()[0]);
                }
                else{max=max;}
            }
            else{break; return 0;}
        }
    return max;
    }
    else{return 0;}
}

void mems::Abs(){
    for(int i=0; i<MS["Runge"].size(); i++)
   {
       if(MS["Runge"][i].X()[0]<0)
       {
            MS["Runge"][i].X()[0] = -MS["Runge"][i].X()[0];
       }
   }
}

double mems::GetTime(double val, int method)
{
    auto temp = MS["Runge"]; //Default

    if(method==1)
    {
        temp = MS["Verlet"];
    }
    else if(method==2)
    {
        temp = MS["Euler"];
    }

    double t = 0.0;
    for(int i=0; i<temp.size()-1; i++)
    {
        if(((val<=temp[i+1].X()[0]) && (val>=temp[i].X()[0])) || ((val<=temp[i].X()[0]) && (val>=temp[i+1].X()[0])))
        {
            t=(temp[i+1].T()+temp[i].T())/2.0;
            cout << "A queda demora " << t << " segundos." <<  endl;
            return t;
        }
    }
    return 0;
}

/*
double mems::GetLimitVelocity(double t, int method)
{
    auto temp = MS["Runge"]; //Default

    if(method==1)
    {
        temp = MS["Verlet"];
    }
    else if(method==2)
    {
        temp = MS["Euler"];
    }

    int it = t/dt;
    return temp[it].X()[1];

}
*/
