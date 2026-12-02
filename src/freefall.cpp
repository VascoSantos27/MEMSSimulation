#include "freefall.h"

freefall::freefall(double m_,double g_,double k_, Xvar x0_)
{
    m=m_;
    g=g_;
    k=k_;
    x0=x0_;
    f[0]=[=](double y,double v){return v;};
    f[1]=[=](double y,double v){return (-k*v)/m-g;};
}

void freefall::StormerVerletSolver(double dt, double time,int plot)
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
  x1=points[0].X()[0]-dt*points[0].X()[1]+dt*dt*f[1](points[0].X()[0],v)/2;

  points.push_back(ODEpoint(0.0,ini));
  for(i=2;i<(it_num-1);i++){
     if((dt*i)>time){break;}
     else{t=dt*i;}
     x2 = x1*2-x0+dt*dt*f[1](x1,v);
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


void freefall::EulerSolver(double dt, double time,int plot)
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
      ini[0]=x+dt*f[0](x,v);
      ini[1]=v+dt*f[1](x,v);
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

void freefall::RungeKuttaSolver(double dt, double time, int plot)
{
    double k11,k12,k21,k22,k31,k32,k41,k42;
    int it_num=time/dt;
    int i=0;
    double v,x,t;
    ODEpoint inicial(0.0,x0);
    vector<ODEpoint> points;
    vector<double> ini;
    ini=inicial.X();
    points.push_back(ODEpoint(0.0,ini));

    for(i=1;i<it_num;i++){
        if((dt*i)>time){break;}
        else{t=dt*i;}
        x=points[i-1].X()[0];
        v=points[i-1].X()[1];
        k11=v;
        k12=f[1](x,v);
        k21=f[0](x,v+dt*k12/2);
        k22=f[1](x+dt*k11/2,v);
        k31=f[0](x,v+dt*k22/2);
        k32=f[1](x+dt*k21/2,v);
        k41=f[0](x,v+dt*k32);
        k42=f[1](x+dt*k31,v);
        ini[0]=x+dt*(k11+2*k21+2*k31+k41)/6;
        ini[1]=v+dt*(k12+2*k22+2*k32+k42)/6;
        points.push_back(ODEpoint(t,ini));
    }
    MS["Runge"]=points;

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
    graph->SetTitle("ODE - Runge-Kutta 4a Ordem");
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
        c->Print("./plots/PlotRungeKutta4.png");
    }
}

map<string,vector<ODEpoint>> freefall::GetDataMap(){
  return MS;
}


double freefall::GetTime(double val, int method)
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
double freefall::GetLimitVelocity(double t, int method)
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
