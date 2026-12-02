#include "../src/EqSolver.h"
#include <eigen3/Eigen/Dense>

using namespace std;

EqSolver::EqSolver(MatrixXd& MA,VectorXd& Mb): A(MA), b(Mb){;}

void EqSolver::SystemSet(MatrixXd& M,VectorXd& n){
  A=M;
  b=n;
};

Eigen::VectorXd EqSolver::GaussSolver(bool pivot){

  unsigned int dim;
  dim=A.rows();
  VectorXd x(dim);
  int i,j=0; //i é o indicador de posição da linha, j o da coluna
  MatrixXd A1 = A;
  MatrixXd A2 = A;
  if(pivot==0){ //EG normal
    double ratio;
    int l = 1, c = 0;
    for(c = 0; c<dim; c++)
    {
      for(l=c+1; l<dim; l++)
      {
        ratio = A(l, c)/A(c, c);
        for(int cc = c; cc<dim; cc++)
        {
          A(l,cc) -= ratio*A(c, cc);
        }
        b(l,0) -= ratio*b(c, 0);
      }
    }
  }
  if(pivot==1){  //EG com pivotagem
    int n_rows,n_cols;
    n_rows=A.rows();
    n_cols=A.cols();
    VectorXd s(n_rows);//vetor dos máximos de cada linha
    VectorXd r(n_rows);//vetor dos tamanhos relativos de cada coluna
    double lmax=0;
    int pv_col=0;
    bool check=1;
    double ratio=0;
    for(pv_col=0;pv_col<(n_cols-1);pv_col++){
     for(i=0;i<n_rows;i++){ // determinação do máximo de cada linha
       for(j=0;j<n_cols;j++){
           if(fabs(A(i,j))>lmax)
             lmax=fabs(A(i,j));
           }
           s(i,0)=lmax;
           lmax=0;
      }
      lmax=0;

      for(i=pv_col;i<n_rows;i++){ // determinação dos tamanhos relativos
        r(i,0)=fabs(A(i,pv_col)/s(i,0));
      }

    while(check==1){ //ordenação das linhas segundo os tamanhos relativos (por bubble sort)
      check=0;
    for(i=pv_col;i<(n_rows-1);i++){
       if(r(i,0)<r(i+1,0)){
         r.row(i).swap(r.row(i+1));
         A.row(i).swap(A.row(i+1));
         b.row(i).swap(b.row(i+1));
         check=1;
           }
        }
      }
   check=1;
   A1=A;

   for(i=pv_col+1;i<n_rows;i++){ //eliminação das linhas
     ratio=A(i,pv_col)/A(pv_col,pv_col);
     A.row(i)=A.row(i)-(ratio*A.row(pv_col));
     b.row(i)=b.row(i)-(ratio*b.row(pv_col));
   }
   A1=A;
  }
  }

  double soma=0;

  for(i=dim-1;i>=0;i--){
    for(j=i+1;j<dim;j++){
      soma+=A(i,j)*x(j,0);
    }
    x(i,0)=(b(i,0)-soma)/A(i,i);
    soma=0;
  }
  return x;
};

Eigen::VectorXd EqSolver::LUSolver(bool pivot){

  unsigned int dim = A.rows();

  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> U(dim,dim);
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> L(dim,dim);

  int k=0,j=0,i=0;
  double ratio=0;
  int check=1;

  if(pivot==0){ //sem pivotagem
    for(i=0;i<dim;i++){ //para os casos da 1ª linha de U e 1ª coluna de L
    U(0,i)=A(0,i);
    L(i,i)=1;
    L(i,0)=A(i,0)/U(0,0);

    for(j=0;j<(dim-i-1);j++){   //colocar as componentes acima da diagonal de L a 0
      L(i,i+j+1)=0;
    }
    }
    double somaU=0,somaL=0; //para as restantes posições da matriz
    k=0;
    for(i=1;i<dim;i++){
    for(j=1;j<dim;j++){
    for(k=0;k<i;k++){
     somaU=somaU+L(i,k)*U(k,j);
    }
    k=0;
    for(k=0;k<j;k++){
     somaL=somaL+L(i,k)*U(k,j);
    }

    if(j>=i){
    U(i,j)=A(i,j)-somaU;
    }
    if(j<i){
    L(i,j)=(A(i,j)-somaL)/U(j,j);
    }
    somaU=0;
    somaL=0;
    }
    }
  }
  if(pivot==1){ //com pivotagem
    Matrix<double, Eigen::Dynamic, Eigen::Dynamic> u(dim, 1),s(dim,1),r(dim,1),P(dim, dim);

    U = A;

    int max;

    if(A.rows()!=A.cols())
    {
      cout << "A matriz deve ser quadrada!" << endl;
      system("pause");
    }

    dim = A.rows();

  int i=0,j=0,k=0;
    double lmax=0;
    int pv_col=0;
    bool check=1;
    MatrixXd A1 = A;
    double ratio=0;
    for(pv_col=0;pv_col<(dim-1);pv_col++){
     for(i=0;i<dim;i++){ // determinação do máximo de cada linha
       for(j=0;j<dim;j++){
           if(fabs(U(i,j))>lmax)
             lmax=fabs(U(i,j));
           }
           s(i,0)=lmax;
           lmax=0;
      }
      lmax=0;

      for(i=pv_col;i<dim;i++){ // determinação dos tamanhos relativos
        r(i,0)=fabs(U(i,pv_col)/s(i,0));
      }

    while(check==1){ //ordenação das linhas segundo os tamanhos relativos (por bubble sort)
      check=0;
    for(i=pv_col;i<(dim-1);i++){
       if(r(i,0)<r(i+1,0)){
         r.row(i).swap(r.row(i+1));
         U.row(i).swap(U.row(i+1));
         b.row(i).swap(b.row(i+1));
         check=1;
           }
        }
      }
   check=1;
   for(i=pv_col+1;i<dim;i++){ //eliminação das linhas
     ratio=U(i,pv_col)/U(pv_col,pv_col);
     L(i,pv_col)=ratio;
     U.row(i)=U.row(i)-(ratio*U.row(pv_col));
     b.row(i)=b.row(i)-(ratio*b.row(pv_col));
   }
  }

  for(i=0;i<dim;i++){
    L(i,i)=1;
  }
}
  Eigen::VectorXd y(dim); //vetor solução intermédia
  Eigen::VectorXd x(dim); //vetor solução final
  double soma=0;

  y(0,0)=b(0,0);

  for(k=1;k<dim;k++){
    for(j=0;j<k;j++){
      soma=soma+L(k,j)*y(j,0);
    }
    y(k,0)=b(k,0)-soma;
    soma=0;
  }
  double somax=0;

  for(k=dim-1;k>=0;k--){
    for(j=k+1;j<dim;j++){
      somax=somax+U(k,j)*x(j,0);
    }
    if(pivot==0){
    x(k,0)=(y(k,0)-somax)/U(k,k);
  }
  if(pivot==1){
    x(k,0)=(b(k,0)-somax)/U(k,k);
  }
    somax=0;
  }
    return x;
};

void EqSolver::IterativeJacobiSolver(Eigen::Matrix<double,Eigen::Dynamic,1>& x,int itmax,double tol){

  if(tol<0){
    cout << "A tolerância é um valor positivo!" << endl;
    system("pause");
  }

  unsigned int m = A.rows();
  VectorXd x_aux=x;
  bool btol = false;
  int it = 0;
  //cout << x_aux << endl;
  while (!btol && (it++ < itmax)){
  x_aux = x;
  //cout << x_aux << endl << x << endl;
  for(int i=0; i<m; i++){
  x(i) = 0.;
  for(int j=0; j<m; j++)
  if(i != j) x(i) += -A(i,j)*x_aux(j);
  x(i) += b(i);
  x(i) /= A(i,i);
  //cout << x << endl;
  // guarantee that all vector entries are converging equally
  if (fabs(x(i)-x_aux(i)) < tol) btol = true;
  else btol = false;
  }
  }
  cout << "x ========\n" << x << endl;
};

Eigen::Matrix<double,Eigen::Dynamic,1> EqSolver::IterativeGaussSeidelSolver(Eigen::Matrix<double,Eigen::Dynamic,1>& x,int itmax,double tol){
  // linear system of m unknowns
  unsigned int m=A.rows();
  VectorXd x_aux(m); //zero's
  bool btol = false;
  int it = 0.;
  while (!btol && (it++ < itmax)) {
  x_aux = x;
  for (int i=0; i<m; i++) {
  x(i) = 0.;
  for (int j=0; j<m; j++)
  if (i != j) x(i) += -A(i,j)*x(j);
  x(i) += b(i);
  x(i) /= A(i,i);
  //guarantee that all vector entries are converging equally
  if (fabs(x(i)-x_aux(i)) < tol) btol = true;
  else btol = false;
  }
  }
  //cout << "x ========\n" << x << endl;
  return x;
};
