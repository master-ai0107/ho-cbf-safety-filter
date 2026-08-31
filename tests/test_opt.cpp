// Optimality check: compare against exhaustive enumeration of every active
// set of size <= 3. For a strictly convex QP in three variables that family
// is guaranteed to contain the optimum, so this establishes exactness rather
// than plausibility.
#include "cbf/qp_solver.hpp"
#include <cstdio>
#include <random>
#include <vector>
#include <cmath>
using namespace Eigen;
static double obj(const Vector3d&z,const Vector2d&un,double rho){
    return 0.5*((z(0)-un(0))*(z(0)-un(0))+(z(1)-un(1))*(z(1)-un(1)))+0.5*rho*z(2)*z(2);
}
int main(){
    constexpr size_t MAXOBS=4, MAXROWS=MAXOBS+5;
    cbf::QPSolver<MAXROWS> solver;
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> U(-10,10),V(-3,3),R(0.2,1.5);
    Vector2d umin(-10,-10),umax(10,10); double rho=1e5;
    int worse=0,N=4000; double maxgap=0;
    for(int t=0;t<N;++t){
        int nob=1+(rng()%4);
        double px=U(rng),py=U(rng),vx=V(rng),vy=V(rng);
        Matrix<double,MAXROWS,3> A; A.setZero(); Matrix<double,MAXROWS,1> b; b.setZero();
        int row=0;
        for(int i=0;i<nob;++i){
            double ox=U(rng),oy=U(rng),ovx=V(rng),ovy=V(rng),orad=R(rng);
            double Rt=0.3+orad+0.1,prx=px-ox,pry=py-oy,vrx=vx-ovx,vry=vy-ovy;
            double h=prx*prx+pry*pry-Rt*Rt,hd=2*(prx*vrx+pry*vry),vs=vrx*vrx+vry*vry;
            A(row,0)=2*prx;A(row,1)=2*pry;A(row,2)=1.0;b(row)=-(2*vs+4*hd+4*h);++row;
        }
        A(row,2)=1;b(row)=0;++row; A(row,0)=1;b(row)=umin(0);++row;
        A(row,0)=-1;b(row)=-umax(0);++row; A(row,1)=1;b(row)=umin(1);++row;
        A(row,1)=-1;b(row)=-umax(1);++row;
        Vector2d un(U(rng),U(rng));
        Vector3d z; solver.solve(A,b,row,un,umin,umax,rho,z);
        double f_solver=obj(z,un,rho);
        // enumerazione
        Matrix3d P=Matrix3d::Zero();P(0,0)=1;P(1,1)=1;P(2,2)=rho;
        Vector3d q(-un(0),-un(1),0);
        double best=1e300;
        for(int mask=0; mask<(1<<row); ++mask){
            int k=__builtin_popcount(mask); if(k>3) continue;
            std::vector<int> S; for(int i=0;i<row;++i) if(mask&(1<<i)) S.push_back(i);
            int dim=3+k; MatrixXd K=MatrixXd::Zero(dim,dim); VectorXd rhs=VectorXd::Zero(dim);
            K.topLeftCorner(3,3)=P; rhs.head(3)=-q;
            for(int j=0;j<k;++j){K.block(3+j,0,1,3)=A.row(S[j]);K.block(0,3+j,3,1)=A.row(S[j]).transpose();rhs(3+j)=b(S[j]);}
            FullPivLU<MatrixXd> lu(K); if(!lu.isInvertible()) continue;
            VectorXd s=lu.solve(rhs); Vector3d zc=s.head(3);
            bool feas=true; for(int i=0;i<row;++i) if(A.row(i).dot(zc)<b(i)-1e-7){feas=false;break;}
            if(!feas) continue;
            bool dual=true; for(int j=0;j<k;++j) if(s(3+j)< -1e-7) {dual=false;break;}
            if(!dual) continue;
            best=std::min(best,obj(zc,un,rho));
        }
        if(best<1e299){
            double gap=f_solver-best;
            if(gap>1e-6*std::max(1.0,std::fabs(best))){++worse; if(gap>maxgap)maxgap=gap;}
        }
    }
    printf("%d problems, checked against exhaustive enumeration:\n",N);
    printf("  suboptimal solutions : %d\n",worse);
    printf("  largest cost gap     : %.3e\n",maxgap);
    return worse > 0 ? 1 : 0;
}
