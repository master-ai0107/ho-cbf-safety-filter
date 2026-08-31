#include "cbf/qp_solver.hpp"
#include <cstdio>
#include <random>
#include <vector>
int main(){
    constexpr size_t MAXOBS=16, MAXROWS=MAXOBS+5;
    cbf::QPSolver<MAXROWS> solver;
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> U(-10,10), V(-3,3), R(0.2,1.5), OB(1,17);
    Eigen::Vector2d umin(-10,-10), umax(10,10);
    int fails=0, infeas=0, N=20000; long iters=0; int maxit=0;
    std::vector<int> hist;
    for(int t=0;t<N;++t){
        int nob=1+(rng()%16);
        double px=U(rng),py=U(rng),vx=V(rng),vy=V(rng);
        Eigen::Matrix<double,MAXROWS,3> A; A.setZero();
        Eigen::Matrix<double,MAXROWS,1> b; b.setZero();
        int row=0;
        for(int i=0;i<nob;++i){
            double ox=U(rng),oy=U(rng),ovx=V(rng),ovy=V(rng),orad=R(rng);
            double Rt=0.3+orad+0.1;
            double prx=px-ox,pry=py-oy,vrx=vx-ovx,vry=vy-ovy;
            double h=prx*prx+pry*pry-Rt*Rt, hd=2*(prx*vrx+pry*vry), vs=vrx*vrx+vry*vry;
            double beta=2*vs+4.0*hd+4.0*h;
            A(row,0)=2*prx; A(row,1)=2*pry; A(row,2)=1.0; b(row)=-beta; ++row;
        }
        A(row,2)=1.0; b(row)=0.0; ++row;
        A(row,0)=1.0;  b(row)=umin(0); ++row;
        A(row,0)=-1.0; b(row)=-umax(0); ++row;
        A(row,1)=1.0;  b(row)=umin(1); ++row;
        A(row,1)=-1.0; b(row)=-umax(1); ++row;
        Eigen::Vector2d un(U(rng),U(rng));
        Eigen::Vector3d z;
        auto r=solver.solve(A,b,row,un,umin,umax,1e5,z);
        if(!r.converged) ++fails;
        iters+=r.iterations; if((int)r.iterations>maxit) maxit=r.iterations;
        hist.push_back((int)r.iterations);
        for(int i=0;i<row;++i) if(A.row(i).dot(z)<b(i)-1e-6){ ++infeas; break; }
    }
    std::sort(hist.begin(),hist.end());
    printf("%d realistic CBF problems (up to 16 obstacles)\n",N);
    printf("  convergence failures  : %d\n",fails);
    printf("  infeasible solutions  : %d\n",infeas);
    printf("  iterations: mean %.2f  median %d  p99 %d  max %d\n",
           (double)iters/N, hist[N/2], hist[(int)(N*0.99)], maxit);
    return (fails > 0 || infeas > 0) ? 1 : 0;
}
