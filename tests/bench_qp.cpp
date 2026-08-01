#include "cbf/qp_solver.hpp"
#include <chrono>
#include <cstdio>
#include <random>
int main(){
    constexpr size_t MAXOBS=16,MAXROWS=MAXOBS+5;
    cbf::QPSolver<MAXROWS> solver;
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> U(-10,10),V(-3,3),R(0.2,1.5);
    Eigen::Vector2d umin(-10,-10),umax(10,10);
    for(int nob : {1,4,8,16}){
        // problema fisso, ripetuto
        double px=U(rng),py=U(rng),vx=V(rng),vy=V(rng);
        Eigen::Matrix<double,MAXROWS,3> A;A.setZero();Eigen::Matrix<double,MAXROWS,1> b;b.setZero();
        int row=0;
        for(int i=0;i<nob;++i){
            double ox=U(rng),oy=U(rng),ovx=V(rng),ovy=V(rng),orad=R(rng);
            double Rt=0.3+orad+0.1,prx=px-ox,pry=py-oy,vrx=vx-ovx,vry=vy-ovy;
            double h=prx*prx+pry*pry-Rt*Rt,hd=2*(prx*vrx+pry*vry),vs=vrx*vrx+vry*vry;
            A(row,0)=2*prx;A(row,1)=2*pry;A(row,2)=1;b(row)=-(2*vs+4*hd+4*h);++row;
        }
        A(row,2)=1;b(row)=0;++row;A(row,0)=1;b(row)=umin(0);++row;A(row,0)=-1;b(row)=-umax(0);++row;
        A(row,1)=1;b(row)=umin(1);++row;A(row,1)=-1;b(row)=-umax(1);++row;
        Eigen::Vector2d un(3.0,-2.0);Eigen::Vector3d z;
        const int LOOPS=200000;
        auto t0=std::chrono::high_resolution_clock::now();
        for(int i=0;i<LOOPS;++i) solver.solve(A,b,row,un,umin,umax,1e5,z);
        auto t1=std::chrono::high_resolution_clock::now();
        double us=std::chrono::duration<double,std::micro>(t1-t0).count()/LOOPS;
        printf("  %2d obstacles: %6.2f us per cycle  (%.0f kHz)\n",nob,us,1000.0/us);
    }
    return 0;
}
