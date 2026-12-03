#include "../src/3d/heat3d.hpp"
#include <iostream>
#include <cstdlib>

static double value(int i,int j,int k) {return 1+.3*i+.5*j+.7*k+.1*i*j+.03*j*k+.02*i*k;}

int main(int argc,char **argv) {
    MPI_Init(&argc,&argv); int rank=0; MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try {
        if(argc!=4) throw std::runtime_error("expected px py pz");
        std::array<int,3> d{std::atoi(argv[1]),std::atoi(argv[2]),std::atoi(argv[3])}, n{7,5,3};
        {
            Grid3 g(n,d,{.2,.5,.8}); Field x=g.field(),out=g.field(); Metrics3 m;
            for(int i=1;i<=g.local[0];++i) for(int j=1;j<=g.local[1];++j) for(int k=1;k<=g.local[2];++k)
                x[g.at(i,j,k)]=value(g.offset[0]+i-1,g.offset[1]+j-1,g.offset[2]+k-1);
            g.apply(x,out,m);
            auto cell=[&](int i,int j,int k) { return i<0 || j<0 || k<0 || i>=n[0] || j>=n[1] || k>=n[2] ? 0.0 : value(i,j,k);};
            double err=0;
            for(int i=1;i<=g.local[0];++i) for(int j=1;j<=g.local[1];++j) for(int k=1;k<=g.local[2];++k) {
                int a=g.offset[0]+i-1,b=g.offset[1]+j-1,c=g.offset[2]+k-1;
                double expected=4.0*cell(a,b,c)-.2*(cell(a-1,b,c)+cell(a+1,b,c))
                    -.5*(cell(a,b-1,c)+cell(a,b+1,c))-.8*(cell(a,b,c-1)+cell(a,b,c+1));
                err=std::max(err,std::abs(expected-out[g.at(i,j,k)]));
            }
            double global=0; MPI_Allreduce(&err,&global,1,MPI_DOUBLE,MPI_MAX,g.comm);
            if(global>1e-12) throw std::runtime_error("stencil mismatch "+std::to_string(global));
        }
        if(rank==0) std::cout<<"PASS 3D stencil layout "<<argv[1]<<'x'<<argv[2]<<'x'<<argv[3]<<'\n';
        MPI_Finalize(); return 0;
    } catch(const std::exception &e) {if(rank==0) std::cerr<<"FAIL "<<e.what()<<'\n'; MPI_Abort(MPI_COMM_WORLD,1); return 1;}
}
