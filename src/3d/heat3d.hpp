#pragma once
#include <mpi.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

using Field = std::vector<double>;

struct Metrics3 {
    double compute=0, halo=0, reduction=0, total=0, verification=0;
    double recursive=0, actual=0;
    long halos=0, reductions=0, checks=0;
    int updates=0;
    bool ok=false, breakdown=false;
};

struct Grid3 {
    MPI_Comm comm=MPI_COMM_NULL;
    int rank=0, size=0;
    std::array<int,3> global{}, dims{}, coord{}, local{}, offset{};
    std::array<int,6> neighbor{};
    std::array<double,3> coeff{};
    double diagonal=0;
    std::array<std::vector<double>,6> send, recv;
    Grid3(std::array<int,3> n, std::array<int,3> d, std::array<double,3> r):global(n),dims(d),coeff(r) {
        MPI_Comm_size(MPI_COMM_WORLD,&size);
        if(dims==std::array<int,3>{0,0,0}) MPI_Dims_create(size,3,dims.data());
        long long product=1;
        for(int a=0;a<3;++a) {
            if(global[a]<1 || dims[a]<1 || dims[a]>global[a]) throw std::runtime_error("invalid grid or process dimensions");
            if(product>size/dims[a]) throw std::runtime_error("invalid process grid product");
            product*=dims[a];
        }
        if(product!=size) throw std::runtime_error("process grid product must equal MPI ranks");
        int periods[3]={0,0,0};
        MPI_Cart_create(MPI_COMM_WORLD,3,dims.data(),periods,0,&comm);
        if(comm==MPI_COMM_NULL) throw std::runtime_error("Cartesian communicator failed");
        MPI_Comm_rank(comm,&rank);
        MPI_Cart_coords(comm,rank,3,coord.data());
        for(int a=0;a<3;++a) {
            MPI_Cart_shift(comm,a,1,&neighbor[2*a],&neighbor[2*a+1]);
            local[a]=global[a]/dims[a]+(coord[a]<global[a]%dims[a]);
            offset[a]=coord[a]*(global[a]/dims[a])+std::min(coord[a],global[a]%dims[a]);
        }
        size_t total=1;
        for(int nlocal:local) {
            if(static_cast<size_t>(nlocal)>std::numeric_limits<size_t>::max()-2) throw std::runtime_error("allocation overflow");
            size_t nsize=static_cast<size_t>(nlocal)+2;
            if(total>std::numeric_limits<size_t>::max()/nsize) throw std::runtime_error("allocation overflow");
            total*=nsize;
        }
        if(total>Field().max_size()) throw std::runtime_error("field too large");
        for(int a=0;a<3;++a) {
            size_t count=static_cast<size_t>(local[(a+1)%3])*local[(a+2)%3];
            if(count>static_cast<size_t>(std::numeric_limits<int>::max())) throw std::runtime_error("MPI face count too large");
            for(int s=0;s<2;++s) {send[2*a+s].resize(count); recv[2*a+s].resize(count);}
        }
        diagonal=1+2*(coeff[0]+coeff[1]+coeff[2]);
    }
    size_t at(int i,int j,int k) const {
        return (static_cast<size_t>(i)*(local[1]+2)+j)*(local[2]+2)+k;
    }
    Field field() const { return Field(static_cast<size_t>(local[0]+2)*(local[1]+2)*(local[2]+2),0); }
    template<class F> void each(F f) const {
        for(int i=1;i<=local[0];++i) for(int j=1;j<=local[1];++j)
            for(int k=1;k<=local[2];++k) f(at(i,j,k));
    }
    void pack(const Field &x,int axis,int pos,std::vector<double>&buf) const {
        size_t t=0;
        if(axis==0) for(int j=1;j<=local[1];++j) for(int k=1;k<=local[2];++k) buf[t++]=x[at(pos,j,k)];
        if(axis==1) for(int i=1;i<=local[0];++i) for(int k=1;k<=local[2];++k) buf[t++]=x[at(i,pos,k)];
        if(axis==2) for(int i=1;i<=local[0];++i) for(int j=1;j<=local[1];++j) buf[t++]=x[at(i,j,pos)];
    }
    void unpack(Field &x,int axis,int pos,const std::vector<double>&buf) const {
        size_t t=0;
        if(axis==0) for(int j=1;j<=local[1];++j) for(int k=1;k<=local[2];++k) x[at(pos,j,k)]=buf[t++];
        if(axis==1) for(int i=1;i<=local[0];++i) for(int k=1;k<=local[2];++k) x[at(i,pos,k)]=buf[t++];
        if(axis==2) for(int i=1;i<=local[0];++i) for(int j=1;j<=local[1];++j) x[at(i,j,pos)]=buf[t++];
    }
    void apply(Field &x,Field &out,Metrics3 &m) {
        double t=MPI_Wtime();
        for(int a=0;a<3;++a) {
            pack(x,a,1,send[2*a]); pack(x,a,local[a],send[2*a+1]);
            std::fill(recv[2*a].begin(),recv[2*a].end(),0);
            std::fill(recv[2*a+1].begin(),recv[2*a+1].end(),0);
        }
        m.compute+=MPI_Wtime()-t; t=MPI_Wtime();
        for(int a=0;a<3;++a) {
            int c=static_cast<int>(send[2*a].size());
            MPI_Sendrecv(send[2*a].data(),c,MPI_DOUBLE,neighbor[2*a],10+2*a,
                         recv[2*a+1].data(),c,MPI_DOUBLE,neighbor[2*a+1],10+2*a,comm,MPI_STATUS_IGNORE);
            MPI_Sendrecv(send[2*a+1].data(),c,MPI_DOUBLE,neighbor[2*a+1],11+2*a,
                         recv[2*a].data(),c,MPI_DOUBLE,neighbor[2*a],11+2*a,comm,MPI_STATUS_IGNORE);
        }
        m.halo+=MPI_Wtime()-t; ++m.halos; t=MPI_Wtime();
        for(int a=0;a<3;++a) { unpack(x,a,0,recv[2*a]); unpack(x,a,local[a]+1,recv[2*a+1]); }
        for(int i=1;i<=local[0];++i) for(int j=1;j<=local[1];++j) for(int k=1;k<=local[2];++k) {
            auto ix=at(i,j,k);
            out[ix]=diagonal*x[ix]
                -coeff[0]*(x[at(i-1,j,k)]+x[at(i+1,j,k)])
                -coeff[1]*(x[at(i,j-1,k)]+x[at(i,j+1,k)])
                -coeff[2]*(x[at(i,j,k-1)]+x[at(i,j,k+1)]);
        }
        m.compute+=MPI_Wtime()-t;
    }
    double dot(const Field &a,const Field &b,Metrics3 &m) const {
        double t=MPI_Wtime(),part=0,total=0;
        each([&](size_t k){ part+=a[k]*b[k]; });
        m.compute+=MPI_Wtime()-t; t=MPI_Wtime();
        MPI_Allreduce(&part,&total,1,MPI_DOUBLE,MPI_SUM,comm);
        m.reduction+=MPI_Wtime()-t; ++m.reductions; return total;
    }
    ~Grid3() { if(comm!=MPI_COMM_NULL) MPI_Comm_free(&comm); }
};

struct Solver3 {
    Grid3 &g;
    Field ax, residual, p, ap, next;
    explicit Solver3(Grid3 &grid):g(grid),ax(g.field()),residual(g.field()),p(g.field()),ap(g.field()),next(g.field()) {}
    Metrics3 solve(const Field &b,Field &x,bool cg,double tol,int maxiter,int check) {
        Metrics3 m; x=b;
        MPI_Barrier(g.comm); double start=MPI_Wtime();
        double denominator=std::max(std::sqrt(g.dot(b,b,m)),1e-30);
        g.apply(x,ax,m);
        double t=MPI_Wtime();
        g.each([&](size_t k){residual[k]=b[k]-ax[k]; p[k]=residual[k];});
        m.compute+=MPI_Wtime()-t;
        double rr=g.dot(residual,residual,m); ++m.checks;
        m.recursive=std::sqrt(rr)/denominator;
        if(cg) {
            while(std::isfinite(m.recursive) && m.recursive>tol && m.updates<maxiter) {
                g.apply(p,ap,m); double pap=g.dot(p,ap,m);
                if(!(pap>0) || !std::isfinite(pap)) {m.breakdown=true; break;}
                double a=rr/pap;
                if(!std::isfinite(a)) {m.breakdown=true; break;}
                t=MPI_Wtime(); g.each([&](size_t k){x[k]+=a*p[k]; residual[k]-=a*ap[k];}); m.compute+=MPI_Wtime()-t;
                double newer=g.dot(residual,residual,m); ++m.updates; ++m.checks;
                m.recursive=std::sqrt(newer)/denominator;
                if(!std::isfinite(m.recursive) || m.recursive<=tol) break;
                double beta=newer/rr;
                if(!std::isfinite(beta)) {m.breakdown=true; break;}
                t=MPI_Wtime(); g.each([&](size_t k){p[k]=residual[k]+beta*p[k];}); m.compute+=MPI_Wtime()-t;
                rr=newer;
            }
        } else {
            while(std::isfinite(m.recursive) && m.recursive>tol && m.updates<maxiter) {
                t=MPI_Wtime(); g.each([&](size_t k){next[k]=x[k]+residual[k]/g.diagonal;}); x.swap(next);
                m.compute+=MPI_Wtime()-t; ++m.updates;
                g.apply(x,ax,m);
                t=MPI_Wtime(); g.each([&](size_t k){residual[k]=b[k]-ax[k];}); m.compute+=MPI_Wtime()-t;
                if(m.updates==1 || m.updates%check==0 || m.updates==maxiter) {
                    rr=g.dot(residual,residual,m); ++m.checks; m.recursive=std::sqrt(rr)/denominator;
                }
            }
        }
        m.total=MPI_Wtime()-start;
        t=MPI_Wtime();
        Metrics3 verification;
        g.apply(x,ax,verification);
        g.each([&](size_t k){residual[k]=b[k]-ax[k];});
        m.actual=std::sqrt(g.dot(residual,residual,verification))/denominator;
        m.verification=MPI_Wtime()-t;
        m.ok=!m.breakdown && std::isfinite(m.actual) && m.actual<=tol && std::isfinite(m.recursive);
        return m;
    }
};
