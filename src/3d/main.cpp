#include "heat3d.hpp"
#include <array>
#include <cerrno>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

struct Options3 {
    std::array<int,3> n{128,128,128}, dims{0,0,0};
    std::array<double,3> h{.01,.01,.01};
    double alpha=1, dt=0, r=2, tol=1e-8;
    int steps=5, warmup=1, maxiter=10000, check=10, trial=1;
    std::string solver="cg", init="gaussian", output, dump, slice_prefix, snapshots;
};
static int integer(const std::string &v) {
    size_t n=0; int x=std::stoi(v,&n); if(n!=v.size()) throw std::runtime_error("invalid integer: "+v); return x;
}
static double real(const std::string &v) {
    size_t n=0; double x=std::stod(v,&n); if(n!=v.size() || !std::isfinite(x)) throw std::runtime_error("invalid number: "+v); return x;
}
static Options3 parse3(int argc,char **argv) {
    Options3 o; bool manual[3]={}, spacing[3]={}, have_h=false, have_r=false, have_dt=false, aut=false;
    for(int i=1;i<argc;++i) {
        std::string s=argv[i];
        if(s=="--help") {
            std::cout<<"--Nx --Ny --Nz --px --py --pz | --auto-dims --h H --r R | --hx --hy --hz --dt DT "
                       "--alpha --solver cg|jacobi --init gaussian|sine|zero --steps --warmup-steps "
                       "--tol --max-iter --jacobi-check-every --trial --output --dump-field "
                       "--slice-prefix --snapshot-steps 0,10,...\n";
            std::exit(0);
        }
        if(s=="--auto-dims") { aut=true; continue; }
        if(i+1>=argc) throw std::runtime_error("missing value for "+s);
        std::string v=argv[++i];
        if(s=="--Nx") o.n[0]=integer(v); else if(s=="--Ny") o.n[1]=integer(v); else if(s=="--Nz") o.n[2]=integer(v);
        else if(s=="--px") {o.dims[0]=integer(v);manual[0]=true;} else if(s=="--py") {o.dims[1]=integer(v);manual[1]=true;} else if(s=="--pz") {o.dims[2]=integer(v);manual[2]=true;}
        else if(s=="--h") {o.h.fill(real(v)); have_h=true;}
        else if(s=="--hx") {o.h[0]=real(v);spacing[0]=true;} else if(s=="--hy") {o.h[1]=real(v);spacing[1]=true;} else if(s=="--hz") {o.h[2]=real(v);spacing[2]=true;}
        else if(s=="--dt") {o.dt=real(v);have_dt=true;} else if(s=="--r") {o.r=real(v);have_r=true;}
        else if(s=="--alpha") o.alpha=real(v); else if(s=="--tol") o.tol=real(v);
        else if(s=="--steps") o.steps=integer(v); else if(s=="--warmup-steps") o.warmup=integer(v);
        else if(s=="--max-iter") o.maxiter=integer(v); else if(s=="--jacobi-check-every") o.check=integer(v);
        else if(s=="--trial") o.trial=integer(v); else if(s=="--solver") o.solver=v; else if(s=="--init") o.init=v;
        else if(s=="--output") o.output=v; else if(s=="--dump-field") o.dump=v;
        else if(s=="--slice-prefix") o.slice_prefix=v; else if(s=="--snapshot-steps") o.snapshots=v;
        else throw std::runtime_error("unknown option: "+s);
    }
    bool any_manual=manual[0]||manual[1]||manual[2], any_spacing=spacing[0]||spacing[1]||spacing[2];
    if((any_manual && !(manual[0]&&manual[1]&&manual[2])) || (aut && any_manual)) throw std::runtime_error("supply all process dimensions or auto");
    if(any_spacing && (!(spacing[0]&&spacing[1]&&spacing[2]) || have_h || have_r || !have_dt)) throw std::runtime_error("unequal spacings require hx,hy,hz and dt only");
    if(have_dt && have_r) throw std::runtime_error("dt and r are mutually exclusive");
    if(o.alpha<=0 || o.tol<=0 || o.r<=0 || o.steps<1 || o.warmup<0 || o.maxiter<1 || o.check<1 ||
       o.trial<1 || (o.solver!="cg" && o.solver!="jacobi") ||
       (o.init!="gaussian" && o.init!="sine" && o.init!="zero")) throw std::runtime_error("invalid argument");
    for(int a=0;a<3;++a) if(o.n[a]<1 || o.n[a]>std::numeric_limits<int>::max()-2 || !(o.h[a]>0)) throw std::runtime_error("invalid grid or spacing");
    if(!have_dt) o.dt=o.r*o.h[0]*o.h[0]/o.alpha;
    if(!(o.dt>0) || !std::isfinite(o.dt)) throw std::runtime_error("invalid timestep");
    return o;
}
static void initialize3(const Grid3 &g,const Options3 &o,Field &x) {
    double pi=std::acos(-1.0);
    for(int i=1;i<=g.local[0];++i) for(int j=1;j<=g.local[1];++j) for(int k=1;k<=g.local[2];++k) {
        double u=double(g.offset[0]+i)/(o.n[0]+1.0),v=double(g.offset[1]+j)/(o.n[1]+1.0),w=double(g.offset[2]+k)/(o.n[2]+1.0);
        double value=std::sin(pi*u)*std::sin(pi*v)*std::sin(pi*w);
        if(o.init=="zero") value=0;
        else if(o.init=="gaussian") value*=.25+1.1*std::exp(-(std::pow(u-.30,2)+std::pow(v-.35,2)+std::pow(w-.40,2))/.012)
                         +.65*std::exp(-(std::pow(u-.74,2)+std::pow(v-.63,2)+std::pow(w-.67,2))/.006);
        x[g.at(i,j,k)]=value;
    }
}
static std::vector<int> parse_snapshots(const Options3 &o) {
    std::vector<int> result;
    if(o.snapshots.empty()) return result;
    if(o.slice_prefix.empty()) throw std::runtime_error("snapshot steps require --slice-prefix");
    std::stringstream s(o.snapshots); std::string value;
    while(std::getline(s,value,',')) {
        int n=integer(value);
        if(n<0 || n>o.steps) throw std::runtime_error("snapshot step out of range");
        result.push_back(n);
    }
    return result;
}
static void write_slice3(const Grid3 &g,const Options3 &o,const Field &x,int step) {
    size_t count=static_cast<size_t>(o.n[0])*o.n[1];
    if(count>10000000 || count>static_cast<size_t>(std::numeric_limits<int>::max())) throw std::runtime_error("slice too large");
    Field part(count,0),all(g.rank==0?count:0); int plane=o.n[2]/2;
    if(plane>=g.offset[2] && plane<g.offset[2]+g.local[2]) {
        int k=plane-g.offset[2]+1;
        for(int i=1;i<=g.local[0];++i) for(int j=1;j<=g.local[1];++j)
            part[static_cast<size_t>(g.offset[0]+i-1)*o.n[1]+g.offset[1]+j-1]=x[g.at(i,j,k)];
    }
    MPI_Reduce(part.data(),g.rank==0?all.data():nullptr,static_cast<int>(count),MPI_DOUBLE,MPI_SUM,0,g.comm);
    if(g.rank==0) {
        std::string path=o.slice_prefix+"_step"+std::to_string(step)+".csv";
        std::ifstream prior(path); if(prior.good()) throw std::runtime_error("slice output exists: "+path);
        std::ofstream f(path); if(!f) throw std::runtime_error("cannot write slice: "+path);
        f<<std::setprecision(17);
        for(int i=0;i<o.n[0];++i) {for(int j=0;j<o.n[1];++j) f<<(j?",":"")<<all[static_cast<size_t>(i)*o.n[1]+j]; f<<'\n';}
        if(!f) throw std::runtime_error("slice write failed");
    }
}
static void dump_field3(const Grid3 &g,const Options3 &o,const Field &x) {
    size_t count=static_cast<size_t>(o.n[0])*o.n[1];
    if(count>1000000/static_cast<size_t>(o.n[2])) throw std::runtime_error("dump-field limited to one million cells");
    count*=o.n[2]; Field part(count,0),all(g.rank==0?count:0);
    for(int i=1;i<=g.local[0];++i) for(int j=1;j<=g.local[1];++j) for(int k=1;k<=g.local[2];++k)
        part[(static_cast<size_t>(g.offset[0]+i-1)*o.n[1]+g.offset[1]+j-1)*o.n[2]+g.offset[2]+k-1]=x[g.at(i,j,k)];
    MPI_Reduce(part.data(),g.rank==0?all.data():nullptr,static_cast<int>(count),MPI_DOUBLE,MPI_SUM,0,g.comm);
    if(g.rank==0) {
        std::ifstream prior(o.dump); if(prior.good()) throw std::runtime_error("field output exists");
        std::ofstream f(o.dump); if(!f) throw std::runtime_error("cannot write field");
        f<<std::setprecision(17); for(double v:all) f<<v<<'\n';
        if(!f) throw std::runtime_error("field write failed");
    }
}
static void num(std::ostream &out,double x) { if(std::isfinite(x)) out<<x; else out<<"null"; }
static std::string escape3(const std::string &s) {
    std::string out; for(unsigned char c:s) {if(c=='"' || c=='\\') {out+='\\';out+=char(c);} else if(c>=32) out+=char(c);} return out;
}
static void array3(std::ostream &out,const std::array<int,3>&a) {out<<'['<<a[0]<<','<<a[1]<<','<<a[2]<<']';}
static void array3d(std::ostream &out,const std::array<double,3>&a) {out<<'[';num(out,a[0]);out<<',';num(out,a[1]);out<<',';num(out,a[2]);out<<']';}

int main(int argc,char **argv) {
    MPI_Init(&argc,&argv); int worldrank=0; MPI_Comm_rank(MPI_COMM_WORLD,&worldrank);
    try {
        Options3 o=parse3(argc,argv);
        std::array<double,3> r{}; for(int a=0;a<3;++a) {r[a]=o.alpha*o.dt/(o.h[a]*o.h[a]); if(!std::isfinite(r[a]) || !(r[a]>0)) throw std::runtime_error("invalid coefficients");}
        std::vector<int> snapshot=parse_snapshots(o);
        Grid3 g(o.n,o.dims,r);
        Field x=g.field(), b=g.field(); Solver3 solver(g); initialize3(g,o,x);
        for(int i=0;i<o.warmup;++i) {b=x; auto m=solver.solve(b,x,o.solver=="cg",o.tol,o.maxiter,o.check); if(!m.ok) throw std::runtime_error("warmup failed");}
        initialize3(g,o,x);
        if(std::find(snapshot.begin(),snapshot.end(),0)!=snapshot.end()) write_slice3(g,o,x,0);
        std::vector<Metrics3> steps; std::vector<std::vector<double>> all_times; std::vector<int> critical;
        bool ok=true; MPI_Barrier(g.comm); double run_start=MPI_Wtime();
        for(int i=0;i<o.steps;++i) {
            b=x; auto m=solver.solve(b,x,o.solver=="cg",o.tol,o.maxiter,o.check); steps.push_back(m);
            double local[6]={m.total,m.compute,m.halo,m.reduction,m.verification,m.actual};
            std::vector<double> records(g.rank==0?6*g.size:0);
            MPI_Gather(local,6,MPI_DOUBLE,g.rank==0?records.data():nullptr,6,MPI_DOUBLE,0,g.comm);
            int chosen=0;
            if(g.rank==0) for(int rank=1;rank<g.size;++rank) if(records[6*rank]>records[6*chosen]) chosen=rank;
            MPI_Bcast(&chosen,1,MPI_INT,0,g.comm); critical.push_back(chosen);
            if(g.rank==0) all_times.push_back(records);
            if(std::find(snapshot.begin(),snapshot.end(),i+1)!=snapshot.end()) write_slice3(g,o,x,i+1);
            if(!m.ok) {ok=false;break;}
        }
        double local_wall=MPI_Wtime()-run_start,wall=0;
        MPI_Reduce(&local_wall,&wall,1,MPI_DOUBLE,MPI_MAX,0,g.comm);
        if(!o.dump.empty()) dump_field3(g,o,x);
        char host[MPI_MAX_PROCESSOR_NAME]={}; int len=0; MPI_Get_processor_name(host,&len);
        std::vector<char> hosts(g.rank==0?static_cast<size_t>(g.size)*MPI_MAX_PROCESSOR_NAME:0);
        MPI_Gather(host,MPI_MAX_PROCESSOR_NAME,MPI_CHAR,g.rank==0?hosts.data():nullptr,MPI_MAX_PROCESSOR_NAME,MPI_CHAR,0,g.comm);
        int meta[15]={g.coord[0],g.coord[1],g.coord[2],g.local[0],g.local[1],g.local[2],g.offset[0],g.offset[1],g.offset[2],
                      g.neighbor[0],g.neighbor[1],g.neighbor[2],g.neighbor[3],g.neighbor[4],g.neighbor[5]};
        std::vector<int> metadata(g.rank==0?15*g.size:0);
        MPI_Gather(meta,15,MPI_INT,g.rank==0?metadata.data():nullptr,15,MPI_INT,0,g.comm);
        if(g.rank==0) {
            double sum[5]={}; long iterations=0,halos=0,reductions=0,checks=0; double maxres=0;
            for(size_t s=0;s<steps.size();++s) {
                auto &v=all_times[s]; int c=critical[s];
                sum[0]+=v[6*c]; sum[1]+=v[6*c+1]; sum[2]+=v[6*c+2]; sum[3]+=v[6*c+3];
                sum[4]+=v[6*c]-v[6*c+1]-v[6*c+2]-v[6*c+3];
                iterations+=steps[s].updates; halos+=steps[s].halos; reductions+=steps[s].reductions; checks+=steps[s].checks;
                maxres=std::max(maxres,steps[s].actual);
            }
            std::ostringstream out; out<<std::setprecision(17);
            out<<"{\"status\":\""<<(ok?"ok":"nonconverged")<<"\",\"solver\":\""<<o.solver<<"\",\"init\":\""<<o.init<<"\",\"N\":";
            array3(out,o.n); out<<",\"P\":"<<g.size<<",\"cart_dims\":";array3(out,g.dims);
            out<<",\"h\":";array3d(out,o.h); out<<",\"coefficients\":";array3d(out,r);
            out<<",\"alpha\":"<<o.alpha<<",\"dt\":"<<o.dt<<",\"tol\":"<<o.tol<<",\"max_iter\":"<<o.maxiter
               <<",\"jacobi_check_every\":"<<o.check<<",\"steps_requested\":"<<o.steps<<",\"steps_completed\":"<<steps.size()
               <<",\"physical_final_time\":"<<steps.size()*o.dt<<",\"warmup_steps\":"<<o.warmup<<",\"trial\":"<<o.trial
               <<",\"iteration_total\":"<<iterations<<",\"halo_count\":"<<halos<<",\"allreduce_count\":"<<reductions<<",\"residual_checks\":"<<checks
               <<",\"residual_rel_max\":";num(out,maxres);
            out<<",\"solve_total_s\":"<<sum[0]<<",\"compute_s\":"<<sum[1]<<",\"halo_s\":"<<sum[2]<<",\"reduction_s\":"<<sum[3]
               <<",\"other_s\":"<<sum[4]<<",\"full_run_wall_s\":"<<wall<<",\"step_timings\":[";
            for(size_t s=0;s<steps.size();++s) {
                if(s) out<<','; int c=critical[s]; auto &v=all_times[s]; auto &m=steps[s];
                out<<"{\"step\":"<<s+1<<",\"critical_rank\":"<<c<<",\"total_s\":"<<v[6*c]<<",\"compute_s\":"<<v[6*c+1]
                   <<",\"halo_s\":"<<v[6*c+2]<<",\"reduction_s\":"<<v[6*c+3]<<",\"verification_s\":"<<v[6*c+4]
                   <<",\"updates\":"<<m.updates<<",\"breakdown\":"<<(m.breakdown?"true":"false")<<",\"recursive_residual\":";num(out,m.recursive);
                out<<",\"true_residual\":";num(out,m.actual);
                out<<",\"rank_timings\":[";
                for(int rank=0;rank<g.size;++rank) {if(rank) out<<','; out<<'[';for(int k=0;k<5;++k) {if(k) out<<',';num(out,v[6*rank+k]);} out<<']';}
                out<<"]}";
            }
            out<<"],\"ranks\":[";
            for(int rank=0;rank<g.size;++rank) {
                if(rank) out<<','; const int *m=metadata.data()+15*rank;
                out<<"{\"rank\":"<<rank<<",\"host\":\""<<escape3(hosts.data()+static_cast<size_t>(rank)*MPI_MAX_PROCESSOR_NAME)
                   <<"\",\"coord\":["<<m[0]<<','<<m[1]<<','<<m[2]<<"],\"local\":["<<m[3]<<','<<m[4]<<','<<m[5]
                   <<"],\"offset\":["<<m[6]<<','<<m[7]<<','<<m[8]<<"],\"neighbors\":[";
                for(int k=0;k<6;++k) {if(k) out<<',';if(m[9+k]==MPI_PROC_NULL) out<<"null"; else out<<m[9+k];}
                out<<"]}";
            }
            out<<"]}";
            if(o.output.empty()) std::cout<<out.str()<<'\n';
            else {
                std::ifstream prior(o.output); if(prior.good()) throw std::runtime_error("output already exists");
                std::string tmp=o.output+".tmp"; std::ifstream oldtmp(tmp); if(oldtmp.good()) throw std::runtime_error("temporary output already exists");
                {std::ofstream f(tmp); if(!f) throw std::runtime_error("cannot create output"); f<<out.str()<<'\n'; if(!f) throw std::runtime_error("cannot write output");}
                if(std::rename(tmp.c_str(),o.output.c_str())!=0) throw std::runtime_error("cannot publish output");
            }
        }
        MPI_Barrier(g.comm);
        // Free the Cartesian communicator before finalizing MPI.
        MPI_Comm_free(&g.comm); MPI_Finalize(); return ok?0:2;
    } catch(const std::exception &e) {if(worldrank==0) std::cerr<<"error: "<<e.what()<<'\n'; MPI_Abort(MPI_COMM_WORLD,1); return 1;}
}
