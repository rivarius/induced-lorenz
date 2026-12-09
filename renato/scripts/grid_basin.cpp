// Independent finite-time classification on arbitrary archived x0=y0, z0 grid axes.
// Uses the original RK4 implementation, but a common capture protocol.
#define main sweep_original_main
#include "../campaign/sweep.cpp"
#undef main
#include <fstream>
#include <iomanip>
#include <stdexcept>

int main(int argc, char** argv) {
    if (argc != 6) {std::cerr<<"usage: grid_basin r dt horizon x.txt z.txt\n"; return 2;}
    const double r=std::stod(argv[1]), dt=std::stod(argv[2]), T=std::stod(argv[3]);
    if (!(r>1 && dt>0 && dt<=.01 && T>=30)) return 2;
    std::vector<double> xs,zs;
    for (int i=4;i<6;i++) {
        std::ifstream file(argv[i]); double v;
        auto& axis=i==4?xs:zs;
        while(file>>v) axis.push_back(v);
        if(axis.empty()) return 2;
    }
    const double gam=std::sqrt(b*(r-1));
    const long nsteps=std::lround(T/dt), confirm=std::ceil(30/dt);
    const size_t N=xs.size()*zs.size();
    std::vector<int> classes(N,3);
    std::vector<double> times(N,T);
    #pragma omp parallel for schedule(dynamic)
    for (long long i=0;i<static_cast<long long>(N);++i) {
        double x=xs[i%xs.size()], z=zs[i/xs.size()];
        if(z<-h){classes[i]=0;times[i]=0;continue;}
        if(std::abs(z+h)<1e-13 || std::abs(x)<1e-13){classes[i]=5;times[i]=0;continue;}
        Vec u{x,x,z}, v{};
        int previous=3; long count=0;
        for(long k=1;k<=nsteps;k++){
            rk4<false>(u,v,r,dt);
            if(!std::isfinite(u[0]) || !std::isfinite(u[1]) || !std::isfinite(u[2]) || u[2]<=-h){
                classes[i]=4;times[i]=k*dt;break;
            }
            const int code=u[0]>=0?1:2;
            const double sg=code==1?gam:-gam;
            int hit=norm_sq({u[0]-sg,u[1]-sg,u[2]-(r-1)})<=1e-8?code:3;
            count=(hit==3?0:hit==previous?count+1:1);
            previous=hit;
            if(count>=confirm){classes[i]=hit;times[i]=k*dt;break;}
        }
    }
    std::cout<<"x,z,code,t\n"<<std::setprecision(17);
    for(size_t i=0;i<N;i++) std::cout<<xs[i%xs.size()]<<','<<zs[i/xs.size()]<<','<<classes[i]<<','<<times[i]<<'\n';
}
