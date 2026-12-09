// New independent sampling: reuse exact vector field and RK4 stages from archived sweep.
#define main old_main
#include "sweep.cpp"
#undef main
#include <random>
#include <sstream>
struct Hit {int code=99;double t=0; double d=0;};
// Capture is a numerical observation: stay within tol of the same sink at
// every time step for 30 units. Report detection time, not exact escape time.
Hit capture(double r,Vec u,double dt,double T,double tol=1e-4){
    Vec v{}; double gam=sqrt(b*(r-1));int prev=99;int n=0;int per=std::lround(1/dt);
    for(int k=1;k<=std::lround(T*per);k++){
        rk4<false>(u,v,r,dt);
        if(!std::isfinite(u[2]) || u[2]<=-h) return {98,k*dt,0};
        double sg=u[0]<0?-1:1;
        double d=norm_sq({u[0]-sg*gam,u[1]-sg*gam,u[2]-(r-1)});
        int code=(d<=tol*tol)?int(sg):99;
        if(code!=99 && code==prev) ++n; else n=(code==99?0:1);
        prev=code;
        if(n>=30*per) return {code,k*dt,sqrt(d)};
    }
    return {99,T,0};
}
int main(int argc,char**argv){
  std::string mode=argc>1?argv[1]:"crisis";
  if(mode=="lyap"){
    std::vector<double> rs={60,65,80,80.06,80.08,82};
    struct Job{double r,dt;int T,i;};std::vector<Job> jobs;
    for(double r:rs)for(double dt:{.001,.0005})for(int T:{150,450})for(int i:{0,2})jobs.push_back({r,dt,T,i});
    std::cout<<"r,dt,T,ci,lambda,half1,half2,eq\n";
    #pragma omp parallel for schedule(dynamic)
    for(size_t j=0;j<jobs.size();j++){
      auto a=jobs[j];auto v=integrate(a.r,seeds[a.i],{a.dt,a.T,int(std::lround(1/a.dt))},false);
      #pragma omp critical
      std::cout<<std::setprecision(12)<<a.r<<","<<a.dt<<","<<a.T<<","<<a.i+1<<","<<v.lambda<<","<<v.first_half<<","<<v.last_half<<","<<v.eq<<"\n";
    }
    return 0;
  }
  if(mode=="crisis"){
    std::mt19937_64 gen(33012026); std::uniform_real_distribution<double> U(-.05,.05);
    std::vector<Vec> cloud{{1,1,30}};for(int i=1;i<32;i++)cloud.push_back({1+U(gen),1+U(gen),30+10*U(gen)});
    std::vector<double> rs={60,65,80,80.04,80.06,80.062,80.065,80.07,80.075,80.078,80.08,80.09,80.10,80.12,80.16,80.24,80.4,82};
    std::cout<<"r,dt,seed,x0,y0,z0,code,t\n";
    #pragma omp parallel for schedule(dynamic)
    for(int j=0;j<int(rs.size()*cloud.size()*2);j++){
       int n=j%cloud.size(),k=j/cloud.size();double r=rs[k/2],dt=k%2?.002:.004;
       Hit q=capture(r,cloud[n],dt,4000);
       #pragma omp critical
       std::cout<<std::setprecision(13)<<r<<","<<dt<<","<<n<<","<<cloud[n][0]<<","<<cloud[n][1]<<","<<cloud[n][2]<<","<<q.code<<","<<q.t<<"\n";
    }
    return 0;
  }
  if(mode=="basins"){
    // Full 71 x 81 grid reconstructed by exact reflection. x=0 maps to origin.
    std::vector<double> rs{15,60,65,80,80.08,82};
    const int nx=12,nz=21;
    std::cout<<"r,x,z,dt,code,t\n";
    #pragma omp parallel for schedule(dynamic,4)
    for(int j=0;j<int(rs.size())*nx*nz;j++){
      int i=j%nx,k=j/nx%nz;double r=rs[j/nx/nz],x=i*0.45,z=-.9+k*(100.9/20);
      Hit q=(i==0)?Hit{0,0,0}:capture(r,{x,x,z},.002,1500);
      #pragma omp critical
      std::cout<<std::setprecision(12)<<r<<","<<x<<","<<z<<","<<.002<<","<<q.code<<","<<q.t<<"\n";
    }
    return 0;
  }
}
