// Poincare returns from the same cloud. Fold by symmetry; detect maxima of |x|.
#define main old_main
#include "sweep.cpp"
#undef main
#include <random>
int main(){
 std::vector<double> rs{80,80.06,80.068,80.0688,80.069,80.08};
 std::mt19937_64 gen(33012026);std::uniform_real_distribution<double> U(-.05,.05);
 std::vector<Vec> cloud{{1,1,30}};for(int i=1;i<8;i++)cloud.push_back({1+U(gen),1+U(gen),30+10*U(gen)});
 std::cout<<"r,dt,seed,t,x,z\n";
 #pragma omp parallel for schedule(dynamic)
 for(int job=0;job<int(rs.size()*cloud.size()*2);job++){
  int k=job/cloud.size(),i=job%cloud.size();double r=rs[k/2],dt=k%2?.001:.002;Vec u=cloud[i],v{};std::vector<std::array<double,3>> hits;
  for(int j=1;j<=int(4000/dt);j++){
   auto old=u;rk4<false>(u,v,r,dt);
   if(u[2]<=-1 || !std::isfinite(u[2]))break;
   double p=old[1]-old[0],q=u[1]-u[0];
   if(j*dt>30 && p*q<0 && u[2]>128 && u[2]<135 && u[0]*q<0 && std::abs(u[0])>3.9 && std::abs(u[0])<5.1){
       double a=0,b=dt;Vec w;
       for(int l=0;l<22;l++){double m=(a+b)*.5;w=old;rk4<false>(w,v,r,m);if((w[1]-w[0])*p>0)a=m;else b=m;}
       hits.push_back({(j-1)*dt+(a+b)*.5,std::abs(w[0]),w[2]});
   }
   if(j%int(1/dt)==0 && norm_sq({std::abs(u[0])-sqrt(.1*(r-1)),std::abs(u[1])-sqrt(.1*(r-1)),u[2]-r+1})<1e-8)break;
  }
  #pragma omp critical
  for(auto g:hits)std::cout<<std::setprecision(14)<<r<<","<<dt<<","<<i<<","<<g[0]<<","<<g[1]<<","<<g[2]<<"\n";
 }
}
