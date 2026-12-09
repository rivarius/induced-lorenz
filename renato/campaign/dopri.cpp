// Adaptive Dormand-Prince 5(4), weighted RMS error control.
#define main old_main
#include "sweep.cpp"
#undef main
using Y=std::array<double,6>;
Y deriv(Y s,double r){Vec u{s[0],s[1],s[2]},v{s[3],s[4],s[5]}; auto a=field(u,r),w=tangent_field(u,v,r);return {a[0],a[1],a[2],w[0],w[1],w[2]};}
constexpr double A[7][7]={{0},{1./5},{3./40,9./40},{44./45,-56./15,32./9},{19372./6561,-25360./2187,64448./6561,-212./729},{9017./3168,-355./33,46732./5247,49./176,-5103./18656},{35./384,0,500./1113,125./192,-2187./6784,11./84}};
constexpr double B[7]={35./384,0,500./1113,125./192,-2187./6784,11./84,0};
constexpr double Bh[7]={5179./57600,0,7571./16695,393./640,-92097./339200,187./2100,1./40};
void advance_adaptive(Y& y,double r,double &dt,double tol,double interval,long &accept,long &reject){
  double t=0;
  while(t<interval-1e-13){
    double h=std::min(dt,interval-t);
    if(h<1e-13)throw std::runtime_error("tiny h");
    Y k[7];
    for(int i=0;i<7;i++){auto p=y;for(int m=0;m<i;m++)for(int j=0;j<6;j++)p[j]+=h*A[i][m]*k[m][j];k[i]=deriv(p,r);}
    auto z=y;double err=0;
    for(int j=0;j<6;j++){
      double e=0;
      for(int i=0;i<7;i++){z[j]+=h*B[i]*k[i][j];e+=h*(B[i]-Bh[i])*k[i][j];}
      double sc=tol*.01+tol*std::max(std::abs(y[j]),std::abs(z[j]));err+=(e/sc)*(e/sc);
    }
    err=sqrt(err/6);
    if(!std::isfinite(err))err=1e6;
    dt=std::clamp(h*(err==0?5.:std::clamp(.9*pow(err,-.2),.2,5.)),1e-12,.05);
    if(err<=1){y=z;t+=h;accept++; if(y[2]<=-1)throw std::runtime_error("outside domain");}else reject++;
  }
}
int main(){
 std::cout<<"r,rtol,ci,lambda150,lambda450,blockmin,blockmax,accepted,rejected,eq\n";
 struct Job{double r,tol;int i;};std::vector<Job> job;
 for(double r:{60.,65.,80.,80.06,80.08,82.})for(double tol:{1e-9,1e-10})for(int i:{0,2})job.push_back({r,tol,i});
 #pragma omp parallel for schedule(dynamic)
 for(int j=0;j<int(job.size());j++){
  auto a=job[j];auto u=seeds[a.i];Y y{u[0],u[1],u[2],1.,.5,.25};double dt=.001;long n=0,m=0;double sum=0,lambda=0,cur=0,mn=10,mx=-10;
  for(int t=1;t<=1050;t++){
   advance_adaptive(y,a.r,dt,a.tol,1.,n,m);
   double L=std::hypot(y[3],y[4],y[5]);for(int i=3;i<6;i++)y[i]/=L;
   if(t>600){sum+=log(L);cur+=log(L);if(t==750)lambda=sum/150;if((t-600)%75==0){mn=std::min(mn,cur/75);mx=std::max(mx,cur/75);cur=0;}}
  }
  Vec z{y[0],y[1],y[2]};int c=nearby_equilibrium(z,a.r,sqrt(b*(a.r-1)));
  #pragma omp critical
  std::cout<<std::setprecision(13)<<a.r<<","<<a.tol<<","<<a.i+1<<","<<lambda<<","<<sum/450<<","<<mn<<","<<mx<<","<<n<<","<<m<<","<<c<<"\n";
 }
}
