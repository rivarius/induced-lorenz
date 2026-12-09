// Compara destinos en el corte x=y a ambos lados del punto de disparo.
// El programa lee las filas de ciclos.csv y usa los métodos de sweep.cpp.
#define main barrido_completo
#include "sweep.cpp"
#undef main
#include <sstream>
int main(int argc, char** argv) {
    std::ifstream in(argc>1?argv[1]:"ciclos.csv");
    if(!in) {std::cerr << "Falta ciclos.csv\n"; return 1;}
    std::string line;
    std::getline(in,line);
    std::cout << "r,dx,dt,t_obs,x0_y0,z0,estado,lambda_max,lambda_1,lambda_2\n";
    while(std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        double r,a,T,eta;
        if(!(row>>r>>a>>T>>eta)) continue;
        if(!(r==60 || r==65 || r==80 || r==82)) continue;
        for(const double dx:{-1e-3,1e-3,-1e-4,1e-4})
          for(auto cfg:{Config{0.001,150,1000},Config{0.0005,450,2000}}) {
            double x=std::sqrt(b*(r-1))+a+dx,z=r-1+eta;
            auto run=integrate(r,{x,x,z},cfg,false);
            if(!run.ok) return 2;
            std::cout << std::setprecision(15) << r << ',' << dx << ',' << cfg.dt << ',' << cfg.observations << ',' << x << ',' << z << ',' << status(run) << ',' << run.lambda << ',' << run.first_half <<','<<run.last_half << '\n';
        }
    }
}
