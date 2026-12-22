// Section 6.2. Time the source increment only, no F-F or tagged collisions.
#include "Collisions.h"
#include "NegativeParticleSampling.h"
#include "TabulatedSource.h"
#include "ParticleGroup.h"
#include "RandomSampling.h"
#include "SimulationConfig.h"
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace coulomb;
using Clock=std::chrono::steady_clock;
using Moments13=std::array<double,13>;

static void accumulate(Moments13& m,const std::vector<double>& v,double sign) {
    m[0]+=sign;
    for(int k=0;k<3;++k) {
        double x=sign;
        for(int l=1;l<=4;++l) {
            x*=v[k];
            m[4*k+l]+=x;
        }
    }
}
static double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

int main() {
    const auto start=Clock::now();
    const auto check=TabulatedSource::scaled(1);
    std::cerr<<"table_seconds="<<elapsed(start)<<" check="<<check[0]<<"\n";
    std::cout<<std::setprecision(13)
             <<"Adt,method,batch,pairs,seconds,outputs,m0,x1,x2,x3,x4,y1,y2,y3,y4,z1,z2,z3,z4\n";
    const std::vector<double> vp{2,0,0},vn{0,1,0};
    constexpr int n=512, batches=48;
    NeParticleGroup g;
    g.rhoM=g.rho=g.tprtM=1;
    for(int i=0;i<n;++i) {
        g.pushBack(Particle1D3D(vp),ParticleKind::Positive);
        g.pushBack(Particle1D3D(vn),ParticleKind::Negative);
    }
    g.computeMoments();
    const char* names[]={"TA","original100","section5","original1","i2"};
    int scenario=0;
    for(double adt:{0.001,0.01,0.05,0.1}) {
        ParaClass p;
        p.dt=adt;
        p.coeffBinaryColl=1;
        NegativeParticleSampling sampler;
        const auto before=Clock::now();
        sampler.updateBounds(g,p);
        std::cerr<<"A_dt="<<adt<<" original_bounds_seconds="<<elapsed(before)<<"\n";
        for(int batch=0;batch<batches;++batch) {
            for(int pos=0;pos<5;++pos) {
                const int method=(pos+batch)%5;
                const int repeats=16;
                const int pairs=n*repeats;
                RandomContext context;
                context.reseed(17121+scenario*10000+batch*10+method);
                RandomSampling rng(context);
                CollisionOperator ta(p,context);
                p.includeI2=method==4;
                p.tabulatedSource=method==2 || p.includeI2;
                p.nPickupNeg=method==3 ? 1 : 100;
                Moments13 sums{};
                int outputs=0;
                const auto t=Clock::now();
                if(method==0) {
                    std::vector<double> v(3);
                    for(int i=0;i<pairs;++i) {
                        for(double& x:v) x=rng.normal();
                        // Common initial M sample cancels in the signed difference.
                        accumulate(sums,ta.collidePair(v,vp).first,1);
                        accumulate(sums,ta.collidePair(v,vn).first,-1);
                    }
                } else {
                    for(int j=0;j<repeats;++j) {
                        NeParticleGroup out;
                        sampler.sampleDelta(g,out,p,1.0/n,context);
                        for(auto k:{ParticleKind::Positive,ParticleKind::Negative}) {
                            outputs+=out.size(k);
                            for(const auto& particle:out.list(k))
                                accumulate(sums,particle.velocity(),k==ParticleKind::Positive ? 1 : -1);
                        }
                    }
                }
                const double seconds=elapsed(t);
                std::cout<<adt<<','<<names[method]<<','<<batch<<','<<pairs<<','
                         <<seconds<<','<<outputs;
                for(double x:sums) std::cout<<','<<x/pairs;
                std::cout<<'\n';
            }
            std::cout.flush();
        }
        ++scenario;
    }
}
