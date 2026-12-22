// Independent deterministic integration of conditional TA moments.
// Parent-centered spherical coordinates with polar axis along the parent.
// Azimuth is averaged analytically, the half-normal in log |Z| numerically.
#include "TabulatedSource.h"
#include "NegativeParticleSampling.h"
#include "ParticleGroup.h"
#include "SimulationConfig.h"
#include "Constants.h"
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
using namespace coulomb;
using M=std::array<double,13>;
double simpson(int j,int n) { return (j==0||j==n ? 1 : j%2 ? 4 : 2)/3.0; }

// Angular Gauss-Legendre nodes avoid subtracting low-accuracy angular
// integrals when the signed mass defect is many orders below each gain.
void integrate(int nr,int na,double adt) {
    std::vector<double> nodes(na),weights(na);
    for(int j=0;j<na;++j) {
        double mu=std::cos(pi*(j+0.75)/(na+0.5)),deriv=0;
        for(int iteration=0;iteration<15;++iteration) {
            double prev=0,P=1;
            for(int k=1;k<=na;++k) {
                double next=((2*k-1)*mu*P-(k-1)*prev)/k;
                prev=P; P=next;
            }
            deriv=na*(prev-mu*P)/(1-mu*mu);
            mu-=P/deriv;
            if(std::abs(P/deriv)<1e-15) break;
        }
        nodes[j]=mu;
        weights[j]=2/((1-mu*mu)*deriv*deriv);
    }
    M sum[4]{};
    ParaClass p;
    p.dt=adt; p.coeffBinaryColl=1;
    NeParticleGroup g;
    g.rho=g.rhoM=g.tprtM=1;
    NegativeParticleSampling original;
    for(int axis=0;axis<2;++axis) {
        const double R=axis==0 ? 2 : 1, sign=axis==0 ? 1 : -1;
        std::vector<double> parent{R,0,0};
        for(int i=1;i<=nr;++i) {
            const double t=double(i)/nr,r=11*t*t*t*t*t,a=r*r*r/(2*adt);
            const double rw=sign*simpson(i,nr)*55*t*t*t*t/nr*r*r/std::sqrt(2*pi);
            const auto v=TabulatedSource::scaled(a);
            const double i2=TabulatedSource::scaledI2(a)/std::pow(a,2.0/3)*std::pow(2*adt,4.0/3)/4;
            const double i0=v[0]/std::pow(a,2.0/3);
            const double i1=v[1]/std::cbrt(a)*std::pow(2*adt,2.0/3)/2;
            // b=cos^2(theta/2). Moments of b for the independent TA reference.
            double b[5]{};
            const double h=38.0/nr;
            for(int l=0;l<=nr;++l) {
                const double z=std::exp(-35+l*h),u=1/(1+z*z/(2*a));
                double weight=h*simpson(l,nr)*std::sqrt(2/pi)*z*std::exp(-z*z/2);
                for(double& val:b) { val+=weight; weight*=u; }
            }
            for(int j=0;j<na;++j) {
                const double mu=nodes[j], m2=mu*mu, s=1-m2;
                const double x=R+r*mu, y=r*std::sqrt(s), y2=y*y;
                const double w=rw*weights[j]*std::exp(-0.5*(x*x+y2));
                const std::vector<double> vel{x,y,0};
                double old=original.evaluateSource(vel,parent,g,p)/original.evaluateMaxwellian(vel,g)-1;
                if(r>=6*std::sqrt(2.0) && old>0) old=0;
                const double P=R*R*s/2;
                const double approx=i0+(P-1)*i1;
                const double next=approx+(P*P/4-P+0.5)*i2;
                // z is the axial component of the outgoing relative displacement / r.
                const double z1=mu*b[1], z2=m2*b[2]+s*(b[1]-b[2])/2;
                const double z3=mu*m2*b[3]+1.5*mu*s*(b[2]-b[3]);
                const double z4=m2*m2*b[4]+3*m2*s*(b[3]-b[4])+
                    0.375*s*s*(b[2]-2*b[3]+b[4]);
                const double bz2=m2*b[3]+s*(b[2]-b[3])/2;
                auto add=[&](int idx,double pre,double post) {
                    sum[0][idx]+=w*(post-pre);
                    sum[1][idx]+=w*pre*old;
                    sum[2][idx]+=w*pre*approx;
                    sum[3][idx]+=w*pre*next;
                };
                add(0,1,1);
                const int k=axis*4;
                add(k+1,x,R+r*z1);
                add(k+2,x*x,R*R+2*R*r*z1+r*r*z2);
                add(k+3,x*x*x,R*R*R+3*R*R*r*z1+3*R*r*r*z2+r*r*r*z3);
                add(k+4,x*x*x*x,std::pow(R,4)+4*R*R*R*r*z1+6*R*R*r*r*z2+
                    4*R*r*r*r*z3+std::pow(r,4)*z4);
                for(int d=0;d<3;++d) if(d!=axis) {
                    add(d*4+2,y2/2,r*r*(b[1]-z2)/2);
                    add(d*4+4,0.375*y2*y2,0.375*std::pow(r,4)*(b[2]-2*bz2+z4));
                }
            }
        }
    }
    const char* names[]={"TA","original","section5","i2"};
    for(int i=0;i<4;++i) {
        std::cout<<nr<<','<<na<<','<<adt<<','<<names[i];
        for(double v:sum[i]) std::cout<<','<<v;
        std::cout<<'\n';
    }
}
int main() {
    std::cout<<std::setprecision(14)<<"nr,na,Adt,method,m0,x1,x2,x3,x4,y1,y2,y3,y4,z1,z2,z3,z4\n";
    for(double adt:{0.001,0.01,0.05,0.1}) {
        integrate(512,32,adt);
        integrate(1024,64,adt);
    }
}
