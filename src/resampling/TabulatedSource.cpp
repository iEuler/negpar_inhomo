#include "TabulatedSource.h"
#include "Constants.h"
#include "ParticleGroup.h"
#include "RandomSampling.h"
#include "SimulationConfig.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace coulomb {
namespace {
using Triple = std::array<double,3>;
constexpr double minLog = -36, maxLog = 24, frequency = 128;
constexpr int last = int((maxLog-minLog)*frequency);
constexpr double bound0 = 0.17, bound1 = 0.5, bound2 = 0.75;

// Coefficient of z^2 in exp(-z)(1+P*z+P^2*z^2/4).
double quadratic(double P) { return 0.5 + P*(0.25*P-1); }

// Store the scaled functions used by rejection, not the singular I_k.
// In (33) subtract the normalized Gaussian in t=sqrt(a)*z*(1+z^2)^.75
// inside the integral. Factoring sqrt(1+z^2)-1 avoids cancellation.
Triple quadrature(double a) {
    constexpr int n=384;
    const double h=std::min(std::sqrt(56/a),std::pow(56/a,0.2))/n;
    double s0=0,s1=0,s2=0;
    for (int j=1;j<=n;++j) {
        const double z=j*h, x=z*z, w=std::sqrt(1+x), y=x/(1+w);
        const double weight=(j==n ? 1 : (j%2 ? 4 : 2)) *
            std::exp(-a*x*w*w*w)/std::sqrt(w);
        s0+=weight*y*y*(7.5+y*(10+y*(5+y)));
        const double linear=weight*a*x*w*w*w*w*w;
        s1+=linear;
        s2+=linear*a*x;
    }
    const double norm=2*std::sqrt(a/pi)*h/3;
    return {norm*std::pow(a,2.0/3)*s0,norm*s1,norm*s2};
}

// Integral from 0 to 1 of exp(-q^2*(1-x^2)) dx = Dawson(q)/q.
double dawsonRatio(double q2) {
    if (q2>40) {
        double sum=1,term=1;
        for(int i=1;i<=14;++i) {
            term*=(2*i-1)/(2*q2);
            sum+=term;
        }
        return sum/(2*q2);
    }
    double term=1,sum=1;
    for(int j=1;j<=180;++j) {
        term*=q2/j;
        const double add=term/(2*j+1);
        sum+=add;
        if(add<1e-16*sum) break;
    }
    return std::exp(-q2)*sum;
}

template<class F>
double cubic(double x, int end, F value) {
    const int i=std::clamp(static_cast<int>(x)-1,0,end-3);
    const double t=x-i;
    return (value(i+3)*t*(t-1)*(t-2)-value(i)*(t-1)*(t-2)*(t-3))/6
        +(value(i+1)*t*(t-2)*(t-3)-value(i+2)*t*(t-1)*(t-3))/2;
}

struct Tables {
    std::array<Triple,last+1> data;
    std::array<double,2561> radial;
    Tables() {
        for(int i=0;i<=last;++i)
            data[i]=quadrature(std::exp(minLog+i/frequency));
        for(int i=0;i<=2560;++i) radial[i]=dawsonRatio(i/64.0);
    }
    double radial0(double q2) const {
        return q2>40 ? dawsonRatio(q2) :
            cubic(q2*64,2560,[&](int i){return radial[i];});
    }
};
const Tables& tables() {
    static const Tables t;
    return t;
}

// Completing the square in M(v)/|v-parent|^p gives a normal mixture.
// Return the conditional variance divided by T. For p=2, x=sqrt(var/T)
// has density proportional to exp(-q^2*(1-x^2)). For p=1,
// z=sqrt(1-var/T) has density proportional to exp(-q^2*z^2).
double varianceFraction(bool first,double q2,RandomSampling& rng) {
    if(first) {
        if(q2<1) {
            for(;;) {
                const double x=rng.uniform();
                if(rng.uniform()<=std::exp(-q2*(1-x*x))) return x*x;
            }
        }
        for(;;) {
            const double y=-std::log(rng.uniform())/q2;
            if(y<1 && rng.uniform()<=std::exp(-q2*y*(1-y))) return (1-y)*(1-y);
        }
    }
    if(q2<1) {
        for(;;) {
            const double z=rng.uniform();
            if(rng.uniform()<=std::exp(-q2*z*z)) return 1-z*z;
        }
    }
    for(;;) {
        const double z=rng.normal()/std::sqrt(2*q2);
        if(std::abs(z)<1) return 1-z*z;
    }
}
} // namespace

std::array<double,2> TabulatedSource::scaled(double a) {
    if(!(a>0) || !std::isfinite(a)) throw std::domain_error("Expected finite positive a");
    const auto& data=tables().data;
    const double logA=std::log(a);
    // Leading power laws from (33), matched to the boundary values.
    if(logA<minLog)
        return {data.front()[0]*std::exp((logA-minLog)/15),0.2};
    if(logA>maxLog)
        return {data.back()[0]*std::exp(-4*(logA-maxLog)/3),0.5};
    const double u=(logA-minLog)*frequency;
    return {cubic(u,last,[&](int i){return data[i][0];}),
            cubic(u,last,[&](int i){return data[i][1];})};
}

double TabulatedSource::scaledI2(double a) {
    if(!(a>0) || !std::isfinite(a)) throw std::domain_error("Expected finite positive a");
    const auto& data=tables().data;
    const double logA=std::log(a);
    // I2 is O(a^(-1/15)) near zero. The scaled large-a limit is E[t^4].
    if(logA<minLog) return data.front()[2]*std::exp(0.6*(logA-minLog));
    if(logA>maxLog) return bound2;
    return cubic((logA-minLog)*frequency,last,[&](int i){return data[i][2];});
}

void TabulatedSource::sample(const NeParticleGroup& g,NeParticleGroup& out,
                             const ParaClass& p,RandomContext& context) {
    const double tau=2*p.coeffBinaryColl*p.dt;
    if(tau==0 || g.rhoM==0) return;
    const double T=g.tprtM;
    if(!(T>0 && g.rhoF>0 && g.rhoM>0 && tau>0))
        throw std::domain_error("Invalid Section 5 cell state");
    RandomSampling rng(context);
    const double scale=std::cbrt(tau), density=g.rhoM/g.rhoF;
    const double pref0=density*bound0*scale*scale/T;
    const double pref1=density*bound1*tau/(2*T);
    const double pref2=p.includeI2 ? density*bound2*tau*tau/(4*T*T*T) : 0.0;
    const std::array<double,3> u{g.u1M,g.u2M,g.u3M};
    const auto& table=tables();
    for(auto kind:{ParticleKind::Positive,ParticleKind::Negative}) {
        for(const auto& particle:g.list(kind)) {
            const auto& parent=particle.velocity();
            double w[3],r2=0;
            for(int k=0;k<3;++k) {
                w[k]=parent[k]-u[k];
                r2+=w[k]*w[k];
            }
            const double q2=r2/(2*T), limit=std::max(1.0,q2-1);
            const double radial=table.radial0(q2);
            const double B0=pref0*radial;
            // P lies in [0,q2]. The quadratic has its minimum -1/2 at 2.
            const double limit2=p.includeI2 ? std::max(0.5,quadratic(q2)) : 0;
            const double B2=pref2*limit2*radial;
            const double B1=pref1*limit*(q2<1e-14 ? std::sqrt(2/(pi*T)) :
                std::erf(std::sqrt(q2))/std::sqrt(r2));
            const double total=B0+B1+B2;
            if(!(total>=0 && total<std::numeric_limits<int>::max()))
                throw std::overflow_error("Invalid Section 5 parent bound");
            // Stratify by parent. Its expected number of proposals is B0+B1+B2.
            const int proposals=rng.stochasticFloor(total);
            for(int j=0;j<proposals;++j) {
                const double pick=rng.uniform()*total;
                const bool first=pick<B0;
                const bool quadraticTerm=p.includeI2 && pick>=B0+B1;
                // Both F0 and F2 use the M/r^2 proposal.
                const double f=varianceFraction(first || quadraticTerm,q2,rng);
                const double sd=std::sqrt(T*f);
                double d[3],s2=0,dot=0;
                for(int k=0;k<3;++k) {
                    d[k]=-f*w[k]+sd*rng.normal();
                    s2+=d[k]*d[k];
                    dot+=w[k]*d[k];
                }
                if(s2==0) continue;
                const double a=s2*std::sqrt(s2)/tau;
                const double P=std::max(0.0,r2-dot*dot/s2)/(2*T);
                double c=1, accept;
                if(quadraticTerm) {
                    c=quadratic(P);
                    accept=scaledI2(a)/bound2*std::abs(c)/limit2;
                } else {
                    const auto values=scaled(a);
                    c=first ? 1.0 : P-1;
                    accept=first ? values[0]/bound0 :
                        values[1]/bound1*std::abs(c)/limit;
                }
                if(!(accept>=0 && accept<=1+1e-12))
                    throw std::runtime_error("Section 5 rejection envelope violated");
                if(rng.uniform()>=accept) continue;
                const auto sign=c>=0 ? kind :
                    (kind==ParticleKind::Positive ? ParticleKind::Negative : ParticleKind::Positive);
                Particle1D3D child;
                child.setVelocity(std::array<double,3>{parent[0]+d[0],parent[1]+d[1],parent[2]+d[2]});
                out.pushBack(child,sign);
            }
        }
    }
}
} // namespace coulomb
