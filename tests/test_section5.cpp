#include <catch2/catch_test_macros.hpp>
#include "Constants.h"
#include "TabulatedSource.h"
#include "NegativeParticleSampling.h"
#include "ParticleGroup.h"
#include "RandomContext.h"
#include "SimulationConfig.h"
#include <algorithm>
#include <cmath>

using namespace coulomb;

TEST_CASE("Section 5 scaled functions agree with direct equation 33", "[section5]") {
    for(double a:{1e-10,2.1e-6,0.00071,0.0411,0.13,1.,3.53,17.,215.,1e4}) {
        constexpr int n=40000;
        const double h=std::min(std::sqrt(50/a),std::pow(50/a,0.2))/n;
        double sum0=0,sum1=0,sum2=0;
        for(int j=0;j<n;++j) {
            double z=h*(j+0.5),x=z*z;
            double w=std::pow(1+x,2.25)*std::exp(-a*x*std::pow(1+x,1.5));
            sum0+=w;sum1+=x*w;sum2+=x*x*w;
        }
        double factor=2*h*std::sqrt(a/pi);
        const auto v=TabulatedSource::scaled(a);
        CAPTURE(a,v[0],v[1]);
        CHECK(std::abs(v[0]-(factor*sum0-1)*std::pow(a,2.0/3))<1e-8);
        CHECK(std::abs(v[1]-a*factor*sum1)<1e-8);
        CHECK(std::abs(TabulatedSource::scaledI2(a)-a*a*factor*sum2)<1e-8);
    }
    bool valid=true;
    for(int j=-50000;j<=50000;++j) {
        const auto v=TabulatedSource::scaled(std::exp(j*0.002));
        const double f2=TabulatedSource::scaledI2(std::exp(j*0.002));
        valid &= f2>=0 && f2<=0.75;
        valid &= v[0]>=0 && v[0]<=0.17 && v[1]>=0 && v[1]<=0.5;
    }
    CHECK(valid);
    CHECK_THROWS_AS(TabulatedSource::scaled(0),std::domain_error);
}

TEST_CASE("Section 5 handles a comoving parent, drift and sign reversal","[section5]") {
    ParaClass p;
    p.tabulatedSource=true;
    p.dt=0.005;
    SECTION("two terms") { p.includeI2=false; }
    SECTION("three terms") { p.includeI2=true; }
    RandomContext rng;
    NegativeParticleSampling sampler;
    NeParticleGroup out[2];
    for(int i=0;i<2;++i) {
        rng.reseed(123);
        NeParticleGroup g;
        g.rhoF=g.rho=g.rhoM=1;
        g.tprtM=0.7;
        g.u1M=1;g.u2M=-2;
        for(int j=0;j<20000;++j)
            g.pushBack(Particle1D3D(std::vector<double>{1,-2,0}),
                i ? ParticleKind::Negative : ParticleKind::Positive);
        sampler.sampleDelta(g,out[i],p,1e-5,rng);
        p.dt=0;
        NeParticleGroup empty;
        sampler.sampleDelta(g,empty,p,1e-5,rng);
        CHECK(empty.size(ParticleKind::Positive)+empty.size(ParticleKind::Negative)==0);
        p.dt=0.005;
    }
    for(auto k:{ParticleKind::Positive,ParticleKind::Negative}) {
        const auto other=k==ParticleKind::Positive ? ParticleKind::Negative : ParticleKind::Positive;
        REQUIRE(out[0].size(k)>0);
        REQUIRE(out[0].size(k)==out[1].size(other));
        bool equal=true;
        for(int i=0;i<out[0].size(k);++i)
            equal &= out[0].list(i,k).velocity()==out[1].list(i,other).velocity();
        CHECK(equal);
    }
}

TEST_CASE("Section 5 stationary source matches an independent radial integral","[section5]") {
    ParaClass p;
    p.tabulatedSource=true;
    p.dt=0.005;
    RandomContext rng;
    rng.reseed(556);
    NeParticleGroup g,out;
    g.rhoF=g.rho=g.rhoM=g.tprtM=1;
    const double tau=2*p.dt*p.coeffBinaryColl;
    double gain=0,loss=0;
    for(int j=0;j<20000;++j) {
        const double h=0.0005,r=(j+0.5)*h,a=r*r*r/tau;
        const auto vals=TabulatedSource::scaled(a);
        const double w=std::sqrt(2/pi)*std::exp(-0.5*r*r)*r*r*h;
        gain+=w*vals[0]/std::pow(a,2.0/3);
        loss+=w*0.5*std::pow(tau,2.0/3)*vals[1]/std::cbrt(a);
    }
    for(int i=0;i<1000;++i)
        g.pushBack(Particle1D3D(std::vector<double>(3)),ParticleKind::Positive);
    for(int j=0;j<300;++j)
        NegativeParticleSampling{}.sampleDelta(g,out,p,0.001,rng);
    CHECK(std::abs(out.size(ParticleKind::Positive)/300000.0-gain)<0.002);
    CHECK(std::abs(out.size(ParticleKind::Negative)/300000.0-loss)<0.002);
}

TEST_CASE("I2 sign and normalization for moving parents of both signs", "[section5][i2]") {
    // Reference integrates the correction independently in radius and cosine.
    // At q^2=2 both signs of P^2/4-P+1/2 occur. At zero only gain occurs.
    ParaClass p;
    p.tabulatedSource=p.includeI2=true;
    p.coeffBinaryColl=1;
    p.dt=0.3;
    const double tau=2*p.dt;
    RandomContext rng;
    rng.reseed(88912);
    for(double R:{0.0,2.0}) {
        double gain=0,loss=0;
        for(int i=0;i<1600;++i) {
            const double dr=10./1600,r=dr*(i+0.5),a=r*r*r/tau;
            const auto f=TabulatedSource::scaled(a);
            const double f2=TabulatedSource::scaledI2(a);
            for(int j=0;j<300;++j) {
                const double dmu=2./300,mu=-1+(j+0.5)*dmu;
                const double P=0.5*R*R*(1-mu*mu);
                const double mass=dr*dmu/std::sqrt(2*pi)*std::exp(-0.5*(r*r+R*R+2*r*R*mu));
                const double terms[]={f[0]*std::pow(tau,2./3), f[1]*r*tau*(P-1)/2,
                                      f2*tau*tau*(P*P/4-P+0.5)/4};
                for(double v:terms) (v>0 ? gain : loss)+=mass*std::abs(v);
            }
        }
        NeParticleGroup g,out;
        g.rhoF=g.rho=g.rhoM=g.tprtM=1;
        for(int i=0;i<1000;++i)
            g.pushBack(Particle1D3D(std::vector<double>{R,0,0}),ParticleKind::Positive);
        for(int i=0;i<400;++i) NegativeParticleSampling{}.sampleDelta(g,out,p,0.001,rng);
        CAPTURE(R,gain,loss);
        CHECK(std::abs(out.size(ParticleKind::Positive)/400000.0-gain)<0.003);
        CHECK(std::abs(out.size(ParticleKind::Negative)/400000.0-loss)<0.003);
    }
}
