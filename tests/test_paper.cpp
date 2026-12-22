#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <cmath>
#include "Constants.h"
#include "Collisions.h"
#include "Grid.h"
#include "NegativeParticleSampling.h"
#include "NegativeParticleCollisions.h"
#include "ParticleGroup.h"
#include "RandomContext.h"
#include "SimulationConfig.h"
#include "WeightedHdpCoupling.h"

using namespace coulomb;

TEST_CASE("TA preserves pair invariants at degenerate orientations", "[paper][collisions]") {
    RandomContext rng;
    rng.reseed(42);
    ParaClass p;
    CollisionOperator op(p, rng);
    const std::vector<double> zero(3);
    for (const std::vector<double>& v : std::vector<std::vector<double>>{
             zero, {0,0,1}, {0,0,-2}, {1e-16,0,1}, {0,1,0}, {1,0,0}, {1,2,3}}) {
        const auto q = op.collidePair(v, zero);
        double before = 0, after = 0;
        for (int i=0; i<3; ++i) {
            CHECK(std::abs(q.first[i]+q.second[i]-v[i]) < 1e-13);
            before += v[i]*v[i];
            after += q.first[i]*q.first[i]+q.second[i]*q.second[i];
        }
        CHECK(std::abs(after-before) < 1e-12);
        if (v[2]==1) CHECK(std::hypot(q.first[0], q.first[1]) > 1e-8);
    }
}

TEST_CASE("Paper 1 (4.20) uses cell density, independent of particle mass", "[paper]") {
    NeParticleGroup g;
    g.rhoM=g.tprtM=g.alphaPos=g.rMax=1;
    g.rho=1.5;
    for (int i=0; i<300; ++i) g.pushBack(Particle1D3D{},ParticleKind::Positive);
    RandomContext rng;
    rng.reseed(11);
    const int count=NegativeParticleSampling{}.estimateVirtualCount(g,0.0001,rng);
    CHECK(std::abs(count-300*4*pi/std::pow(2*pi,1.5)/1.5)<1);
}

TEST_CASE("Paper 1 source reproduces radial gain and loss for either sign", "[paper]") {
    ParaClass p;
    p.nPickupNeg=1;
    NegativeParticleSampling sampler;
    RandomContext rng;
    rng.reseed(98);
    for (auto kind : {ParticleKind::Positive, ParticleKind::Negative}) {
        NeParticleGroup g;
        g.rhoM=g.tprtM=g.rho=1;
        const std::vector<double> zero(3);
        for (int i=0;i<100;++i) g.pushBack(Particle1D3D(0,zero,false),kind);
        g.computeMoments();
        sampler.updateBounds(g,p);
        // Deliberately loose negative proposal and tight positive proposal.
        // Integrate the evaluator independently of either Monte Carlo branch.
        g.alphaNeg=0.12;
        g.alphaPos=0.08;
        double gain=0,loss=0;
        for(int j=0;j<8000;++j) {
            double dr=g.rMax/8000, r=(j+0.5)*dr;
            std::vector<double> v{r,0,0};
            double h=sampler.evaluateSource(v,zero,g,p)-sampler.evaluateMaxwellian(v,g);
            (h>0 ? gain : loss) += 4*pi*r*r*dr*std::abs(h);
        }
        NeParticleGroup out;
        for(int i=0;i<2500;++i) sampler.sampleDelta(g,out,p,1e-7,rng);
        const double observedGain=out.size(kind)/250000.0;
        const double observedLoss=out.size(kind==ParticleKind::Positive ?
            ParticleKind::Negative : ParticleKind::Positive)/250000.0;
        CAPTURE(gain,loss,observedGain,observedLoss);
        CHECK(std::abs(observedGain-gain)<0.0025);
        CHECK(std::abs(observedLoss-loss)<0.0025);
    }
}

TEST_CASE("Draft (22) removes Maxwellian stress from a full flux", "[paper]") {
    NeParticleGroup g;
    NumericGridClass grid;
    grid.dx=grid.neff=grid.neffF=1;
    g.rhoM=2; g.tprtM=1;
    for(auto k:{ParticleKind::Positive,ParticleKind::Negative,ParticleKind::Full,ParticleKind::Full})
        g.pushBack(Particle1D3D{},k);
    g.fullMoments.m21=2;
    CHECK(WeightedHdpCoupling::momentumFlux(g,grid)==0);
}

TEST_CASE("Zero collision strength is an identity", "[paper]") {
    ParaClass p;
    p.coeffBinaryColl=0;
    NeParticleGroup g;
    g.rhoM=g.rho=g.tprtM=1;
    NegativeParticleSampling s;
    CHECK(s.evaluateSource({0,0,0},{1,0,0},g,p)==s.evaluateMaxwellian({0,0,0},g));
}


#include "RandomSampling.h"
#include "ProjectionSampling.h"

TEST_CASE("Signed source agrees with independent direct TA increments (draft 6.2)", "[paper]") {
    // Paired comparison by independent batches. Each sign has unit absolute mass.
    const std::vector<double> vp{2,0,0}, vn{0,1,0};
    NeParticleGroup g;
    g.rhoM=g.tprtM=g.rho=1;
    for (int j=0;j<100;++j) {
        g.pushBack(Particle1D3D(0,vp,false),ParticleKind::Positive);
        g.pushBack(Particle1D3D(0,vn,false),ParticleKind::Negative);
    }
    g.computeMoments();
    ParaClass p;
    p.nPickupNeg=1;
    p.dt=0.005;
    NegativeParticleSampling sampler;
    sampler.updateBounds(g,p);
    RandomContext direct,source;
    direct.reseed(15391);
    source.reseed(55291);
    RandomSampling rng(direct);
    CollisionOperator op(p,direct);
    constexpr int batches=50, n=4000;
    double sum[4]{}, squares[4]{};
    for (int batch=0;batch<batches;++batch) {
        double diff[4]{};
        auto add=[&](const std::vector<double>& v, double sign) {
            diff[0]+=sign;
            diff[1]+=sign*v[0];
            diff[2]+=sign*v[1];
            diff[3]+=sign*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
        };
        for (int i=0;i<n;++i) {
            std::vector<double> v{rng.normal(),rng.normal(),rng.normal()};
            // Common initial M draw cancels from the two signed increments.
            add(op.collidePair(v,vp).first,-1);
            add(op.collidePair(v,vn).first,1);
        }
        NeParticleGroup out;
        for (int j=0;j<n/100;++j) sampler.sampleDelta(g,out,p,0.01,source);
        for(auto k:{ParticleKind::Positive,ParticleKind::Negative})
            for(const auto& a:out.list(k)) add(a.velocity(),k==ParticleKind::Positive ? 1 : -1);
        for(int j=0;j<4;++j) {
            sum[j]+=diff[j]/n;
            squares[j]+=diff[j]*diff[j]/(double(n)*n);
        }
    }
    for (int j=0;j<4;++j) {
        const double mean=sum[j]/batches;
        const double se=std::sqrt((squares[j]/batches-mean*mean)/(batches-1));
        CAPTURE(j,mean,se);
        CHECK(std::abs(mean) < 5*se);
    }
}

TEST_CASE("Limited coarse pools are handled before or within the collision loop", "[paper]") {
    NumericGridClass grid(1);
    RandomContext rng;
    ParaClass p;
    p.deltaMMode=DeltaMMode::Disabled;
    NegativeParticleCollisions pipeline(grid,p,rng);
    std::vector<NeParticleGroup> g(1);
    g[0].setXRange(0,1);
    for (auto kind:{ParticleKind::Positive,ParticleKind::Negative})
        g[0].pushBack(Particle1D3D(0,std::vector<double>{1,0,0},false),kind);
    REQUIRE_THROWS_AS(pipeline.collideParallel(g),std::invalid_argument);
    g[0].pushBack(Particle1D3D(0,std::vector<double>{0,0,0},false),ParticleKind::Full);
    REQUIRE_NOTHROW(pipeline.collideParallel(g));
    CHECK(g[0].size(ParticleKind::Full)==1);
}

TEST_CASE("Maxwellian-only projection omits all three residual moments", "[paper]") {
    NumericGridClass grid(1);
    NeParticleGroup g;
    g.setXRange(0,1);
    g.rhoM=g.tprtM=1;
    g.drhoG=g.dm1G=g.dEnergyG=0.5;
    grid.neff=0.001;
    RandomContext rng;
    ProjectionSampling{}.sampleHomogeneous(g,grid,rng,ProjectionMode::MaxwellianOnly);
    CHECK(g.size(ParticleKind::Positive)+g.size(ParticleKind::Negative)==0);
}


TEST_CASE("Interleaving random contexts preserves each stream", "[paper][random]") {
    RandomContext a,b,reference;
    a.reseed(45); b.reseed(46); reference.reseed(45);
    RandomSampling x(a), y(b), z(reference);
    const double first=z.normal(), second=z.normal();
    CHECK(x.normal()==first);
    y.uniform();
    CHECK(x.normal()==second);
    CHECK(first!=second);
}

#include "EffectiveWeightSelector.h"
#include "WeightedFourierCoupling.h"

TEST_CASE("Draft (28) allows a smaller full weight for a large deviation", "[paper]") {
    const auto choice=EffectiveWeightSelector{}.select(
        0.001,0.001,0.0001,0.005,0.0001,0.005,0.205,3.277,0.01,10,
        {{0.5,1.0,1000,1000}});
    CHECK(choice.signedWeight==Catch::Approx(0.005));
    CHECK(1.0/choice.fullWeight==Catch::Approx(1800.0));
    CHECK(1.0/choice.fullWeight >= 1.0/choice.signedWeight);
}

TEST_CASE("Fixed-count Fourier variance vanishes for empty or constant modes", "[paper]") {
    using resampling::WeightedFourierCoupling;
    CHECK(WeightedFourierCoupling::particleVariance({},0.1,0)==0);
    const double dc = 1/(8*pi*pi*pi);
    CHECK(WeightedFourierCoupling::particleVariance({dc,0},0.1,10)<1e-14);
    CHECK(WeightedFourierCoupling::particleVariance({},0.1,10)==Catch::Approx(0.1));
}

TEST_CASE("Weighted flux uses observable-specific variances and subtracts drift", "[paper]") {
    NumericGridClass grid(1);
    grid.dx=grid.neff=grid.neffF=1;
    NeParticleGroup g;
    g.rhoM=2; g.tprtM=1; g.u1M=1;
    for (auto kind:{ParticleKind::Positive,ParticleKind::Negative,ParticleKind::Full})
        for(double u:{-1.0,1.0})
            g.pushBack(Particle1D3D(0,std::vector<double>{kind==ParticleKind::Full?2*u:u,0,0},false),kind);
    g.computeMoments();
    // Signed variance 4, full variance 8. The two signed fluxes cancel.
    CHECK(WeightedHdpCoupling::densityFlux(g,grid)==Catch::Approx(-2.0/3));
    // For heat flux, the two variances are 1 and 32.
    CHECK(WeightedHdpCoupling::energyFlux(g,grid)==Catch::Approx(-6.0/33));
}
