#pragma once
#include <array>
namespace coulomb {
class NeParticleGroup;
class ParaClass;
struct RandomContext;
class TabulatedSource {
  public:
    // Returns a^(2/3) I0(a) and a^(1/3) I1(a), equations (32)-(34).
    static std::array<double,2> scaled(double a);
    // a^(2/3) I2(a) for the optional quadratic correction.
    static double scaledI2(double a);
    static void sample(const NeParticleGroup&, NeParticleGroup&, const ParaClass&, RandomContext&);
};
}
