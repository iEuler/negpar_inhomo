#include "WeightedHdpCoupling.h"

#include <algorithm>
#include <cmath>

#include "Grid.h"
#include "ParticleGroup.h"

namespace coulomb {
namespace {

double signedDensity(const NeParticleGroup& group,
					 const NumericGridClass& grid) {
	return group.rhoM + grid.neff / grid.dx *
							  (group.positiveMoments.m0 -
							   group.negativeMoments.m0);
}

double fullDensity(const NeParticleGroup& group,
				   const NumericGridClass& grid) {
	return grid.neffF / grid.dx * group.fullMoments.m0;
}

double signedMomentumX(const NeParticleGroup& group,
					   const NumericGridClass& grid) {
	return group.rhoM * group.u1M + grid.neff / grid.dx *
										   (group.positiveMoments.m11 -
											group.negativeMoments.m11);
}

double fullMomentumX(const NeParticleGroup& group,
					 const NumericGridClass& grid) {
	return grid.neffF / grid.dx * group.fullMoments.m11;
}

double signedEnergy(const NeParticleGroup& group,
					const NumericGridClass& grid) {
	const double maxwellianEnergy =
		0.5 * group.rhoM *
		(group.u1M * group.u1M + group.u2M * group.u2M +
		 group.u3M * group.u3M + 3.0 * group.tprtM);
	return maxwellianEnergy + 0.5 * grid.neff / grid.dx *
										   (group.positiveMoments.m2 -
											group.negativeMoments.m2);
}

double fullEnergy(const NeParticleGroup& group,
				  const NumericGridClass& grid) {
	return 0.5 * grid.neffF / grid.dx * group.fullMoments.m2;
}

template <typename SignedValue, typename FullValue>
double blend(const NeParticleGroup& group, const NumericGridClass& grid,
			 SignedValue signedValue, FullValue fullValue) {
	const double weight = WeightedHdpCoupling::blendWeight(group, grid);
	return (1.0 - weight) * signedValue(group, grid) +
		   weight * fullValue(group, grid);
}

// Draft (15),(17),(20). The plug-in variance of a weighted sum
// is w^2 times the centered sum of squares, separately for each sign.
template<class Observable, class Signed, class Full>
double flux(const NeParticleGroup& cell, const NumericGridClass& grid,
			Observable phi, Signed signedFlux, Full fullFlux) {
	auto spread = [&](ParticleKind kind) {
		double mean=0, m2=0;
		int n=0;
		for (const auto& particle : cell.list(kind)) {
			const double value = phi(particle.velocity());
			const double delta = value-mean;
			mean += delta/++n;
			m2 += delta*(value-mean);
		}
		return m2;
	};
	const double vd = grid.neff*grid.neff *
		(spread(ParticleKind::Positive)+spread(ParticleKind::Negative));
	const double vs = grid.neffF*grid.neffF * spread(ParticleKind::Full);
	if (!cell.size(ParticleKind::Full)) return signedFlux(cell,grid);
	if (!(vd+vs > 0)) return blend(cell,grid,signedFlux,fullFlux);
	const double w = vd/(vd+vs);
	return (1-w)*signedFlux(cell,grid) + w*fullFlux(cell,grid);
}

double signedDensityFlux(const NeParticleGroup& group,
						 const NumericGridClass& grid) {
	return grid.neff / grid.dx *
		   (group.positiveMoments.m11 - group.negativeMoments.m11);
}

// Draft (22): kinetic Euler already transports M. Blend only residual fluxes.
double fullDensityFlux(const NeParticleGroup& group,
					   const NumericGridClass& grid) {
	return grid.neffF / grid.dx * group.fullMoments.m11 - group.rhoM * group.u1M;
}

double signedMomentumFlux(const NeParticleGroup& group,
						  const NumericGridClass& grid) {
	return grid.neff / grid.dx *
		   (group.positiveMoments.m21 - group.negativeMoments.m21);
}

double fullMomentumFlux(const NeParticleGroup& group,
						const NumericGridClass& grid) {
	return grid.neffF / grid.dx * group.fullMoments.m21 -
		   group.rhoM * (group.u1M * group.u1M + group.tprtM);
}

double signedEnergyFlux(const NeParticleGroup& group,
						const NumericGridClass& grid) {
	return 0.5 * grid.neff / grid.dx *
		   (group.positiveMoments.m31 - group.negativeMoments.m31);
}

double fullEnergyFlux(const NeParticleGroup& group,
					  const NumericGridClass& grid) {
	const double speed2 = group.u1M*group.u1M + group.u2M*group.u2M +
						  group.u3M*group.u3M;
	return 0.5 * (grid.neffF / grid.dx * group.fullMoments.m31 -
				  group.rhoM * group.u1M * (speed2 + 5*group.tprtM));
}

} // namespace

double WeightedHdpCoupling::blendWeight(const NeParticleGroup& group,
										const NumericGridClass& grid) {
	const double signedVariance =
		grid.neff * grid.neff *
		static_cast<double>(group.size(ParticleKind::Positive) +
							group.size(ParticleKind::Negative));
	const double fullVariance =
		grid.neffF * grid.neffF *
		static_cast<double>(group.size(ParticleKind::Full));
	const double denominator = signedVariance + fullVariance;
	if (!(denominator > 0.0) || !std::isfinite(denominator))
		return 0.0;
	return std::clamp(signedVariance / denominator, 0.0, 1.0);
}

double WeightedHdpCoupling::density(const NeParticleGroup& group,
									const NumericGridClass& grid) {
	return blend(group, grid, signedDensity, fullDensity);
}

double WeightedHdpCoupling::momentumX(const NeParticleGroup& group,
									  const NumericGridClass& grid) {
	return blend(group, grid, signedMomentumX, fullMomentumX);
}

double WeightedHdpCoupling::energy(const NeParticleGroup& group,
								   const NumericGridClass& grid) {
	return blend(group, grid, signedEnergy, fullEnergy);
}

double WeightedHdpCoupling::densityFlux(const NeParticleGroup& group,
										const NumericGridClass& grid) {
	return flux(group, grid, [](const auto& v){ return v[0]; },
				signedDensityFlux, fullDensityFlux);
}

double WeightedHdpCoupling::momentumFlux(const NeParticleGroup& group,
										 const NumericGridClass& grid) {
	return flux(group, grid, [](const auto& v){ return v[0]*v[0]; },
				signedMomentumFlux, fullMomentumFlux);
}

double WeightedHdpCoupling::energyFlux(const NeParticleGroup& group,
									   const NumericGridClass& grid) {
	return flux(group, grid, [](const auto& v){ return 0.5*v[0]*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]); },
				signedEnergyFlux, fullEnergyFlux);
}

} // namespace coulomb
