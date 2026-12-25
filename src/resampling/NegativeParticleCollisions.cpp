#include "NegativeParticleCollisions.h"

#include <array>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <omp.h>
#include <stdexcept>
#include <exception>

#include "Collisions.h"
#include "Grid.h"
#include "NegativeParticleSampling.h"
#include "ParticleGroup.h"
#include "ParticleGroupOperations.h"
#include "RandomSampling.h"
#include "SimulationConfig.h"

namespace coulomb {

void NegativeParticleCollisions::collideWithFull(NeParticleGroup& groups) {
	const auto& parameters = parametersRef;
	auto& random = randomContext;
	const int fullCount = groups.size(ParticleKind::Full);
	const int positiveCount = groups.size(ParticleKind::Positive);
	const int negativeCount = groups.size(ParticleKind::Negative);
	auto& positive = groups.list(ParticleKind::Positive);
	auto& negative = groups.list(ParticleKind::Negative);
	auto& full = groups.list(ParticleKind::Full);
	CollisionOperator collision(parameters, random);
	const double density = fullCount * gridRef.neffF / gridRef.dx;
	if (parameters.collisionCoupling == CollisionCoupling::Linearized) {
		const double sqrtTemperature = std::sqrt(groups.tprtM);
		std::array<double, 3> maxwellianVelocity{};
		auto sampleMaxwellianVelocity = [&]() {
			maxwellianVelocity[0] =
				groups.u1M + sqrtTemperature * RandomSampling(random).normal();
			maxwellianVelocity[1] =
				groups.u2M + sqrtTemperature * RandomSampling(random).normal();
			maxwellianVelocity[2] =
				groups.u3M + sqrtTemperature * RandomSampling(random).normal();
			return std::vector<double>(maxwellianVelocity.begin(),
									   maxwellianVelocity.end());
		};
		for (auto& particle : positive) {
			const auto velocities =
				collision.collidePair(particle.velocity(), sampleMaxwellianVelocity(), groups.rhoM);
			particle.setVelocity(velocities.first);
		}
		for (auto& particle : negative) {
			const auto velocities =
				collision.collidePair(particle.velocity(), sampleMaxwellianVelocity(), groups.rhoM);
			particle.setVelocity(velocities.first);
		}
		return;
	}

	// Keep distinct partners when possible. A fresh random permutation
	// per batch preserves the empirical partner law in undersupplied cells.
	if (positiveCount + negativeCount > 0 && fullCount == 0)
		throw std::invalid_argument("Standard Coulomb coupling requires a nonempty coarse pool");
	std::vector<int> permutation;
	const int required = positiveCount + negativeCount;
	while (static_cast<int>(permutation.size()) < required) {
		const int left = required - static_cast<int>(permutation.size());
		const auto batch = RandomSampling(random).permutation(fullCount, std::min(fullCount,left));
		permutation.insert(permutation.end(), batch.begin(), batch.end());
	}
	for (int index = 0; index < positiveCount; ++index) {
		const int fullIndex = permutation[index] - 1;
		const auto velocities =
			collision.collidePair(positive[index].velocity(), full[fullIndex].velocity(), density);
		positive[index].setVelocity(velocities.first);
	}
	for (int index = 0; index < negativeCount; ++index) {
		const int fullIndex = permutation[index + positiveCount] - 1;
		const auto velocities =
			collision.collidePair(negative[index].velocity(), full[fullIndex].velocity(), density);
		negative[index].setVelocity(velocities.first);
	}
}

void NegativeParticleCollisions::collideHomogeneous(NeParticleGroup& sX) {
	const auto& para = parametersRef;
	const double neff = gridRef.neff;
	auto& random = randomContext;
	NeParticleGroup sXNew;
	const double density = sX.size(ParticleKind::Full) * gridRef.neffF / gridRef.dx;
	const double sourceDensity = para.collisionCoupling == CollisionCoupling::Linearized ? sX.rhoM : density;
	sX.rhoF = sourceDensity;
	ParaClass sourceParameters = para;
	sourceParameters.coeffBinaryColl *= sourceDensity;

	if (para.deltaMMode == DeltaMMode::Enabled && sourceDensity > 0.0 &&
		sourceParameters.coeffBinaryColl > 0.0 &&
		(sX.size(ParticleKind::Positive) + sX.size(ParticleKind::Negative)) > 0)
		NegativeParticleSampling{}.sampleDelta(sX, sXNew, sourceParameters, neff, random);
	ParticleGroupOperations{}.assignPositions(sXNew, sX.getXMin(), sX.getXMax(),
											  random);
	collideWithFull(sX);
	ParticleGroupOperations{}.mergeSigned(sX, sXNew);

	auto& sf = sX.list(ParticleKind::Full);
	CollisionOperator(para, random)
		.collideHomogeneous(sf, sX.size(ParticleKind::Full), density);
}

void NegativeParticleCollisions::collide(std::vector<NeParticleGroup>& sX) {
	const auto& grid = gridRef;
	const auto& para = parametersRef;
	if (para.coeffBinaryColl == 0 || para.dt == 0) return;
	if (para.collisionCoupling == CollisionCoupling::Standard)
		for (const auto& cell : sX)
			if (cell.size(ParticleKind::Full) == 0 &&
				(cell.size(ParticleKind::Positive) || cell.size(ParticleKind::Negative)))
				throw std::invalid_argument("Standard Coulomb coupling requires a nonempty coarse pool");
	if (para.deltaMMode == DeltaMMode::Enabled && !para.tabulatedSource)
		NegativeParticleSampling{}.updateBounds(sX, grid, para);
	for (int kx = 0; kx < grid.nx; kx++)
		collideHomogeneous(sX[kx]);
}

void NegativeParticleCollisions::collideParallel(
	std::vector<NeParticleGroup>& sX) {
	const auto& grid = gridRef;
	const auto& para = parametersRef;
	if (para.coeffBinaryColl == 0 || para.dt == 0) return;
	if (para.collisionCoupling == CollisionCoupling::Standard)
		for (const auto& cell : sX)
			if (cell.size(ParticleKind::Full) == 0 &&
				(cell.size(ParticleKind::Positive) || cell.size(ParticleKind::Negative)))
				throw std::invalid_argument("Standard Coulomb coupling requires a nonempty coarse pool");
	if (para.deltaMMode == DeltaMMode::Enabled && !para.tabulatedSource)
		NegativeParticleSampling{}.updateBounds(sX, grid, para);
	std::exception_ptr failure;
#pragma omp parallel for if (para.flagUseOpenMp)
	for (int kx = 0; kx < grid.nx; kx++) {
		try {
			collideHomogeneous(sX[kx]);
		} catch (...) {
#pragma omp critical(negpar_collision_failure)
			{
				if (!failure) failure = std::current_exception();
			}
		}
	}
	if (failure) std::rethrow_exception(failure);
}

void NegativeParticleCollisions::collideBgkHomogeneous(
	NeParticleGroup& groups) {
	auto& parameters = parametersRef;
	auto& random = randomContext;
	const int positiveCount = groups.size(ParticleKind::Positive);
	const int negativeCount = groups.size(ParticleKind::Negative);
	const int fullCount = groups.size(ParticleKind::Full);
	const double collisionScale =
		parameters.bgkStrength > 0.0 ? parameters.bgkStrength : 1.0;
	const double changeRate = std::clamp(
		parameters.dt * parameters.coeffBinaryColl * collisionScale, 0.0, 1.0);
	const int positiveRemove = RandomSampling(random).stochasticFloor(
		positiveCount * changeRate);
	const int negativeRemove = RandomSampling(random).stochasticFloor(
		negativeCount * changeRate);

	for (int index = 0; index < positiveRemove; ++index) {
		const int removeIndex =
			static_cast<int>(RandomSampling(random).uniform() *
							 groups.size(ParticleKind::Positive));
		groups.erase(removeIndex, ParticleKind::Positive);
	}
	for (int index = 0; index < negativeRemove; ++index) {
		const int removeIndex =
			static_cast<int>(RandomSampling(random).uniform() *
							 groups.size(ParticleKind::Negative));
		groups.erase(removeIndex, ParticleKind::Negative);
	}

	const double sqrtTemperature = std::sqrt(groups.tprtM);
	std::array<double, 3> velocity{};
	auto& full = groups.list(ParticleKind::Full);
	for (int index = 0; index < fullCount; ++index) {
		if (RandomSampling(random).uniform() < changeRate) {
			velocity[0] =
				groups.u1M + sqrtTemperature * RandomSampling(random).normal();
			velocity[1] =
				groups.u2M + sqrtTemperature * RandomSampling(random).normal();
			velocity[2] =
				groups.u3M + sqrtTemperature * RandomSampling(random).normal();
			full[index].setVelocity(velocity);
		}
	}
}

void NegativeParticleCollisions::collideBgk(
	std::vector<NeParticleGroup>& groups) {
	const auto& grid = gridRef;
	for (int cell = 0; cell < grid.nx; ++cell)
		collideBgkHomogeneous(groups[cell]);
}

} // namespace coulomb
