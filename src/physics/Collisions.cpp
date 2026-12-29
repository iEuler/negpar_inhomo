#include "Collisions.h"

#include <cmath>
#include <stdexcept>

#include "Constants.h"
#include "Particle.h"
#include "RandomSampling.h"
#include "SimulationConfig.h"

namespace coulomb {

std::pair<std::vector<double>, std::vector<double>>
CollisionOperator::collidePair(const std::vector<double>& velocity1,
							   const std::vector<double>& velocity2, double backgroundDensity) {
	if (velocity1.size() != 3 || velocity2.size() != 3 ||
		!std::isfinite(backgroundDensity) || backgroundDensity < 0.0)
		throw std::invalid_argument("Invalid collision velocities or background density");
	const auto& parameters = parametersRef;
	auto& random = randomContext;
	std::vector<double> velocity1After(3), velocity2After(3);

	if (parameters.methodBinaryColl == BinaryCollisionMethod::TA) {
		std::vector<double> relativeVelocity(3), velocityChange(3);
		for (int component = 0; component < 3; ++component)
			relativeVelocity[component] =
				velocity1[component] - velocity2[component];

		const double transverse = std::hypot(relativeVelocity[0], relativeVelocity[1]);
		const double speed = std::hypot(transverse, relativeVelocity[2]);
		const double strength = backgroundDensity * parameters.coeffBinaryColl * parameters.dt;
		if (speed == 0.0 || strength == 0.0)
			return {velocity1, velocity2};

		// TA: tan(theta/2) has variance A dt / |u|^3. Evaluate the
		// double-angle formula with a reciprocal for large deflections.
		const double delta = RandomSampling(random).normal() *
							 std::sqrt(strength) / speed / std::sqrt(speed);
		const double phi = 2.0 * pi * RandomSampling(random).uniform();
		const bool large = std::abs(delta) > 1.0;
		const double t = large ? 1.0 / delta : delta;
		const double sine = 2.0 * t / (1.0 + t*t);
		const double oneMinusCos = 2.0 * (large ? 1.0 : t*t) / (1.0 + t*t);

		// The axial case admits any azimuthal origin. Keep the two
		// perpendicular basis vectors at length |u| even at the poles.
		const double x = transverse == 0 ? 1.0 : relativeVelocity[0] / transverse;
		const double y = transverse == 0 ? 0.0 : relativeVelocity[1] / transverse;
		const double a = sine * std::cos(phi);
		const double b = sine * std::sin(phi);
		velocityChange[0] = x * relativeVelocity[2] * a - y * speed * b -
							relativeVelocity[0] * oneMinusCos;
		velocityChange[1] = y * relativeVelocity[2] * a + x * speed * b -
							relativeVelocity[1] * oneMinusCos;
		velocityChange[2] = -transverse * a - relativeVelocity[2] * oneMinusCos;

		for (int component = 0; component < 3; ++component) {
			velocity1After[component] =
				velocity1[component] + 0.5 * velocityChange[component];
			velocity2After[component] =
				velocity2[component] - 0.5 * velocityChange[component];
		}
	}

	return {std::move(velocity1After), std::move(velocity2After)};
}

void CollisionOperator::collideHomogeneous(std::vector<Particle1D3D>& particles,
										   int particleCount, double backgroundDensity) {
	auto& random = randomContext;
	const auto permutation =
		RandomSampling(random).permutation(particleCount, particleCount);
	for (int pair = 0; pair < particleCount / 2; ++pair) {
		const int first = permutation[2 * pair] - 1;
		const int second = permutation[2 * pair + 1] - 1;
		const auto velocities = collidePair(particles[first].velocity(),
											particles[second].velocity(), backgroundDensity);
		particles[first].setVelocity(velocities.first);
		particles[second].setVelocity(velocities.second);
	}
}

} // namespace coulomb
