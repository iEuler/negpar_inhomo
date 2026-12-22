#include "NegativeParticleSampling.h"
#include "TabulatedSource.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "Constants.h"
#include "Grid.h"
#include "Numerics.h"
#include "ParticleGroup.h"
#include "RandomSampling.h"
#include "SimulationConfig.h"

namespace coulomb {
using std::abs;
using std::cos;
using std::exp;
using std::log;
using std::max;
using std::min;
using std::pow;
using std::sin;
using std::sqrt;
using std::vector;

/* ======================================================================== *\
		Sample from the source term: the change in Maxwellian due to collisions
		with P and N particles
\* ======================================================================== */

/**
  Evaluate M(v)
  evaluate M(v0) where the moments of Maxwellian is given in moment
*/

double
NegativeParticleSampling::evaluateMaxwellian(const std::vector<double>& v0,
											 const NeParticleGroup& sX) {
	double rho = sX.rhoM;
	double u1 = sX.u1M;
	double u2 = sX.u2M;
	double u3 = sX.u3M;
	double tprt = sX.tprtM;

	double usq = (v0[0] - u1) * (v0[0] - u1) + (v0[1] - u2) * (v0[1] - u2) +
				 (v0[2] - u3) * (v0[2] - u3);
	return rho / pow(sqrt(2.0 * pi * tprt), 3) * exp(-usq / 2.0 / tprt);
}

// ========================================================================

/**
  Evaluate h(v;v1)
  evaluate h(v0;v1) = h(v0), with a source particle at v1
  mode = 0, calculate
  mode = 1, calculate c0
  mode = 2, calculate c1
  mode = 3, calculate c2
*/

double NegativeParticleSampling::evaluateSource(const std::vector<double>& v0,
												const std::vector<double>& v1,
												const NeParticleGroup& sX,
												const ParaClass& para,
												int mode) {
	// double rho = S_x.rhoM;
	double u1 = sX.u1M;
	double u2 = sX.u2M;
	double u3 = sX.u3M;
	double tprt = sX.tprtM;

	if (para.coeffBinaryColl == 0 || para.dt == 0)
		return mode == 0 ? evaluateMaxwellian(v0, sX) : 0.0;
	double h = 0;

	if (para.methodBinaryColl == BinaryCollisionMethod::TA) {
		double u[3], sqrtU = 0;
		for (int k = 0; k < 3; k++) {
			u[k] = v0[k] - v1[k];
			sqrtU += u[k] * u[k];
		}

		// The integrable singularity is a null set for both continuous
		// proposals. Use zero increment at exactly coincident velocities.
		if (sqrtU == 0.0)
			return mode == 0 ? evaluateMaxwellian(v0, sX) : 0.0;
		sqrtU = sqrt(sqrtU);
		double sigma2Delta = para.coeffBinaryColl * para.dt / pow(sqrtU, 3);

		double r = 0.5 / sigma2Delta;
		double logr = log(r);
		double maxdelta;
		if (r > 1.0) {
			maxdelta = exp(-0.0026 * logr * logr - 0.4150 * logr + 0.9154);
		} else {
			maxdelta = exp(-0.0006 * logr * logr - 0.2242 * logr + 0.4711);
		}

		double v0Perp[3], v0PerpSq = 0, v0PerpDotU = 0;
		v0Perp[0] = v0[0] - u1;
		v0Perp[1] = v0[1] - u2;
		v0Perp[2] = v0[2] - u3;
		for (int k = 0; k < 3; k++)
			v0PerpDotU += v0Perp[k] * u[k];
		for (int k = 0; k < 3; k++)
			v0Perp[k] -= v0PerpDotU * u[k] / (sqrtU * sqrtU);
		for (int k = 0; k < 3; k++)
			v0PerpSq += v0Perp[k] * v0Perp[k];

		double vperp2 = v0PerpSq / (2.0 * tprt);

		int ndelta = 16;
		vector<double> deltaAll(ndelta);
		for (int j = 0; j < ndelta; j++)
			deltaAll[j] = ((double)j) / ndelta * maxdelta;

		vector<double> coeffSum(ndelta);
		for (int j = 0; j < ndelta; j++) {
			double zeta2p11p5 = pow(sqrt(1.0 + deltaAll[j] * deltaAll[j]), 3);
			coeffSum[j] = sqrt(r / pi) * pow(sqrt(zeta2p11p5), 3) *
						  exp(-r * deltaAll[j] * deltaAll[j] * zeta2p11p5);
		}

		double dxDelta = deltaAll[1] - deltaAll[0];

		coeffSum[0] = coeffSum[0] / 2.0;
		coeffSum[ndelta - 1] = coeffSum[ndelta - 1] / 2.0;

		vector<double> eps2(ndelta);
		for (int j = 0; j < ndelta; j++)
			eps2[j] = sqrtU * sqrtU * deltaAll[j] * deltaAll[j] / 2.0 / tprt;

		double m = NegativeParticleSampling{}.evaluateMaxwellian(v0, sX);
		double hM = 0;

		for (int j = 0; j < ndelta; j++)
			hM += exp(-eps2[j]) *
				  (1.0 + (eps2[j] * vperp2) +
				   .25 * (eps2[j] * vperp2 * eps2[j] * vperp2)) *
				  coeffSum[j];

		hM = hM * dxDelta * 2.0;

		h = m * hM;

		double hh = 0;
		if (mode == 1) { // this h gives c0
			for (int j = 0; j < ndelta; j++)
				hh += exp(-eps2[j]) * coeffSum[j];
			h = sqrtU * sqrtU * (hh * dxDelta * 2.0 - 1.0);
		} else if (mode == 2) { // this h gives c1
			for (int j = 0; j < ndelta; j++)
				hh += exp(-eps2[j]) * eps2[j] * coeffSum[j];
			h = sqrtU * sqrtU * hh * dxDelta * 2.0;
		} else if (mode == 3) { // this h gives c2
			for (int j = 0; j < ndelta; j++)
				hh += exp(-eps2[j]) * eps2[j] * eps2[j] * coeffSum[j];
			h = sqrtU * sqrtU * hh * dxDelta * 2.0;
		}

	} else {
		h = 1.0;
	}

	return h;
}

// Proposal scales for the negative and positive parts in (4.12).
// The finite search is an efficiency estimate, not a certified bound.
void NegativeParticleSampling::updateBounds(NeParticleGroup& sX,
											const ParaClass& para) {
	sX.rMax = 6.0 * sqrt(2 * sX.tprtM);
	sX.alphaNeg = sX.alphaPos = 0;
	if (para.coeffBinaryColl == 0 || para.dt == 0)
		return;

	// Search in the rest frame. A transverse drift must not affect
	// the estimates. Use a unit-density Maxwellian to avoid 0/0.
	NeParticleGroup rest;
	rest.rhoM = 1;
	rest.tprtM = sX.tprtM;
	const vector<double> origin(3);
	double c0 = 0, c1 = 0, c2 = 0;
	for (int j = -20; j <= 100; ++j) {
		const double r = j <= 0 ? std::ldexp(0.1, j) * sqrt(rest.tprtM)
								: 0.01 * j * sX.rMax;
		const vector<double> v{r,0,0};
		const double ratio = evaluateSource(v, origin, rest, para) /
							 evaluateMaxwellian(v, rest);
		sX.alphaNeg = max(sX.alphaNeg, 1.0 - ratio);
		c0 = max(c0, evaluateSource(v, origin, rest, para, 1));
		c1 = max(c1, evaluateSource(v, origin, rest, para, 2));
		c2 = max(c2, evaluateSource(v, origin, rest, para, 3));
	}
	sX.alphaNeg = max(sX.alphaNeg, 1e-12);
	sX.alphaPos = max(c0 + 9*c1 + 81*c2, 1e-12 * rest.tprtM);
}

void NegativeParticleSampling::updateBounds(std::vector<NeParticleGroup>& groups,
											const NumericGridClass& grid,
											const ParaClass& para) {
	// Reuse a proposal scale across cells. Excess ratios produce multiple
	// offspring below, so accuracy does not depend on the search grid.
	if (groups.empty()) return;
	auto& cold = *std::min_element(groups.begin(), groups.end(),
		[](const auto& a, const auto& b){ return a.tprtM < b.tprtM; });
	updateBounds(cold, para);
	for (int i=0; i<grid.nx; ++i) {
		groups[i].alphaNeg = cold.alphaNeg;
		groups[i].alphaPos = cold.alphaPos;
		groups[i].rMax = 6.0 * sqrt(2 * groups[i].tprtM);
	}
}

namespace {
// Bernoulli rejection for ratios <= 1. Stochastic multiplicity for
// underestimated envelopes preserves the mean instead of clipping it.
int copies(double mean, RandomContext& random) {
	if (!(mean >= 0) || mean > std::numeric_limits<int>::max())
		throw std::overflow_error("Invalid collision-source multiplicity");
	return RandomSampling(random).stochasticFloor(mean);
}

void emit(NeParticleGroup& output, const vector<double>& v, ParticleKind kind,
		  double ratio, RandomContext& random) {
	const int n = copies(ratio, random);
	for (int i=0; i<n; ++i)
		output.pushBack(Particle1D3D(0, v, false), kind);
}
} // namespace

int NegativeParticleSampling::estimateVirtualCount(const NeParticleGroup& g,
												   double /*neff*/,
												   RandomContext& random) {
	const int count = g.size(ParticleKind::Positive) + g.size(ParticleKind::Negative);
	if (!count || g.alphaPos == 0 || g.rhoM == 0) return 0;
	// (4.20): particle weight cancels. g.rho already includes 1/dx.
	return copies(4*pi*g.rMax*g.alphaPos*g.rhoM * count /
				  (pow(2*pi*g.tprtM, 1.5)*g.rho), random);
}

void NegativeParticleSampling::sampleDelta(NeParticleGroup& g, NeParticleGroup& out,
										   const ParaClass& p, double neff,
										   RandomContext& random) {
	const auto positive = ParticleKind::Positive;
	const auto negative = ParticleKind::Negative;
	const int np = g.size(positive), nn = g.size(negative);
	if (np+nn == 0 || g.rhoM == 0 || p.dt == 0 || p.coeffBinaryColl == 0)
		return;
	if (p.tabulatedSource) return TabulatedSource::sample(g,out,p,random);
	if (g.alphaPos == 0 && g.alphaNeg == 0 && g.rMax == 0 && g.tprtM > 0)
		updateBounds(g,p);
	if (!(g.rho > 0 && g.tprtM > 0 && g.alphaPos > 0 &&
		  g.alphaNeg > 0 && g.rMax > 0 && p.nPickupNeg > 0))
		throw std::invalid_argument("Invalid collision-source state or proposal scales");

	RandomSampling rng(random);
	const double thermal = sqrt(g.tprtM);
	const double peak = g.rhoM / pow(2*pi*g.tprtM, 1.5);
	// (4.12), (4.17)-(4.18): the signed difference of two one-sided
	// losses is bounded by max(np,nn) times the individual bound.
	const double scale = max(np,nn) * g.alphaNeg;
	const int losses = copies(scale*g.rhoM/g.rho, random);
	for (int j=0; j<losses; ++j) {
		const vector<double> v{g.u1M+thermal*rng.normal(),
							   g.u2M+thermal*rng.normal(), g.u3M+thermal*rng.normal()};
		const double m = evaluateMaxwellian(v,g);
		if (m == 0) continue;
		auto loss = [&](ParticleKind kind, int count) {
			if (!count) return 0.0;
			const int n = min(count,p.nPickupNeg);
			double sum = 0;
			for (int index : rng.permutation(count,n)) {
				const auto& parent = g.list(index-1,kind).velocity();
				sum += max(0.0, m-evaluateSource(v,parent,g,p));
			}
			return sum*count/n;
		};
		const double lp = loss(positive,np);
		const double ln = loss(negative,nn);
		const double signedLoss = ln-lp;
		emit(out,v,signedLoss>0 ? positive : negative,abs(signedLoss)/(scale*m),random);
	}

	// (4.19)-(4.21): choose uniformly among all signed parents,
	// propose a uniform radius and solid angle, keep the parent sign.
	const int gains = estimateVirtualCount(g,neff,random);
	for (int j=0; j<gains; ++j) {
		const int index = static_cast<int>((np+nn)*rng.uniform());
		const auto kind = index<np ? positive : negative;
		const auto& parent = g.list(index<np ? index : index-np,kind).velocity();
		const double r = g.rMax*rng.uniform();
		const double z = 2*rng.uniform()-1;
		const double xy = r*sqrt(1-z*z);
		const double phi = 2*pi*rng.uniform();
		const vector<double> v{parent[0]+xy*cos(phi),parent[1]+xy*sin(phi),parent[2]+r*z};
		const double m = evaluateMaxwellian(v,g);
		if (rng.uniform() >= m/peak) continue;
		const double gain = max(0.0,evaluateSource(v,parent,g,p)-m);
		if (gain > 0)
			emit(out,v,kind,r*r*gain/(g.alphaPos*m),random);
	}
}

} // namespace coulomb
