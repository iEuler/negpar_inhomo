#include "EffectiveWeightSelector.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace coulomb {
EffectiveWeightSelection EffectiveWeightSelector::select(
	double currentSignedWeight, double currentFullWeight, double signedWeightMin,
	double signedWeightMax, double fullWeightMin, double fullWeightMax,
	double cpuCostConstant, double cpuCostCollisionCoefficient, double dt,
	double collisionCoefficient, const std::vector<EffectiveWeightCell>& cells) const {
	// Draft (27)-(28), in x=1/w_d, y=1/w_s. Keep the legacy config
	// name, but solve the bounded linear program without curve fitting.
	const EffectiveWeightSelection old{currentSignedWeight,currentFullWeight};
	if (!(currentSignedWeight>0 && currentFullWeight>0 &&
		  signedWeightMin>0 && signedWeightMax>=signedWeightMin &&
		  fullWeightMin>0 && fullWeightMax>=fullWeightMin)) return old;
	const double x0=1/currentSignedWeight, y0=1/currentFullWeight;
	double massD=0, massS=0, ratio=0, lo=1, hi=0;
	for (const auto& cell : cells) {
		const double d = currentSignedWeight * cell.signedParticleCount;
		const double f = currentFullWeight * cell.fullParticleCount;
		massS += f;
		if (d<=0) continue;
		if (!(cell.macroMass>0 && f>0 && cell.omega>=0 && cell.omega<=1))
			return old;
		massD += d;
		ratio=std::max(ratio,d/cell.macroMass);
		lo=std::min(lo,cell.omega);
		hi=std::max(hi,cell.omega);
	}
	if (massD<=0) return old;

	// Every accuracy line passes through the old point. Only the two
	// extreme slopes can be active. Avoid division by omega or 1-omega.
	struct Plane { double a,b,c; }; // a*x+b*y >= c
	const Plane constraints[]{
		{1,0,1/signedWeightMax},{-1,0,-1/signedWeightMin},
		{0,1,1/fullWeightMax},{0,-1,-1/fullWeightMin},{-ratio,1,0},
		{(1-lo)/x0,lo/y0,1},{(1-hi)/x0,hi/y0,1}};
	const double costD = massD*(1+cpuCostConstant+
								cpuCostCollisionCoefficient*dt*collisionCoefficient);
	double best=std::numeric_limits<double>::infinity();
	auto answer=old;
	for (const auto& p:constraints) for (const auto& q:constraints) {
		const double det=p.a*q.b-q.a*p.b;
		if (det==0) continue;
		const double x=(p.c*q.b-q.c*p.b)/det;
		const double y=(p.a*q.c-q.a*p.c)/det;
		if (!(x>0 && y>0 && std::isfinite(x) && std::isfinite(y))) continue;
		bool feasible=true;
		for (const auto& h:constraints)
			if (h.a*x+h.b*y < h.c-1e-11*std::max(1.0,std::abs(h.c)))
				feasible=false;
		const double cost=costD*x+0.5*massS*y;
		if (feasible && cost<best) {
			best=cost;
			answer={std::clamp(1/x,signedWeightMin,signedWeightMax),
					std::clamp(1/y,fullWeightMin,fullWeightMax)};
		}
	}
	return answer;
}

} // namespace coulomb
