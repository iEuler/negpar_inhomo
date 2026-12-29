#include "SimulationSteps.h"

#include <ctime>
#include <iostream>

#include "Advection.h"
#include "Collisions.h"
#include "Diagnostics.h"
#include "ElectricField.h"
#include "Grid.h"
#include "Moments.h"
#include "NegativeParticleCollisions.h"
#include "ParticleGroup.h"
#include "ParticleResampling.h"
#include "ProjectionSampling.h"
#include "SimulationConfig.h"
#include "SimulationState.h"

namespace coulomb {
using std::cout;
using std::endl;

/* ======================================================== *\
		Forward one step
\* ======================================================== */

/** One step
  Forward one step in time, with time splitting
*/

void SimulationSteps::advanceHdp(std::vector<NeParticleGroup>& sX) {
	auto& grid = gridRef;
	auto& para = parametersRef;
	auto& state = stateRef;
	// cout << "step start" << endl;

	// Step 1, collision.

	// Step 1.0 update all macro quantities
	MomentOperations{}.updateMacro(sX, grid);

	// Step 1.0 perform negative collisions

	state.t0Collision = clock();

	if (para.collisionType == CollisionType::Coulomb)
		// NegativeParticleCollisions{}.collide(S_x, grid, para);
		NegativeParticleCollisions(grid, para, state.random)
			.collideParallel(sX);
	else if (para.collisionType == CollisionType::BGK)
		NegativeParticleCollisions(grid, para, state.random).collideBgk(sX);
	// Hybrid order is explicit: Coulomb signed/full coupling first, followed
	// by one BGK relaxation of the resulting particle state.
	if (para.collisionType == CollisionType::Coulomb && para.coulombBgkHybrid)
		NegativeParticleCollisions(grid, para, state.random).collideBgk(sX);

	// cout << "step 1" << endl;

	state.t1Collision = clock();

	// step 2, advection

	state.t0Advection = state.t1Collision;

	// Step 2.0 update all macro quantities and electric field
	MomentOperations{}.updateMacro(sX, grid);
	ElectricFieldSolver(grid, para.hdpCouplingMode).update(sX);

	for (int kx = 0; kx < grid.nx; kx++)
		sX[kx].copyMoments();

	// cout << "step 2.0" << endl;

	// Switch 2.1 and 2.2

	// Step 2.1, compute moment change: S_x.drho, dm1, dEnergy
	MomentOperations{}.computeMacroChange(sX, grid, state,
										 para.hdpCouplingMode);
	// cout << "step 2.1" << endl;

	// Step 2.2, advect P N F particles.
	Advection(grid, state, para.hdpCouplingMode).advance(sX);
	// cout << "step 2.2" << endl;

	// Step 2.3, Sample P and N particles from micro-macro projection
	ProjectionSampling{}.sample(sX, grid, state.random, para.projectionMode);
	// cout << "step 2.3" << endl;

	// Step 2.4, update maxwellian part:S_x.rhoM, u1M, tprtM
	MomentOperations{}.updateMaxwellian(sX, grid);
	// cout << "step 2.4" << endl;

	// cout << "d(Np, Nn) = (" << Npcoll - Nplast << ", " << Nncoll - Nnlast
	//      << "), (" << Npadve - Npcoll << ", " << Nnadve - Nncoll << ")" <<
	//      endl;

	state.t1Advection = clock();

	// Step 3, resampling particles when needed
	// ParticleResampling{}.resample(S_x, grid, para, MLsol);

	state.t0Resampling = state.t1Advection;
	if (para.collisionType == CollisionType::Coulomb) {
		ParticleResampling(grid, para, state).resample(sX);
	}
	ParticleResampling(grid, para, state).synchronizeCoarse(sX);
	state.t1Resampling = clock();

	// cout << "Np = " << Diagnostics::particleCount(S_x, grid.nx, 'p')
	//      << "; Nn = " << Diagnostics::particleCount(S_x, grid.nx, 'n')
	//      << "; Nf = " << Diagnostics::particleCount(S_x, grid.nx, 'f') <<
	//      endl;
}

void SimulationSteps::advancePic(std::vector<NeParticleGroup>& sX) {
	auto& grid = gridRef;
	auto& para = parametersRef;
	auto& state = stateRef;
	state.t0Collision = clock();

	if (para.collisionType == CollisionType::Coulomb) {
		for (auto& cell : sX)
			CollisionOperator(para, state.random).collideHomogeneous(
				cell.list(ParticleKind::Full), cell.size(ParticleKind::Full),
				cell.size(ParticleKind::Full) * grid.neffF / grid.dx);
	}
	if (para.collisionType == CollisionType::BGK ||
		(para.collisionType == CollisionType::Coulomb && para.coulombBgkHybrid)) {
		// PIC has no auxiliary M. Relax toward the cell's own full moments.
		for (auto& cell : sX) {
			cell.computeMoments();
			const auto& m = cell.fullMoments;
			if (m.m0 < 2) continue;
			cell.u1M = m.m11/m.m0;
			cell.u2M = m.m12/m.m0;
			cell.u3M = m.m13/m.m0;
			const double variance = m.m2/m.m0 - cell.u1M*cell.u1M -
				cell.u2M*cell.u2M - cell.u3M*cell.u3M;
			if (variance <= 0) continue;
			cell.tprtM = variance/3;
			NegativeParticleCollisions(grid,para,state.random).collideBgkHomogeneous(cell);
		}
	}

	state.t1Collision = clock();

	ElectricFieldSolver(grid).updatePic(sX);

	state.t0Advection = clock();
	Advection(grid, state).advance(sX, ParticleKind::Full);
	state.t1Advection = clock();
	state.t0Resampling = state.t1Advection;
	state.t1Resampling = state.t1Advection;

	cout << "Np = "
		 << Diagnostics(grid).particleCount(sX, grid.nx, ParticleKind::Positive)
		 << "; Nn = "
		 << Diagnostics(grid).particleCount(sX, grid.nx, ParticleKind::Negative)
		 << "; Nf = "
		 << Diagnostics(grid).particleCount(sX, grid.nx, ParticleKind::Full)
		 << endl;
}

} // namespace coulomb
