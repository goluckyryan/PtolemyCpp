// coulomb_utils.cpp — Coulomb potential between two uniform charge spheres
// (Poling et al., Phys. Rev. C 13, 648 (1976)); port of Fortran SETVSQ/VCSQ12.
//
// setupTwoSphereCoulomb() precomputes the coefficients for one sphere pair and
// stores them in a slot; twoSphereCoulomb() evaluates V(r) for that slot.
// Slots: 1 = incoming channel, 2 = outgoing channel (projectile-target),
// 3 = core-core pair of the transfer form factor.
//
// The arithmetic (operation order included) is kept exactly as in Fortran:
// results must stay bit-identical with the reference binary.

#include "coulomb_utils.h"
#include "Constants.h"
#include <cstdio>
#include <cmath>

namespace {
struct TwoSphereCoulomb {
    double outerRadius = 0;        // larger sphere radius R1 (fm)
    double innerRadius = 0;        // smaller sphere radius R2 (fm)
    double pointStrength = 0;      // Z1 Z2 e^2 (MeV fm): V = pointStrength / r outside
    // Overlap region (R1 - R2 < r < R1 + R2): V = (a + b r + c r^2 + d r^3 + e r^4 + f r^6) / r
    double a = 0, b = 0, c = 0, d = 0, e = 0, f = 0;
    // Smaller sphere inside the larger (r <= R1 - R2): V = insideConstant + insideQuadratic r^2
    double insideConstant = 0, insideQuadratic = 0;
};
TwoSphereCoulomb slots[4];   // [1..3]
}  // namespace

double twoSphereCoulomb(double r, int slot)
{
    const TwoSphereCoulomb& s = slots[slot];
    double v;
    if (r >= s.outerRadius + s.innerRadius) {
        v = s.pointStrength / r;                                   // spheres apart: point charges
    } else if (r <= s.outerRadius - s.innerRadius) {
        v = s.insideConstant + s.insideQuadratic * r * r;          // one sphere inside the other
    } else {
        v = s.a + r*(s.b + r*(s.c + r*(s.d + r*(s.e + r*r*s.f)))); // partial overlap
        v = v / r;
    }
    if (slot <= 2 && !std::isfinite(v))
        std::fprintf(stderr, "twoSphereCoulomb: non-finite V at slot %d r=%.5e R1=%.5e R2=%.5e Z1Z2e2=%.5e V=%.5e\n",
                     slot, r, s.outerRadius, s.innerRadius, s.pointStrength, v);
    return v;
}

void setupTwoSphereCoulomb(double radius1, double radius2, int charge1, int charge2, int slot)
{
    TwoSphereCoulomb& s = slots[slot];
    s.outerRadius = radius1;
    s.innerRadius = radius2;
    s.pointStrength = charge1 * charge2 * (Constants::hbar_c / Constants::fine_structure_inv);
    if (s.outerRadius < s.innerRadius) {
        double swapTemp = s.innerRadius; s.innerRadius = s.outerRadius; s.outerRadius = swapTemp;
    }
    const double R1 = s.outerRadius, R2 = s.innerRadius;
    const double R1sq = R1 * R1;
    const double R2sq = R2 * R2;
    const double R1cube = R1sq * R1;
    if (R2 != 0.0) {
        const double R1p4 = R1cube * R1;
        const double R1p5 = R1p4 * R1;
        const double R1p6 = R1p5 * R1;
        const double R2cube = R2sq * R2;
        const double R2p4 = R2cube * R2;
        const double R2p5 = R2p4 * R2;
        const double R2p6 = R2p5 * R2;
        const double R1cubeR2cube = R1cube * R2cube;
        const double v = s.pointStrength / R1cubeR2cube;
        s.a = (v * (R1p6 - 9*R1p4*R2sq + 16*R1cubeR2cube - 9*R1sq*R2p4 + R2p6)) / 32;
        s.b = -(3*v * (R1p5 - 5*R1cube*R2sq - 5*R1sq*R2cube + R2p5)) / 20;
        s.c = (9*v * (R1p4 - 2*R1sq*R2sq + R2p4)) / 32;
        s.d = -(v * (R1cube + R2cube)) / 4;
        s.e = (3*v * (R1sq + R2sq)) / 32;
        s.f = -v / 160;
    }
    if (R1 == 0.0) return;
    s.insideConstant = 0.3 * (5*R1sq - R2sq) * (s.pointStrength / R1cube);
    s.insideQuadratic = -0.5 * (s.pointStrength / R1cube);
}
