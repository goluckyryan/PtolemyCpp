#pragma once
// coulomb_utils.h — Coulomb potential between two uniform charge spheres.
// Slots: 1 = incoming, 2 = outgoing (projectile-target), 3 = core-core (form factor).

// Precompute the potential for spheres of the given radii (fm) and charges.
void setupTwoSphereCoulomb(double radius1, double radius2, int charge1, int charge2, int slot);
// Coulomb potential (MeV) at separation r (fm) for a slot set up above.
double twoSphereCoulomb(double r, int slot);
