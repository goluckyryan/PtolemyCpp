#pragma once

#include "ptolemy_types.h"   // logical1

// ============================================================================
// ============================================================================

// Slots of InternalState::wasSet. A slot is set when setChannel() or
// setupOpticalPotential() fills a parameter in by default (from another
// parameter or a computed value); clearChannel() then undefines that
// parameter again so the next channel computes its own.
namespace WasSet {
enum : int {
    ImagRadius               = 1,   // rI0/rI taken from the real radius
    ImagDiffuseness          = 2,   // aI taken from A
    SpinOrbitRadius          = 3,   // rSo taken from the real radius
    SpinOrbitDiffuseness     = 4,   // aSo taken from A
    ImagSpinOrbitRadius      = 5,   // rSoi taken from rSo
    ImagSpinOrbitDiffuseness = 6,   // aSoi taken from aSo
    SurfaceRadius            = 7,   // rSi taken from rI
    SurfaceDiffuseness       = 8,   // aSi taken from aI
    CoulombRadius            = 9,   // rC defaulted (placeholder 1 fm or folded RCP + RCT)
    ChargeRadiusProj         = 10,  // chargeRadiusProj from equivalentChargeRadius()
    ChargeRadiusTarget       = 11,  // chargeRadiusTarget from equivalentChargeRadius()
    JProj                    = 12,  // jProj set by setChannel
    JTotal                   = 13,  // J set by setChannel
    L                        = 14,  // L set by setChannel
    Asymptopia               = 15,  // asymptopia set by setChannel
    ELab                     = 16,  // eLab derived by setChannel (elastic)
    Parity                   = 29,  // parity set by setChannel
};
}

struct InternalState {
    double   undefValue;          // sentinel: undefined floating-point value (set to a recognizable pattern)
    double   notDefSentinel;         // integer sentinel stored as double bits: 0xF0F0F0F0 = NOTDEF_INT (-252645136)
    int      boundChannel;         // index of current bound-state channel (0-based)
    int      waveChannel;         // index of current wave-function channel (0-based)
    double   eBnds[3];       // 1-based: energy bounds for search [1]=lower, [2]=upper (keV)
    int      iDone;          // 1=current sub-calculation is complete
    int      stripPickup;         // number of nucleons being transferred (stripping sign: +1=stripping, -1=pickup)
    int      lInMax;         // L_max for incoming channel (most L-values)
    int      iExcit;         // 1=excitation reaction (inelastic), 0=transfer
    double   r0Mass;         // R0 * A^(1/3) — radius parameter times mass^1/3 (fm)
    logical1 wasSet[30];     // 1-based, indexed by WasSet::*: true if setChannel/setupOpticalPotential
                             // filled that parameter in from another value; clearChannel() undefines it again.
    double   ratMass;         // mass ratio for reduced-mass calculation: ma*mA/(ma+mA)
    int      lSpecs[5];      // 1-based: L values of spectroscopic factors (projectile bound states)
    int      nodesP[5];      // 1-based: node counts for projectile bound-state solutions
    int      lSpcPt2;        // L value for target bound state
    int      nodePt2;        // node count for target bound-state solution
};

// Integer notDefSentinel value: the Fortran stores 0xF0F0F0F0 as an int bit pattern in notDefSentinel
// (int)internalState.notDefSentinel gives WRONG result (casts tiny double to 0)
// Use this constant for integer comparisons instead
constexpr int NOTDEF_INT = static_cast<int>(0xF0F0F0F0u); // = -252645136
