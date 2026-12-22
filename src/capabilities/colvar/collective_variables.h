/*
 * <Collective variables for the native CV metadynamics of SimpleMD (cvmtd).>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026): AI-generated, machine-tested only; human production testing pending.
 *
 * A collective variable (CV) is a smooth function s(R) of the nuclear coordinates that separates the
 * states of interest (e.g. the P and M enantiomers of a helicene). Metadynamics biases s, so the code
 * needs s(R) and its analytic gradient ds/dR. Every CV here is a linear combination of primitive terms,
 *
 *     s(R) = sum_i c_i f_i(R),   f_i = distance |R_a - R_b| [Angstrom]  or  dihedral phi(a,b,c,d) [rad],
 *
 * so a plain distance or dihedral is the special case of one term with c = 1. This is PLUMED's
 * DISTANCE, TORSION and COMBINE (PERIODIC=NO, POWERS=1) in one structure, without PLUMED.
 * Docs: docs/CV_METADYNAMICS.md
 */

#pragma once

#include "src/core/global.h"

#include <array>
#include <string>
#include <vector>

namespace ColVar {

/// Primitive geometric quantity a CV is built from.
enum class TermType { Distance,
    Dihedral };

/// One term c * f(R) of a CV. Atoms are 0-based here (1-based in the input file).
struct Term {
    TermType type = TermType::Distance;
    std::array<int, 4> atoms{ { -1, -1, -1, -1 } }; // distance uses atoms[0], atoms[1]
    double coeff = 1.0;
};

/// A collective variable s(R) = sum_i c_i f_i(R).
struct CV {
    std::string name;
    std::vector<Term> terms;
    bool angular = false; ///< all terms are dihedrals: s in rad; otherwise all are distances: s in Angstrom
    bool periodic = false; ///< exactly one dihedral term with c = +-1: s in [-pi, pi), differences are wrapped
    bool biased = true; ///< metadynamics hills act on this CV (false: only printed, walls may still act)
    double sigma = 0.0; ///< hill width in internal units (Angstrom or rad); > 0 when biased
    std::string unit; ///< user unit of the input file and the FES table: "rad" | "deg" | "A" | "nm"
    double to_user = 1.0; ///< internal value * to_user = value in the user unit
};

/// Interatomic distance |R_i - R_j| [Angstrom]; d (optional) receives d|R_i-R_j|/dR_i (row 0) and dR_j (row 1).
double distance(const Geometry& R, int i, int j, Eigen::Matrix<double, 2, 3>* d);

/// Signed dihedral phi(i,j,k,l) in (-pi, pi] [rad], IUPAC/Klyne-Prelog sign (same convention and formula
/// as SimpleMD::dihedralAngle and PLUMED TORSION); d (optional) receives dphi/dR of the four atoms.
/// Throws std::runtime_error when a bond angle i-j-k or j-k-l is linear (|sin| < 1e-6).
double dihedral(const Geometry& R, int i, int j, int k, int l, Eigen::Matrix<double, 4, 3>* d);

/// Wrap an angle difference to [-pi, pi).
double wrapPi(double x);

/// s(R) in internal units; if dsdR is given it is set to an (N,3) matrix with ds/dR [unit/Angstrom].
double value(const CV& cv, const Geometry& R, Geometry* dsdR);

/// b - a, wrapped to [-pi, pi) for a periodic CV (the distance from a hill centre a to the walker b).
double difference(const CV& cv, double a, double b);

/// Value in PLUMED units (nm or rad) for COLVAR and HILLS; and back.
double toPlumed(const CV& cv, double s);
double fromPlumed(const CV& cv, double s);

/// Parse one entry of the "cvs" array of the cv file (atoms 1-based there), see docs/CV_METADYNAMICS.md.
bool parse(const json& j, int natoms, CV& out, std::string& error);

} // namespace ColVar
