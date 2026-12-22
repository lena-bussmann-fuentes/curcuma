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
 *     s(R) = sum_i c_i f_i(R)
 *
 * with f_i one of
 *     distance  |R_a - R_b|                                   [Angstrom]   PLUMED DISTANCE
 *     dihedral  phi(a,b,c,d)                                  [rad]        PLUMED TORSION
 *     rmsd      min over rotations/translations of the RMSD   [Angstrom]   PLUMED RMSD TYPE=OPTIMAL
 *               to a reference structure over an atom subset
 *     path_s    Branduardi progress along a frozen path       [1..N]       PLUMED PATHMSD .sss
 *     path_z    Branduardi distance from the path             [Angstrom^2] PLUMED PATHMSD .zzz
 * so a plain distance is one term with c = 1, the helicene helsum is a sum of three dihedrals, and the
 * q of PLAN-02 is rmsd(P) - rmsd(M). This is PLUMED's COMBINE (PERIODIC=NO, POWERS=1) without PLUMED.
 * Path CVs: Branduardi, Gervasio, Parrinello, J. Chem. Phys. 126, 054103 (2007); computed by PathCV
 * (NEB-MD), whose s in [0,1] is mapped to PLUMED's convention s = 1 + (N - 1) s_PathCV.
 * Docs: docs/CV_METADYNAMICS.md
 */

#pragma once

#include "src/core/global.h"

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

class PathCV;

namespace ColVar {

/// Primitive geometric quantity a CV is built from.
enum class TermType { Distance,
    Dihedral,
    Rmsd,
    PathS,
    PathZ };

/// Physical kind of a CV value: decides the units (internal / user / PLUMED).
enum class Kind { Length, ///< Angstrom (user A | nm; PLUMED nm)
    Angle, ///< rad (user rad | deg; PLUMED rad)
    Area, ///< Angstrom^2 (user A2 | nm2; PLUMED nm^2), path_z
    Number ///< dimensionless (user 1), path_s
};

/// Reference structure of an rmsd term: the selected atoms only, in selection order.
struct RmsdReference {
    std::vector<int> atoms; ///< 0-based; empty = all atoms
    Geometry ref; ///< |atoms| x 3 (or natoms x 3 for all atoms), Angstrom
    std::string file;
};

/// One term c * f(R) of a CV. Atoms are 0-based here (1-based in the input file).
struct Term {
    TermType type = TermType::Distance;
    std::array<int, 4> atoms{ { -1, -1, -1, -1 } }; // distance uses atoms[0], atoms[1]
    double coeff = 1.0;
    std::shared_ptr<const RmsdReference> reference; ///< rmsd
    std::shared_ptr<const PathCV> path; ///< path_s, path_z
};

/// A collective variable s(R) = sum_i c_i f_i(R).
struct CV {
    std::string name;
    std::vector<Term> terms;
    Kind kind = Kind::Length; ///< all terms are of one kind
    bool periodic = false; ///< exactly one dihedral term with c = +-1: s in [-pi, pi), differences are wrapped
    bool biased = true; ///< metadynamics hills act on this CV (false: only printed, walls may still act)
    double sigma = 0.0; ///< hill width in internal units; > 0 when biased
    std::string unit; ///< user unit of the input file and the FES table
    double to_user = 1.0; ///< internal value * to_user = value in the user unit
};

/// What parse() needs besides the json: the molecule and where relative file names start.
struct ParseContext {
    int natoms = 0;
    std::vector<int> elements; ///< atomic numbers; needed for rmsd/path terms and the "heavy" selection
    std::string basedir = "."; ///< directory of the cv file; relative reference/path files are taken from there
    std::map<std::string, std::shared_ptr<const PathCV>> paths; ///< built paths, shared by path_s/path_z of one path
};

/// Interatomic distance |R_i - R_j| [Angstrom]; d (optional) receives d|R_i-R_j|/dR_i (row 0) and dR_j (row 1).
double distance(const Geometry& R, int i, int j, Eigen::Matrix<double, 2, 3>* d);

/// Signed dihedral phi(i,j,k,l) in (-pi, pi] [rad], IUPAC/Klyne-Prelog sign (same convention and formula
/// as SimpleMD::dihedralAngle and PLUMED TORSION); d (optional) receives dphi/dR of the four atoms.
/// Throws std::runtime_error when a bond angle i-j-k or j-k-l is linear (|sin| < 1e-6).
double dihedral(const Geometry& R, int i, int j, int k, int l, Eigen::Matrix<double, 4, 3>* d);

/// Minimal (Kabsch) RMSD of the atoms `ref.atoms` of R to ref.ref [Angstrom]; grad (optional, natoms x 3)
/// receives dRMSD/dR in the laboratory frame (zero rows outside the selection).
double kabschRmsd(const Geometry& R, const RmsdReference& ref, Geometry* grad);

/// Wrap an angle difference to [-pi, pi).
double wrapPi(double x);

/// s(R) in internal units; if dsdR is given it is set to an (N,3) matrix with ds/dR [unit/Angstrom].
double value(const CV& cv, const Geometry& R, Geometry* dsdR);

/// b - a, wrapped to [-pi, pi) for a periodic CV (the distance from a hill centre a to the walker b).
double difference(const CV& cv, double a, double b);

/// Value in PLUMED units (nm, rad, nm^2, 1) for COLVAR and HILLS; and back.
double toPlumed(const CV& cv, double s);
double fromPlumed(const CV& cv, double s);

/// Parse one entry of the "cvs" array of the cv file (atoms 1-based there), see docs/CV_METADYNAMICS.md.
bool parse(const json& j, ParseContext& ctx, CV& out, std::string& error);
/// Same without a molecule (distance, dihedral and their combinations only).
bool parse(const json& j, int natoms, CV& out, std::string& error);

/// Read all frames of a (multi-)XYZ file: coordinates in Angstrom and atomic numbers of the first frame.
bool readXYZFrames(const std::string& file, std::vector<Geometry>& frames, std::vector<int>& elements, std::string& error);

} // namespace ColVar
