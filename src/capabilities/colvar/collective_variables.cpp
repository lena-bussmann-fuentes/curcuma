/*
 * <Collective variables for the native CV metadynamics of SimpleMD (cvmtd).>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026): AI-generated, machine-tested only; human production testing pending.
 * Docs: docs/CV_METADYNAMICS.md
 */

#include "collective_variables.h"

#include "src/core/units.h"

#include <fmt/format.h>

#include <cmath>
#include <set>
#include <stdexcept>

namespace ColVar {

namespace {
    constexpr double PI = CurcumaUnit::Constants::PI;
}

/* Claude Generated (Dec 2026): d = |R_i - R_j|, dd/dR_i = (R_i - R_j)/d = -dd/dR_j. */
double distance(const Geometry& R, int i, int j, Eigen::Matrix<double, 2, 3>* d)
{
    const Eigen::RowVector3d rij = R.row(i) - R.row(j);
    const double r = rij.norm();
    if (d) {
        if (r == 0.0)
            throw std::runtime_error(fmt::format("cvmtd distance {}-{}: the two atoms coincide, the gradient is undefined", i + 1, j + 1));
        d->row(0) = rij / r;
        d->row(1) = -rij / r;
    }
    return r;
}

/* Claude Generated (Dec 2026): signed dihedral, Blondel-Karplus form (J. Comput. Chem. 17, 1132 (1996)),
 * written exactly as SimpleMD::dihedralAngle (umbrella_cv) so both give bit-identical numbers:
 *   F = R_i - R_j, G = R_j - R_k, H = R_l - R_k, A = F x G, B = H x G
 *   phi = atan2( (B x A).G / (|A||B||G|), A.B / (|A||B|) )
 *   dphi/dR_i = -|G|/|A|^2 A
 *   dphi/dR_j = +|G|/|A|^2 A + (F.G)/(|A|^2|G|) A - (H.G)/(|B|^2|G|) B
 *   dphi/dR_k = +(H.G)/(|B|^2|G|) B - (F.G)/(|A|^2|G|) A - |G|/|B|^2 B
 *   dphi/dR_l = +|G|/|B|^2 B
 * Sign: looking along j -> k, phi > 0 if bond j-i turns clockwise onto k-l (cis 0, trans 180 deg). */
double dihedral(const Geometry& R, int i, int j, int k, int l, Eigen::Matrix<double, 4, 3>* d)
{
    const Eigen::Vector3d F = (R.row(i) - R.row(j)).transpose();
    const Eigen::Vector3d G = (R.row(j) - R.row(k)).transpose();
    const Eigen::Vector3d H = (R.row(l) - R.row(k)).transpose();
    const Eigen::Vector3d A = F.cross(G), B = H.cross(G);
    const double nA = A.norm(), nB = B.norm(), nG = G.norm();
    if (nG == 0.0 || nA < 1e-6 * F.norm() * nG || nB < 1e-6 * H.norm() * nG)
        throw std::runtime_error(fmt::format("cvmtd dihedral {}-{}-{}-{}: bond angle {}-{}-{} or {}-{}-{} is linear "
                                             "(|sin| < 1e-6), the dihedral is undefined",
            i + 1, j + 1, k + 1, l + 1, i + 1, j + 1, k + 1, j + 1, k + 1, l + 1));
    const double phi = std::atan2(B.cross(A).dot(G) / (nA * nB * nG), A.dot(B) / (nA * nB));
    if (d) {
        const double fg = F.dot(G), hg = H.dot(G), a2 = nA * nA, b2 = nB * nB;
        d->row(0) = -nG / a2 * A;
        d->row(1) = nG / a2 * A + fg / (a2 * nG) * A - hg / (b2 * nG) * B;
        d->row(2) = hg / (b2 * nG) * B - fg / (a2 * nG) * A - nG / b2 * B;
        d->row(3) = nG / b2 * B;
    }
    return phi;
}

double wrapPi(double x)
{
    return x - 2.0 * PI * std::floor((x + PI) / (2.0 * PI));
}

/* Claude Generated (Dec 2026): s = sum_i c_i f_i, ds/dR = sum_i c_i df_i/dR (atoms shared between terms add up). */
double value(const CV& cv, const Geometry& R, Geometry* dsdR)
{
    if (dsdR)
        *dsdR = Geometry::Zero(R.rows(), 3);
    double s = 0.0;
    for (const Term& t : cv.terms) {
        if (t.type == TermType::Distance) {
            Eigen::Matrix<double, 2, 3> d;
            s += t.coeff * distance(R, t.atoms[0], t.atoms[1], dsdR ? &d : nullptr);
            if (dsdR)
                for (int a = 0; a < 2; ++a)
                    dsdR->row(t.atoms[a]) += t.coeff * d.row(a);
        } else {
            Eigen::Matrix<double, 4, 3> d;
            s += t.coeff * dihedral(R, t.atoms[0], t.atoms[1], t.atoms[2], t.atoms[3], dsdR ? &d : nullptr);
            if (dsdR)
                for (int a = 0; a < 4; ++a)
                    dsdR->row(t.atoms[a]) += t.coeff * d.row(a);
        }
    }
    return cv.periodic ? wrapPi(s) : s;
}

double difference(const CV& cv, double a, double b)
{
    return cv.periodic ? wrapPi(b - a) : b - a;
}

double toPlumed(const CV& cv, double s)
{
    return cv.angular ? s : s * 0.1; // Angstrom -> nm
}

double fromPlumed(const CV& cv, double s)
{
    return cv.angular ? s : s * 10.0; // nm -> Angstrom
}

namespace {
    /* Claude Generated (Dec 2026): read a 1-based atom list of a given length, check range and distinctness. */
    bool readAtoms(const json& j, int count, int natoms, std::array<int, 4>& atoms, const std::string& where, std::string& error)
    {
        if (!j.contains("atoms") || !j["atoms"].is_array() || static_cast<int>(j["atoms"].size()) != count) {
            error = fmt::format("{}: 'atoms' must be a list of {} atom numbers (1-based)", where, count);
            return false;
        }
        std::set<int> seen;
        for (int a = 0; a < count; ++a) {
            if (!j["atoms"][a].is_number_integer()) {
                error = fmt::format("{}: atom numbers must be integers", where);
                return false;
            }
            const int n = j["atoms"][a].get<int>();
            if (n < 1 || n > natoms) {
                error = fmt::format("{}: atom {} out of range 1..{}", where, n, natoms);
                return false;
            }
            if (!seen.insert(n).second) {
                error = fmt::format("{}: atom {} appears twice", where, n);
                return false;
            }
            atoms[a] = n - 1;
        }
        return true;
    }

    bool readTerm(const json& j, int natoms, Term& t, const std::string& where, std::string& error)
    {
        const std::string type = j.value("type", "");
        if (type == "distance") {
            t.type = TermType::Distance;
            return readAtoms(j, 2, natoms, t.atoms, where, error);
        }
        if (type == "dihedral") {
            t.type = TermType::Dihedral;
            return readAtoms(j, 4, natoms, t.atoms, where, error);
        }
        error = fmt::format("{}: type '{}' unknown (distance | dihedral)", where, type);
        return false;
    }
}

/* Claude Generated (Dec 2026): one entry of "cvs", e.g.
 *   { "name": "hel", "type": "combination", "sigma": 0.1, "unit": "rad",
 *     "terms": [ { "type": "dihedral", "atoms": [3,4,22,21], "coeff": 1.0 }, ... ] }
 *   { "name": "t1", "type": "dihedral", "atoms": [3,4,22,21], "bias": false }
 *   { "name": "d", "type": "distance", "atoms": [1,2], "sigma": 0.1, "unit": "A" } */
bool parse(const json& j, int natoms, CV& out, std::string& error)
{
    out = CV{};
    if (!j.is_object() || !j.contains("name") || !j["name"].is_string() || j["name"].get<std::string>().empty()) {
        error = "every CV needs a non-empty string 'name'";
        return false;
    }
    out.name = j["name"].get<std::string>();
    if (out.name.find_first_of(" \t,") != std::string::npos) {
        error = fmt::format("CV '{}': the name must not contain blanks or commas (it is a COLVAR column)", out.name);
        return false;
    }
    const std::string where = "CV '" + out.name + "'";
    const std::string type = j.value("type", "");
    if (type == "distance" || type == "dihedral") {
        Term t;
        if (!readTerm(j, natoms, t, where, error))
            return false;
        out.terms.push_back(t);
    } else if (type == "combination") {
        if (!j.contains("terms") || !j["terms"].is_array() || j["terms"].empty()) {
            error = where + ": a combination needs a non-empty list 'terms'";
            return false;
        }
        for (std::size_t n = 0; n < j["terms"].size(); ++n) {
            const json& jt = j["terms"][n];
            Term t;
            if (!readTerm(jt, natoms, t, fmt::format("{} term {}", where, n + 1), error))
                return false;
            if (jt.contains("coeff")) {
                if (!jt["coeff"].is_number()) {
                    error = fmt::format("{} term {}: 'coeff' must be a number", where, n + 1);
                    return false;
                }
                t.coeff = jt["coeff"].get<double>();
            }
            out.terms.push_back(t);
        }
    } else {
        error = fmt::format("{}: type '{}' unknown (distance | dihedral | combination)", where, type);
        return false;
    }

    // all terms of one kind: a sum of an angle and a length has no unit
    out.angular = out.terms.front().type == TermType::Dihedral;
    for (const Term& t : out.terms)
        if ((t.type == TermType::Dihedral) != out.angular) {
            error = where + ": distances and dihedrals cannot be mixed in one CV";
            return false;
        }
    // PLUMED: TORSION is periodic, COMBINE with PERIODIC=NO is not. A sum of dihedrals is not periodic
    // (each term is taken in (-pi, pi], a jump of one term by 2 pi is a jump of s).
    out.periodic = out.angular && out.terms.size() == 1 && std::abs(out.terms.front().coeff) == 1.0;

    out.unit = j.value("unit", out.angular ? "rad" : "A");
    if (out.angular && out.unit == "rad")
        out.to_user = 1.0;
    else if (out.angular && out.unit == "deg")
        out.to_user = 180.0 / PI;
    else if (!out.angular && out.unit == "A")
        out.to_user = 1.0;
    else if (!out.angular && out.unit == "nm")
        out.to_user = 0.1;
    else {
        error = fmt::format("{}: unit '{}' not allowed ({})", where, out.unit, out.angular ? "rad | deg" : "A | nm");
        return false;
    }

    out.biased = j.value("bias", true);
    if (j.contains("sigma")) {
        if (!j["sigma"].is_number() || j["sigma"].get<double>() <= 0.0) {
            error = where + ": 'sigma' must be a positive number (in 'unit')";
            return false;
        }
        out.sigma = j["sigma"].get<double>() / out.to_user;
    }
    if (out.biased && out.sigma <= 0.0) {
        error = where + ": a biased CV needs 'sigma' (hill width in 'unit'); set \"bias\": false to only print it";
        return false;
    }
    return true;
}

} // namespace ColVar
