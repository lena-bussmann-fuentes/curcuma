/*
 * <Collective variables for the native CV metadynamics of SimpleMD (cvmtd).>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026): AI-generated, machine-tested only; human production testing pending.
 * Docs: docs/CV_METADYNAMICS.md
 */

#include "collective_variables.h"

#include "src/capabilities/path_cv.h"
#include "src/core/elements.h"
#include "src/core/molecule.h"
#include "src/core/units.h"

#include <fmt/format.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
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

/* Claude Generated (Dec 2026): minimal RMSD over the selection A, same algebra as PathCV::rmsdTo:
 *   p_a = R_a - <R>_A, q_a = ref_a - <ref>,  Rot = V D U^T from SVD(P^T Q) (D fixes a reflection)
 *   d^2 = 1/N sum_a |Rot p_a - q_a|^2,   dd/dR_a = Rot^T (Rot p_a - q_a) / (N d)
 * The centroid and rotation derivatives drop out (sum_a residual = 0, Rot is optimal: envelope theorem).
 * PLUMED RMSD TYPE=OPTIMAL with all align/displace weights 1 is the same quantity. At d = 0 the gradient
 * is undefined (|grad| = 1/sqrt(N) in every direction); it is set to zero there. */
double kabschRmsd(const Geometry& R, const RmsdReference& ref, Geometry* grad)
{
    const bool all = ref.atoms.empty();
    Geometry Rs;
    if (all)
        Rs = R;
    else {
        Rs.resize(ref.atoms.size(), 3);
        for (std::size_t a = 0; a < ref.atoms.size(); ++a)
            Rs.row(a) = R.row(ref.atoms[a]);
    }
    const int N = static_cast<int>(Rs.rows());
    const Eigen::RowVector3d cp = Rs.colwise().mean(), cq = ref.ref.colwise().mean();
    const Eigen::MatrixXd P = Rs.rowwise() - cp;
    const Eigen::MatrixXd Q = ref.ref.rowwise() - cq;
    const Eigen::Matrix3d H = P.transpose() * Q;
    Eigen::JacobiSVD<Eigen::Matrix3d> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Matrix3d D = Eigen::Matrix3d::Identity();
    if ((svd.matrixV() * svd.matrixU().transpose()).determinant() < 0)
        D(2, 2) = -1.0;
    const Eigen::Matrix3d Rot = svd.matrixV() * D * svd.matrixU().transpose();
    const Eigen::MatrixXd res = P * Rot.transpose() - Q;
    const double d = std::sqrt(res.squaredNorm() / N);
    if (grad) {
        *grad = Geometry::Zero(R.rows(), 3);
        if (d > 1e-12) {
            const Eigen::MatrixXd g = (res * Rot) / (N * d);
            for (int a = 0; a < N; ++a)
                grad->row(all ? a : ref.atoms[a]) = g.row(a);
        }
    }
    return d;
}

/* Claude Generated (Dec 2026): plain multi-frame XYZ reader (count, comment, "El x y z" lines). */
bool readXYZFrames(const std::string& file, std::vector<Geometry>& frames, std::vector<int>& elements, std::string& error)
{
    frames.clear();
    elements.clear();
    std::ifstream in(file);
    if (!in) {
        error = "cannot open '" + file + "'";
        return false;
    }
    std::string line;
    while (std::getline(in, line)) {
        if (line.find_first_not_of(" \t\r") == std::string::npos)
            continue;
        int n = 0;
        try {
            n = std::stoi(line);
        } catch (const std::exception&) {
            error = fmt::format("{}: frame {}: atom count expected, got '{}'", file, frames.size() + 1, line);
            return false;
        }
        std::getline(in, line); // comment
        Geometry G(n, 3);
        for (int a = 0; a < n; ++a) {
            if (!std::getline(in, line)) {
                error = fmt::format("{}: frame {} ends after {} of {} atoms", file, frames.size() + 1, a, n);
                return false;
            }
            std::istringstream ls(line);
            std::string el;
            double x, y, z;
            if (!(ls >> el >> x >> y >> z)) {
                error = fmt::format("{}: frame {}: cannot read atom line '{}'", file, frames.size() + 1, line);
                return false;
            }
            G.row(a) << x, y, z;
            if (frames.empty())
                elements.push_back(Elements::String2Element(el));
        }
        if (!frames.empty() && n != frames.front().rows()) {
            error = fmt::format("{}: frame {} has {} atoms, frame 1 has {}", file, frames.size() + 1, n, frames.front().rows());
            return false;
        }
        frames.push_back(G);
    }
    if (frames.empty()) {
        error = "'" + file + "' contains no frame";
        return false;
    }
    return true;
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
        } else if (t.type == TermType::Rmsd) {
            Geometry g;
            s += t.coeff * kabschRmsd(R, *t.reference, dsdR ? &g : nullptr);
            if (dsdR)
                *dsdR += t.coeff * g;
        } else if (t.type == TermType::PathS || t.type == TermType::PathZ) {
            // PathCV: s in [0,1]; PLUMED PATHMSD: s = 1 + (N - 1) s_PathCV in [1, N]. z in Angstrom^2.
            double v = 0.0;
            Geometry g;
            if (t.type == TermType::PathS) {
                t.path->evaluate(R, &v, nullptr, dsdR ? &g : nullptr, nullptr);
                const double n1 = t.path->frames() - 1;
                v = 1.0 + n1 * v;
                if (dsdR)
                    g *= n1;
            } else
                t.path->evaluate(R, nullptr, &v, nullptr, dsdR ? &g : nullptr);
            s += t.coeff * v;
            if (dsdR)
                *dsdR += t.coeff * g;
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

namespace {
    double plumedFactor(Kind k)
    {
        switch (k) {
        case Kind::Length:
            return 0.1; // Angstrom -> nm
        case Kind::Area:
            return 0.01; // Angstrom^2 -> nm^2
        default:
            return 1.0;
        }
    }
}

double toPlumed(const CV& cv, double s)
{
    return s * plumedFactor(cv.kind);
}

double fromPlumed(const CV& cv, double s)
{
    return s / plumedFactor(cv.kind);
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

    Kind kindOf(TermType t)
    {
        switch (t) {
        case TermType::Dihedral:
            return Kind::Angle;
        case TermType::PathS:
            return Kind::Number;
        case TermType::PathZ:
            return Kind::Area;
        default:
            return Kind::Length;
        }
    }

    std::string resolve(const ParseContext& ctx, const std::string& file)
    {
        const std::filesystem::path p(file);
        return p.is_absolute() ? file : (std::filesystem::path(ctx.basedir) / p).string();
    }

    /* Claude Generated (Dec 2026): "atoms" of an rmsd/path term: "all" | "heavy" | "1-22,25" | [1,2,...]. */
    bool readSelection(const json& j, const ParseContext& ctx, std::vector<int>& atoms, std::string& spec,
        const std::string& where, std::string& error)
    {
        spec = "all";
        if (j.contains("atoms")) {
            if (j["atoms"].is_string())
                spec = j["atoms"].get<std::string>();
            else if (j["atoms"].is_array()) {
                spec.clear();
                for (const auto& a : j["atoms"]) {
                    if (!a.is_number_integer()) {
                        error = where + ": 'atoms' must be a selection string or a list of atom numbers";
                        return false;
                    }
                    spec += (spec.empty() ? "" : ",") + std::to_string(a.get<int>());
                }
            } else {
                error = where + ": 'atoms' must be a selection string or a list of atom numbers";
                return false;
            }
        }
        Molecule mol;
        for (int a = 0; a < ctx.natoms; ++a)
            mol.addPair({ ctx.elements[a], Position(0.0, 0.0, 0.0) });
        if (!PathCV::parseAtomSelection(spec, mol, atoms, error)) {
            error = where + ": atoms '" + spec + "': " + error;
            return false;
        }
        return true;
    }

    /// Elements of the frame (natoms atoms, or the selected atoms in order) must match the molecule.
    bool checkElements(const std::vector<int>& el, const std::vector<int>& atoms, const ParseContext& ctx,
        const std::string& file, std::string& error)
    {
        const bool full = static_cast<int>(el.size()) == ctx.natoms;
        for (std::size_t a = 0; a < el.size(); ++a) {
            const int want = full ? ctx.elements[a] : ctx.elements[atoms[a]];
            if (el[a] != want) {
                error = fmt::format("{}: atom {} is element {}, the molecule has {} there", file, a + 1, el[a], want);
                return false;
            }
        }
        return true;
    }

    bool readTerm(const json& j, ParseContext& ctx, Term& t, const std::string& where, std::string& error)
    {
        const std::string type = j.value("type", "");
        if (type == "distance") {
            t.type = TermType::Distance;
            return readAtoms(j, 2, ctx.natoms, t.atoms, where, error);
        }
        if (type == "dihedral") {
            t.type = TermType::Dihedral;
            return readAtoms(j, 4, ctx.natoms, t.atoms, where, error);
        }
        if (type != "rmsd" && type != "path_s" && type != "path_z") {
            error = fmt::format("{}: type '{}' unknown (distance | dihedral | rmsd | path_s | path_z)", where, type);
            return false;
        }
        if (static_cast<int>(ctx.elements.size()) != ctx.natoms) {
            error = where + ": rmsd and path terms need the molecule (elements)";
            return false;
        }
        std::vector<int> atoms;
        std::string spec;
        if (!readSelection(j, ctx, atoms, spec, where, error))
            return false;
        const int nsel = atoms.empty() ? ctx.natoms : static_cast<int>(atoms.size());

        if (type == "rmsd") {
            t.type = TermType::Rmsd;
            if (!j.contains("reference") || !j["reference"].is_string()) {
                error = where + ": an rmsd term needs 'reference' (xyz file)";
                return false;
            }
            auto ref = std::make_shared<RmsdReference>();
            ref->file = resolve(ctx, j["reference"].get<std::string>());
            ref->atoms = atoms;
            std::vector<Geometry> frames;
            std::vector<int> el;
            if (!readXYZFrames(ref->file, frames, el, error))
                return false;
            const Geometry& G = frames.front();
            if (G.rows() == ctx.natoms && nsel != ctx.natoms) {
                ref->ref.resize(nsel, 3);
                for (int a = 0; a < nsel; ++a)
                    ref->ref.row(a) = G.row(atoms[a]);
            } else if (G.rows() == nsel)
                ref->ref = G;
            else {
                error = fmt::format("{}: reference '{}' has {} atoms; expected {} (molecule) or {} (selection)", where,
                    ref->file, G.rows(), ctx.natoms, nsel);
                return false;
            }
            if (!checkElements(el, atoms, ctx, ref->file, error))
                return false;
            t.reference = ref;
            return true;
        }

        // path_s / path_z: one PathCV per (file, lambda, selection), shared by s and z
        t.type = type == "path_s" ? TermType::PathS : TermType::PathZ;
        if (!j.contains("path") || !j["path"].is_string()) {
            error = where + ": a path term needs 'path' (multi-frame xyz file, all atoms per frame)";
            return false;
        }
        const std::string file = resolve(ctx, j["path"].get<std::string>());
        double lambda = -1.0;
        if (j.contains("lambda")) {
            if (!j["lambda"].is_number() || j["lambda"].get<double>() <= 0.0) {
                error = where + ": 'lambda' must be a positive number (1/Angstrom^2; PLUMED's nm^-2 / 100)";
                return false;
            }
            lambda = j["lambda"].get<double>();
        }
        const std::string key = fmt::format("{}|{}|{}", file, lambda, spec);
        if (!ctx.paths.count(key)) {
            std::vector<Geometry> frames;
            std::vector<int> el;
            if (!readXYZFrames(file, frames, el, error))
                return false;
            const int nf = static_cast<int>(frames.front().rows());
            if (frames.size() < 2 || (nf != ctx.natoms && nf != nsel)) {
                error = fmt::format("{}: path '{}' needs >= 2 frames of {} atoms (molecule) or {} (selection); it has {} frames of {}",
                    where, file, ctx.natoms, nsel, frames.size(), nf);
                return false;
            }
            if (!checkElements(el, atoms, ctx, file, error))
                return false;
            if (nf != ctx.natoms) {
                // frames hold the selected atoms only (as a PLUMED PATHMSD reference does): spread them onto
                // the selected rows of full frames; the other rows never enter d_i (PathCV reads the selection)
                for (Geometry& G : frames) {
                    Geometry F = Geometry::Zero(ctx.natoms, 3);
                    for (int a = 0; a < nsel; ++a)
                        F.row(atoms[a]) = G.row(a);
                    G = F;
                }
            }
            Molecule templ;
            for (int a = 0; a < ctx.natoms; ++a)
                templ.addPair({ ctx.elements[a], Position(frames.front().row(a).transpose()) });
            ctx.paths[key] = std::make_shared<const PathCV>(frames, templ, lambda, atoms);
        }
        t.path = ctx.paths[key];
        return true;
    }
}

/* Claude Generated (Dec 2026): one entry of "cvs", e.g.
 *   { "name": "hel", "type": "combination", "sigma": 0.1, "unit": "rad",
 *     "terms": [ { "type": "dihedral", "atoms": [3,4,22,21], "coeff": 1.0 }, ... ] }
 *   { "name": "t1", "type": "dihedral", "atoms": [3,4,22,21], "bias": false }
 *   { "name": "d", "type": "distance", "atoms": [1,2], "sigma": 0.1, "unit": "A" } */
bool parse(const json& j, int natoms, CV& out, std::string& error)
{
    ParseContext ctx;
    ctx.natoms = natoms;
    return parse(j, ctx, out, error);
}

bool parse(const json& j, ParseContext& ctx, CV& out, std::string& error)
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
    if (type == "distance" || type == "dihedral" || type == "rmsd" || type == "path_s" || type == "path_z") {
        Term t;
        if (!readTerm(j, ctx, t, where, error))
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
            if (!readTerm(jt, ctx, t, fmt::format("{} term {}", where, n + 1), error))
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
        error = fmt::format("{}: type '{}' unknown (distance | dihedral | rmsd | path_s | path_z | combination)", where, type);
        return false;
    }

    // all terms of one kind: a sum of an angle and a length has no unit (distance and rmsd are both lengths)
    out.kind = kindOf(out.terms.front().type);
    for (const Term& t : out.terms)
        if (kindOf(t.type) != out.kind) {
            error = where + ": terms of different kinds (length, angle, path s, path z) cannot be mixed in one CV";
            return false;
        }
    // PLUMED: TORSION is periodic, COMBINE with PERIODIC=NO is not. A sum of dihedrals is not periodic
    // (each term is taken in (-pi, pi], a jump of one term by 2 pi is a jump of s).
    out.periodic = out.kind == Kind::Angle && out.terms.size() == 1 && std::abs(out.terms.front().coeff) == 1.0;

    struct U {
        Kind kind;
        const char* name;
        double to_user;
    };
    static const U units[] = { { Kind::Angle, "rad", 1.0 }, { Kind::Angle, "deg", 180.0 / PI }, { Kind::Length, "A", 1.0 },
        { Kind::Length, "nm", 0.1 }, { Kind::Area, "A2", 1.0 }, { Kind::Area, "nm2", 0.01 }, { Kind::Number, "1", 1.0 } };
    static const std::map<Kind, std::string> defaults = { { Kind::Angle, "rad" }, { Kind::Length, "A" }, { Kind::Area, "A2" },
        { Kind::Number, "1" } };
    out.unit = j.value("unit", defaults.at(out.kind));
    bool found = false;
    std::string allowed;
    for (const U& u : units)
        if (u.kind == out.kind) {
            allowed += (allowed.empty() ? "" : " | ") + std::string(u.name);
            if (out.unit == u.name) {
                out.to_user = u.to_user;
                found = true;
            }
        }
    if (!found) {
        error = fmt::format("{}: unit '{}' not allowed ({})", where, out.unit, allowed);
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
