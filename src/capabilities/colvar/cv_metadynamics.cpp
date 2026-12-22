/*
 * <Native CV metadynamics (standard and well-tempered) for SimpleMD (cvmtd).>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026): AI-generated, machine-tested only; human production testing pending.
 * Formulas in cv_metadynamics.h, user docs in docs/CV_METADYNAMICS.md.
 */

#include "cv_metadynamics.h"

#include "src/capabilities/path_cv.h"
#include "src/core/units.h"

#include <fmt/format.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>

namespace {
// PLUMED tools/Tools.h: dp2cutoff = 6.25, A = 1/(1 - e^-6.25), B = -e^-6.25/(1 - e^-6.25)
constexpr double DP2_CUTOFF = 6.25;
const double STRETCH_A = 1.0 / (1.0 - std::exp(-DP2_CUTOFF));
const double STRETCH_B = -std::exp(-DP2_CUTOFF) / (1.0 - std::exp(-DP2_CUTOFF));

double kjmolToEh(double x) { return CurcumaUnit::Energy::kjmol_to_hartree(x); }
double ehToKjmol(double x) { return CurcumaUnit::Energy::hartree_to_kjmol(x); }
}

/* Claude Generated (Dec 2026): cv file =
 *   { "cvs": [ {...}, ... ], "walls": [ { "cv": "hel", "type": "upper|lower|harmonic", "at": x, "kappa": k, "exp": 2 } ] }
 * "at" is in the unit of the CV, "kappa" in kJ/mol per (unit)^exp. */
bool CVMetadynamics::setup(const json& cvfile, int natoms, const Settings& settings, std::string& error)
{
    ColVar::ParseContext ctx;
    ctx.natoms = natoms;
    return setup(cvfile, ctx, settings, error);
}

bool CVMetadynamics::setup(const json& cvfile, ColVar::ParseContext& ctx, const Settings& settings, std::string& error)
{
    m_cvs.clear();
    m_biased.clear();
    m_walls.clear();
    m_hills.clear();
    m_settings = settings;
    m_height0 = kjmolToEh(settings.height_kjmol);

    if (!cvfile.is_object() || !cvfile.contains("cvs") || !cvfile["cvs"].is_array() || cvfile["cvs"].empty()) {
        error = "the cv file needs a non-empty list \"cvs\"";
        return false;
    }
    std::set<std::string> names;
    for (const auto& jc : cvfile["cvs"]) {
        ColVar::CV cv;
        if (!ColVar::parse(jc, ctx, cv, error))
            return false;
        if (!names.insert(cv.name).second) {
            error = "CV name '" + cv.name + "' is used twice";
            return false;
        }
        if (cv.biased)
            m_biased.push_back(static_cast<int>(m_cvs.size()));
        m_cvs.push_back(cv);
    }
    if (m_biased.empty() && settings.pace > 0) {
        error = "no CV is biased (\"bias\": true) but cvmtd_pace > 0; set cvmtd_pace 0 for walls only";
        return false;
    }

    if (cvfile.contains("walls")) {
        if (!cvfile["walls"].is_array()) {
            error = "\"walls\" must be a list";
            return false;
        }
        for (const auto& jw : cvfile["walls"]) {
            Wall w;
            const std::string name = jw.value("cv", "");
            for (std::size_t c = 0; c < m_cvs.size(); ++c)
                if (m_cvs[c].name == name)
                    w.cv = static_cast<int>(c);
            if (w.cv < 0) {
                error = "wall on unknown CV '" + name + "'";
                return false;
            }
            const std::string type = jw.value("type", "");
            if (type == "upper")
                w.type = WallType::Upper;
            else if (type == "lower")
                w.type = WallType::Lower;
            else if (type == "harmonic")
                w.type = WallType::Harmonic;
            else {
                error = "wall on '" + name + "': type '" + type + "' unknown (upper | lower | harmonic)";
                return false;
            }
            if (!jw.contains("at") || !jw["at"].is_number() || !jw.contains("kappa") || !jw["kappa"].is_number()
                || jw["kappa"].get<double>() <= 0.0) {
                error = "wall on '" + name + "' needs a number 'at' and a positive number 'kappa'";
                return false;
            }
            w.exponent = jw.value("exp", 2.0);
            if (w.type == WallType::Harmonic && w.exponent != 2.0) {
                error = "wall on '" + name + "': a harmonic wall has exp 2";
                return false;
            }
            if (w.exponent < 1.0) {
                error = "wall on '" + name + "': exp must be >= 1";
                return false;
            }
            const ColVar::CV& cv = m_cvs[w.cv];
            w.at = jw["at"].get<double>() / cv.to_user;
            if (cv.periodic)
                w.at = ColVar::wrapPi(w.at);
            // kappa (s_user - at_user)^e = kappa to_user^e (s - at)^e
            w.kappa = kjmolToEh(jw["kappa"].get<double>()) * std::pow(cv.to_user, w.exponent);
            m_walls.push_back(w);
        }
    }
    if (settings.biasfactor > 1.0 && settings.temperature <= 0.0) {
        error = "well-tempered metadynamics needs a positive temperature";
        return false;
    }
    m_s.assign(m_cvs.size(), 0.0);
    return true;
}

double CVMetadynamics::kTDelta() const
{
    if (!wellTempered())
        return 0.0;
    return kjmolToEh(CurcumaUnit::Constants::GAS_CONSTANT_KJ_MOL_K * m_settings.temperature * (m_settings.biasfactor - 1.0));
}

std::vector<double> CVMetadynamics::biasedValues() const
{
    std::vector<double> s;
    s.reserve(m_biased.size());
    for (int c : m_biased)
        s.push_back(m_s[c]);
    return s;
}

/* Claude Generated (Dec 2026): V(s) = sum_n h_n K(dp2_n), dp2_n = 1/2 sum_k (s_k - c_nk)^2/sigma_nk^2,
 * K = A e^{-dp2} + B for dp2 < 6.25 else 0 (stretched), or e^{-dp2} (plain).
 * dV/ds_k = -sum_n h_n A' e^{-dp2_n} (s_k - c_nk)/sigma_nk^2 with A' = A (stretched) or 1. */
double CVMetadynamics::hillBias(const std::vector<double>& s, std::vector<double>* dVds) const
{
    const std::size_t d = m_biased.size();
    if (dVds)
        dVds->assign(d, 0.0);
    double V = 0.0;
    std::vector<double> diff(d);
    for (const Hill& h : m_hills) {
        double dp2 = 0.0;
        for (std::size_t k = 0; k < d; ++k) {
            diff[k] = ColVar::difference(m_cvs[m_biased[k]], h.center[k], s[k]);
            const double x = diff[k] / h.sigma[k];
            dp2 += x * x;
        }
        dp2 *= 0.5;
        double e;
        if (m_settings.stretched) {
            if (dp2 >= DP2_CUTOFF)
                continue;
            e = h.height * STRETCH_A * std::exp(-dp2);
            V += e + h.height * STRETCH_B;
        } else {
            e = h.height * std::exp(-dp2);
            V += e;
        }
        if (dVds)
            for (std::size_t k = 0; k < d; ++k)
                (*dVds)[k] -= e * diff[k] / (h.sigma[k] * h.sigma[k]);
    }
    return V;
}

/* Claude Generated (Dec 2026): upper: kappa D^e for D = s - at > 0; lower: kappa |D|^e for D < 0;
 * harmonic: kappa/2 D^2 (D wrapped for a periodic CV). */
double CVMetadynamics::wallBias(const std::vector<double>& s_all, std::vector<double>* dVds) const
{
    double V = 0.0;
    for (const Wall& w : m_walls) {
        const double D = ColVar::difference(m_cvs[w.cv], w.at, s_all[w.cv]);
        double v = 0.0, dv = 0.0;
        if (w.type == WallType::Harmonic) {
            v = 0.5 * w.kappa * D * D;
            dv = w.kappa * D;
        } else if (w.type == WallType::Upper && D > 0.0) {
            v = w.kappa * std::pow(D, w.exponent);
            dv = w.kappa * w.exponent * std::pow(D, w.exponent - 1.0);
        } else if (w.type == WallType::Lower && D < 0.0) {
            v = w.kappa * std::pow(-D, w.exponent);
            dv = -w.kappa * w.exponent * std::pow(-D, w.exponent - 1.0);
        }
        V += v;
        if (dVds)
            (*dVds)[w.cv] += dv;
    }
    return V;
}

double CVMetadynamics::depositionHeight(const std::vector<double>& s) const
{
    if (!wellTempered())
        return m_height0;
    return m_height0 * std::exp(-hillBias(s, nullptr) / kTDelta());
}

/* Claude Generated (Dec 2026): chain rule dV/dR = sum_k dV/ds_k ds_k/dR. The gradient of a CV is only
 * computed when the CV carries hills or a wall; printed-only CVs need just their value. */
double CVMetadynamics::evaluate(const Geometry& R, Geometry& grad)
{
    grad = Geometry::Zero(R.rows(), 3);
    std::vector<bool> acts(m_cvs.size(), false);
    for (int c : m_biased)
        acts[c] = !m_hills.empty();
    for (const Wall& w : m_walls)
        acts[w.cv] = true;

    std::vector<Geometry> dsdR(m_cvs.size());
    for (std::size_t c = 0; c < m_cvs.size(); ++c)
        m_s[c] = ColVar::value(m_cvs[c], R, acts[c] ? &dsdR[c] : nullptr);

    std::vector<double> dVds_all(m_cvs.size(), 0.0), dVds_b;
    m_v_hills = hillBias(biasedValues(), &dVds_b);
    for (std::size_t k = 0; k < m_biased.size(); ++k)
        dVds_all[m_biased[k]] += dVds_b[k];
    m_v_walls = wallBias(m_s, &dVds_all);

    for (std::size_t c = 0; c < m_cvs.size(); ++c)
        if (acts[c] && dVds_all[c] != 0.0)
            grad += dVds_all[c] * dsdR[c];
    return m_v_hills + m_v_walls;
}

const CVMetadynamics::Hill& CVMetadynamics::deposit(double time_ps)
{
    Hill h;
    h.center = biasedValues();
    for (int c : m_biased)
        h.sigma.push_back(m_cvs[c].sigma);
    h.height = depositionHeight(h.center);
    h.time_ps = time_ps;
    m_hills.push_back(h);
    return m_hills.back();
}

std::string CVMetadynamics::colvarHeader() const
{
    std::string fields = "#! FIELDS time";
    for (const auto& cv : m_cvs)
        fields += " " + cv.name;
    fields += " metad.bias";
    if (!m_walls.empty())
        fields += " walls.bias";
    fields += " md.epot md.ekin\n";
    for (const auto& cv : m_cvs)
        if (cv.periodic)
            fields += fmt::format("#! SET min_{0} -pi\n#! SET max_{0} pi\n", cv.name);
    return fields;
}

std::string CVMetadynamics::colvarLine(double time_ps, double epot_eh, double ekin_eh) const
{
    std::string line = fmt::format("{:.6f}", time_ps);
    for (std::size_t c = 0; c < m_cvs.size(); ++c)
        line += fmt::format(" {:.10f}", ColVar::toPlumed(m_cvs[c], m_s[c]));
    line += fmt::format(" {:.8f}", ehToKjmol(m_v_hills));
    if (!m_walls.empty())
        line += fmt::format(" {:.8f}", ehToKjmol(m_v_walls));
    line += fmt::format(" {:.6f} {:.6f}\n", ehToKjmol(epot_eh), ehToKjmol(ekin_eh));
    return line;
}

std::string CVMetadynamics::hillsHeader() const
{
    std::string s = "#! FIELDS time";
    for (int c : m_biased)
        s += " " + m_cvs[c].name;
    for (int c : m_biased)
        s += " sigma_" + m_cvs[c].name;
    s += " height biasf\n#! SET multivariate false\n";
    s += m_settings.stretched ? "#! SET kerneltype stretched-gaussian\n" : "#! SET kerneltype gaussian\n";
    for (int c : m_biased)
        if (m_cvs[c].periodic)
            s += fmt::format("#! SET min_{0} -pi\n#! SET max_{0} pi\n", m_cvs[c].name);
    return s;
}

/* PLUMED MetaD::writeGaussian: the height column is h gamma/(gamma - 1) for WT (so that plumed sum_hills
 * without --negbias gives F directly), biasf is gamma, or -1 without WT. */
std::string CVMetadynamics::hillLine(const Hill& hill) const
{
    std::string s = fmt::format("{:>23.16g}", hill.time_ps);
    for (std::size_t k = 0; k < m_biased.size(); ++k)
        s += fmt::format(" {:>23.16g}", ColVar::toPlumed(m_cvs[m_biased[k]], hill.center[k]));
    for (std::size_t k = 0; k < m_biased.size(); ++k)
        s += fmt::format(" {:>23.16g}", ColVar::toPlumed(m_cvs[m_biased[k]], hill.sigma[k]));
    const double gamma = m_settings.biasfactor;
    const double h = wellTempered() ? ehToKjmol(hill.height) * gamma / (gamma - 1.0) : ehToKjmol(hill.height);
    s += fmt::format(" {:>23.16g} {:>23.16g}\n", h, wellTempered() ? gamma : -1.0);
    return s;
}

/* Claude Generated (Dec 2026): reads PLUMED-format HILLS (several "#! FIELDS" blocks allowed, as after a
 * PLUMED restart). Required columns: time, the biased CV names, sigma_<name>, height; optional biasf. */
bool CVMetadynamics::readHills(const std::string& filename, int& n_read, std::string& error)
{
    n_read = 0;
    std::ifstream in(filename);
    if (!in) {
        error = "cannot open hills file '" + filename + "'";
        return false;
    }
    std::map<std::string, int> col;
    std::size_t ncol = 0;
    std::string kernel = "gaussian"; // PLUMED: a file without kerneltype holds plain Gaussians
    std::string line;
    int lineno = 0;
    while (std::getline(in, line)) {
        ++lineno;
        std::istringstream ls(line);
        std::vector<std::string> tok;
        for (std::string t; ls >> t;)
            tok.push_back(t);
        if (tok.empty())
            continue;
        if (tok[0] == "#!") {
            if (tok.size() > 1 && tok[1] == "FIELDS") {
                col.clear();
                for (std::size_t i = 2; i < tok.size(); ++i)
                    col[tok[i]] = static_cast<int>(i - 2);
                ncol = tok.size() - 2;
                kernel = "gaussian";
                std::vector<std::string> need = { "time", "height" };
                for (int c : m_biased) {
                    need.push_back(m_cvs[c].name);
                    need.push_back("sigma_" + m_cvs[c].name);
                }
                for (const auto& n : need)
                    if (!col.count(n)) {
                        error = fmt::format("{}:{}: column '{}' missing (the biased CVs of the cv file must match the hills file)", filename, lineno, n);
                        return false;
                    }
                if (ncol != need.size() + (col.count("biasf") ? 1 : 0)) {
                    error = fmt::format("{}:{}: the hills file has other or more CVs than the biased CVs of the cv file", filename, lineno);
                    return false;
                }
            } else if (tok.size() > 3 && tok[1] == "SET" && tok[2] == "kerneltype")
                kernel = tok[3];
            continue;
        }
        if (tok[0][0] == '#')
            continue;
        if (col.empty()) {
            error = fmt::format("{}:{}: data before the '#! FIELDS' line", filename, lineno);
            return false;
        }
        if (tok.size() != ncol) {
            error = fmt::format("{}:{}: {} columns, '#! FIELDS' announced {}", filename, lineno, tok.size(), ncol);
            return false;
        }
        const bool file_stretched = kernel == "stretched-gaussian";
        if (!file_stretched && kernel != "gaussian") {
            error = fmt::format("{}: kerneltype '{}' not supported (stretched-gaussian | gaussian)", filename, kernel);
            return false;
        }
        if (file_stretched != m_settings.stretched) {
            error = fmt::format("{}: kerneltype '{}' differs from -cvmtd_kernel {}", filename, kernel,
                m_settings.stretched ? "stretched" : "gaussian");
            return false;
        }
        std::vector<double> v(ncol);
        try {
            for (std::size_t i = 0; i < ncol; ++i)
                v[i] = std::stod(tok[i]);
        } catch (const std::exception&) {
            error = fmt::format("{}:{}: not a number", filename, lineno);
            return false;
        }
        Hill h;
        h.time_ps = v[col["time"]];
        for (int c : m_biased) {
            const ColVar::CV& cv = m_cvs[c];
            double center = ColVar::fromPlumed(cv, v[col[cv.name]]);
            h.center.push_back(cv.periodic ? ColVar::wrapPi(center) : center);
            h.sigma.push_back(ColVar::fromPlumed(cv, v[col["sigma_" + cv.name]]));
            if (h.sigma.back() <= 0.0) {
                error = fmt::format("{}:{}: sigma <= 0", filename, lineno);
                return false;
            }
        }
        double height = v[col["height"]];
        const double gamma = col.count("biasf") ? v[col["biasf"]] : -1.0;
        if (gamma > 1.0)
            height *= (gamma - 1.0) / gamma;
        h.height = kjmolToEh(height);
        m_hills.push_back(h);
        ++n_read;
    }
    return true;
}

/* Claude Generated (Dec 2026): F(s) = -V(s) (standard) or -(gamma/(gamma - 1)) V(s) (well-tempered), on a
 * grid over [-pi, pi) for a periodic CV, else over the hill centres +- 4 sigma; shifted to F_min = 0. */
bool CVMetadynamics::writeFes(const std::string& filename, int bins, std::string& error) const
{
    const std::size_t d = m_biased.size();
    if (d < 1 || d > 2) {
        error = fmt::format("FES output needs 1 or 2 biased CVs ({} here)", d);
        return false;
    }
    if (m_hills.empty()) {
        error = "no hills, no FES";
        return false;
    }
    if (bins <= 0)
        bins = d == 1 ? 200 : 100;
    std::vector<std::vector<double>> axis(d);
    for (std::size_t k = 0; k < d; ++k) {
        const ColVar::CV& cv = m_cvs[m_biased[k]];
        double lo, hi;
        int n = bins;
        if (cv.periodic) {
            lo = -CurcumaUnit::Constants::PI;
            hi = CurcumaUnit::Constants::PI;
        } else {
            lo = std::numeric_limits<double>::max();
            hi = -lo;
            for (const Hill& h : m_hills) {
                lo = std::min(lo, h.center[k] - 4.0 * h.sigma[k]);
                hi = std::max(hi, h.center[k] + 4.0 * h.sigma[k]);
            }
            n = bins + 1; // include both ends
        }
        const double step = (hi - lo) / bins;
        for (int i = 0; i < n; ++i)
            axis[k].push_back(lo + i * step);
    }
    const double fac = wellTempered() ? m_settings.biasfactor / (m_settings.biasfactor - 1.0) : 1.0;
    std::vector<std::vector<double>> pts;
    std::vector<double> F;
    if (d == 1) {
        for (double x : axis[0]) {
            pts.push_back({ x });
            F.push_back(-fac * hillBias({ x }, nullptr));
        }
    } else {
        for (double x : axis[0])
            for (double y : axis[1]) {
                pts.push_back({ x, y });
                F.push_back(-fac * hillBias({ x, y }, nullptr));
            }
    }
    const double fmin = *std::min_element(F.begin(), F.end());
    std::ofstream out(filename);
    if (!out) {
        error = "cannot write '" + filename + "'";
        return false;
    }
    out << fmt::format("# CV metadynamics free energy from {} hills, F = -{:.6f} V (shifted to F_min = 0), {} kernel\n",
        m_hills.size(), fac, m_settings.stretched ? "stretched" : "gaussian");
    std::string head;
    for (int c : m_biased)
        head += m_cvs[c].name + "_" + m_cvs[c].unit + ",";
    out << head << "F_kJmol,F_kcalmol\n";
    for (std::size_t i = 0; i < F.size(); ++i) {
        std::string row;
        for (std::size_t k = 0; k < d; ++k)
            row += fmt::format("{:.8f},", pts[i][k] * m_cvs[m_biased[k]].to_user);
        const double f = ehToKjmol(F[i] - fmin);
        row += fmt::format("{:.6f},{:.6f}\n", f, CurcumaUnit::Energy::kjmol_to_kcalmol(f));
        out << row;
    }
    return true;
}

std::string CVMetadynamics::summary() const
{
    std::string s;
    for (const auto& cv : m_cvs) {
        std::string terms;
        for (const auto& t : cv.terms) {
            if (!terms.empty())
                terms += " + ";
            if (t.type == ColVar::TermType::Rmsd) {
                terms += fmt::format("{}*rmsd({}, {} atoms)", t.coeff, t.reference->file,
                    t.reference->atoms.empty() ? std::string("all") : std::to_string(t.reference->atoms.size()));
                continue;
            }
            if (t.type == ColVar::TermType::PathS || t.type == ColVar::TermType::PathZ) {
                terms += fmt::format("{}*path_{}({} frames, lambda {:.6g} 1/A^2, {} atoms)", t.coeff,
                    t.type == ColVar::TermType::PathS ? "s" : "z", t.path->frames(), t.path->lambda(),
                    t.path->atoms().empty() ? std::string("all") : std::to_string(t.path->atoms().size()));
                continue;
            }
            const int na = t.type == ColVar::TermType::Distance ? 2 : 4;
            std::string atoms;
            for (int a = 0; a < na; ++a)
                atoms += (a ? "," : "") + std::to_string(t.atoms[a] + 1);
            terms += fmt::format("{}*{}({})", t.coeff, t.type == ColVar::TermType::Distance ? "d" : "phi", atoms);
        }
        s += fmt::format("  CV {}: {} [{}]{}{}\n", cv.name, terms, cv.unit, cv.periodic ? ", periodic" : "",
            cv.biased ? fmt::format(", biased, sigma = {:.6g} {}", cv.sigma * cv.to_user, cv.unit) : ", not biased");
    }
    for (const auto& w : m_walls) {
        const auto& cv = m_cvs[w.cv];
        const char* type = w.type == WallType::Upper ? "upper" : (w.type == WallType::Lower ? "lower" : "harmonic");
        s += fmt::format("  wall {} on {}: at {:.6g} {}, kappa {:.6g} kJ/mol/{}^{}\n", type, cv.name, w.at * cv.to_user,
            cv.unit, ehToKjmol(w.kappa) / std::pow(cv.to_user, w.exponent), cv.unit, w.exponent);
    }
    s += fmt::format("  hills: W0 = {} kJ/mol every {} steps, {} kernel", m_settings.height_kjmol, m_settings.pace,
        m_settings.stretched ? "stretched (PLUMED)" : "plain Gaussian");
    if (wellTempered())
        s += fmt::format(", well-tempered: gamma = {}, T = {} K, kB dT = {:.4f} kJ/mol", m_settings.biasfactor,
            m_settings.temperature, ehToKjmol(kTDelta()));
    else
        s += ", standard (not well-tempered)";
    return s + "\n";
}
