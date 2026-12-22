/*
 * <Native CV metadynamics (SimpleMD cvmtd): CVs, gradients, kernel, well-tempered height, HILLS I/O.>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026): AI-generated, machine-tested.
 *
 * Checks (docs/CV_METADYNAMICS.md, PLAN tests 1 and parts of 4):
 *  1. ds/dR of distance, dihedral and combination vs central finite differences (rel. < 1e-6), also
 *     for a dihedral near +-180 deg (periodic wrap).
 *  2. ColVar::dihedral is bit-identical to SimpleMD::dihedralAngle (umbrella_cv) and has its sign.
 *  3. dV/dR of the whole bias (hills + walls, both kernels, a hill across the +-pi seam) vs central FD.
 *  4. Stretched kernel = PLUMED's formula: V(centre) = h, h (A e^-dp2 + B) inside, 0 beyond dp2 = 6.25.
 *  5. Well-tempered height h = W0 exp(-V/(kB (gamma-1) T)).
 *  6. HILLS written and read back give the same bias (WT rescaling, nm <-> Angstrom); a PLUMED HILLS
 *     snippet (periodic CV, '#! SET min/max') is read.
 *  7. FES = -gamma/(gamma-1) V, shifted to zero.
 *  8. Parser rejections.
 */
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <sstream>

#include "src/capabilities/colvar/cv_metadynamics.h"
#include "src/capabilities/simplemd.h"
#include "src/core/units.h"

namespace {
int failures = 0;
void check(bool ok, const std::string& what)
{
    std::cout << (ok ? "  PASS " : "  FAIL ") << what << std::endl;
    if (!ok)
        ++failures;
}

const double PI = CurcumaUnit::Constants::PI;

Geometry randomGeometry(std::mt19937& rng, int n)
{
    std::uniform_real_distribution<double> U(-1.8, 1.8);
    Geometry R(n, 3);
    for (int a = 0; a < n; ++a)
        for (int c = 0; c < 3; ++c)
            R(a, c) = U(rng);
    return R;
}

// max |analytic - FD| / max |analytic| for a scalar function of R with analytic gradient
double fdError(const std::function<double(const Geometry&, Geometry*)>& f, const Geometry& R)
{
    Geometry g;
    f(R, &g);
    const double h = 1e-5;
    double err = 0.0;
    for (int a = 0; a < R.rows(); ++a)
        for (int c = 0; c < 3; ++c) {
            Geometry Rp = R, Rm = R;
            Rp(a, c) += h;
            Rm(a, c) -= h;
            const double fd = (f(Rp, nullptr) - f(Rm, nullptr)) / (2 * h);
            err = std::max(err, std::abs(fd - g(a, c)));
        }
    return err / std::max(g.cwiseAbs().maxCoeff(), 1e-12);
}

json cvFile(const std::string& text) { return json::parse(text); }
}

int main()
{
    std::mt19937 rng(7);
    std::string err;

    std::cout << "1. CV gradients vs central finite differences" << std::endl;
    {
        const char* defs[] = {
            R"({"name":"d","type":"distance","atoms":[1,5],"sigma":0.1})",
            R"({"name":"t","type":"dihedral","atoms":[2,1,4,6],"sigma":0.1})",
            R"({"name":"h","type":"combination","sigma":0.1,"terms":[
                 {"type":"dihedral","atoms":[1,2,3,4],"coeff":1.0},
                 {"type":"dihedral","atoms":[2,3,4,5],"coeff":1.0},
                 {"type":"dihedral","atoms":[3,4,5,6],"coeff":-0.5}]})",
            R"({"name":"s","type":"combination","sigma":0.1,"unit":"nm","terms":[
                 {"type":"distance","atoms":[1,2],"coeff":1.0},{"type":"distance","atoms":[1,3],"coeff":-2.0}]})"
        };
        for (const char* d : defs) {
            ColVar::CV cv;
            check(ColVar::parse(json::parse(d), 6, cv, err), std::string("parse ") + d + " " + err);
            double worst = 0.0;
            for (int trial = 0; trial < 8; ++trial) {
                const Geometry R = randomGeometry(rng, 6);
                worst = std::max(worst, fdError([&](const Geometry& X, Geometry* g) { return ColVar::value(cv, X, g); }, R));
            }
            std::cout << "    " << cv.name << ": max rel. error " << worst << std::endl;
            check(worst < 1e-6, "CV '" + cv.name + "' gradient == FD (rel. < 1e-6)");
        }
        // periodic flag
        ColVar::CV t, h;
        ColVar::parse(json::parse(defs[1]), 6, t, err);
        ColVar::parse(json::parse(defs[2]), 6, h, err);
        check(t.periodic && !h.periodic, "single dihedral periodic, combination of dihedrals not");
    }

    std::cout << "2. dihedral == SimpleMD::dihedralAngle, sign convention" << std::endl;
    {
        double maxdiff = 0.0;
        for (int trial = 0; trial < 20; ++trial) {
            const Geometry R = randomGeometry(rng, 4);
            Eigen::Matrix<double, 4, 3> d1, d2;
            const double a = ColVar::dihedral(R, 0, 1, 2, 3, &d1);
            const double b = SimpleMD::dihedralAngle(R, 0, 1, 2, 3, &d2);
            maxdiff = std::max({ maxdiff, std::abs(a - b), (d1 - d2).cwiseAbs().maxCoeff() });
        }
        check(maxdiff == 0.0, "ColVar::dihedral bit-identical to SimpleMD::dihedralAngle (umbrella_cv)");
        // j at origin, k on +z, i on +x, l rotated by 60 deg about +z: |phi| = 60 deg; the sign is the one of
        // umbrella_cv, whose convention test_umbrella_q checks against gfnff_geometry.h
        Geometry R(4, 3);
        R << 1, 0, 0, 0, 0, 0, 0, 0, 1.5, std::cos(PI / 3), std::sin(PI / 3), 1.5;
        const double phi = ColVar::dihedral(R, 0, 1, 2, 3, nullptr);
        const double ref = SimpleMD::dihedralAngle(R, 0, 1, 2, 3, nullptr);
        std::cout << "    hand-built: phi = " << phi * 180 / PI << " deg" << std::endl;
        check(std::abs(std::abs(phi) - PI / 3) < 1e-12 && phi == ref, "hand-built dihedral |phi| = 60 deg, same sign as umbrella_cv");
    }

    std::cout << "3. bias gradient dV/dR (hills + walls) vs FD" << std::endl;
    for (bool stretched : { true, false }) {
        CVMetadynamics m;
        CVMetadynamics::Settings st;
        st.pace = 1;
        st.stretched = stretched;
        st.biasfactor = 10.0;
        st.temperature = 300.0;
        st.height_kjmol = 2.0;
        const json f = cvFile(R"({"cvs":[
            {"name":"t","type":"dihedral","atoms":[1,2,3,4],"sigma":0.6},
            {"name":"d","type":"distance","atoms":[1,6],"sigma":0.5,"unit":"A"},
            {"name":"p","type":"dihedral","atoms":[2,3,4,5],"bias":false}],
           "walls":[{"cv":"d","type":"upper","at":1.0,"kappa":40,"exp":2},
                    {"cv":"p","type":"harmonic","at":170,"kappa":3},
                    {"cv":"t","type":"lower","at":-10,"kappa":5,"exp":4}]})");
        check(m.setup(f, 6, st, err), "setup " + err);
        Geometry R = randomGeometry(rng, 6);
        Geometry g;
        m.evaluate(R, g);
        // hills around the current point and one at the other side of the +-pi seam of t
        for (int n = 0; n < 6; ++n) {
            Geometry Rn = R;
            Rn += 0.15 * randomGeometry(rng, 6);
            m.evaluate(Rn, g);
            m.deposit(n * 0.1);
        }
        std::vector<double> s0 = m.biasedValues();
        CVMetadynamics::Hill seam;
        seam.center = { ColVar::wrapPi(s0[0] + PI - 0.05), s0[1] };
        seam.sigma = { 0.6, 0.5 };
        seam.height = 0.003;
        m.addHill(seam);
        const double worst = fdError([&](const Geometry& X, Geometry* gr) {
            Geometry tmp;
            const double v = m.evaluate(X, tmp);
            if (gr)
                *gr = tmp;
            return v; },
            R);
        std::cout << "    " << (stretched ? "stretched" : "gaussian") << ": V = " << m.evaluate(R, g)
                  << " Eh (hills " << m.lastHillBias() << ", walls " << m.lastWallBias() << "), max rel. error " << worst << std::endl;
        check(m.lastHillBias() > 0.0 && m.lastWallBias() > 0.0, std::string(stretched ? "stretched" : "gaussian") + ": hills and walls both act at the test point");
        check(worst < 1e-6, std::string(stretched ? "stretched" : "gaussian") + " kernel: dV/dR == FD (rel. < 1e-6)");
        // the seam hill: a walker at -pi + 0.05 feels a hill centred at +pi - 0.05 + ... like one at distance 0.1
        CVMetadynamics one;
        one.setup(cvFile(R"({"cvs":[{"name":"t","type":"dihedral","atoms":[1,2,3,4],"sigma":0.2}]})"), 4, st, err);
        CVMetadynamics::Hill h;
        h.center = { PI - 0.05 };
        h.sigma = { 0.2 };
        h.height = 1.0;
        one.addHill(h);
        std::vector<double> dV;
        const double v1 = one.hillBias({ -PI + 0.05 }, &dV);
        h.center = { 0.0 };
        CVMetadynamics two;
        two.setup(cvFile(R"({"cvs":[{"name":"t","type":"dihedral","atoms":[1,2,3,4],"sigma":0.2}]})"), 4, st, err);
        two.addHill(h);
        std::vector<double> dV2;
        const double v2 = two.hillBias({ 0.1 }, &dV2);
        check(std::abs(v1 - v2) < 1e-14 && std::abs(dV[0] - dV2[0]) < 1e-13, "periodic CV: a hill acts across the +-180 deg seam");
    }

    std::cout << "4. stretched kernel = PLUMED formula" << std::endl;
    {
        CVMetadynamics m;
        CVMetadynamics::Settings st;
        m.setup(cvFile(R"({"cvs":[{"name":"x","type":"distance","atoms":[1,2],"sigma":0.1}]})"), 2, st, err);
        CVMetadynamics::Hill h;
        h.center = { 2.0 };
        h.sigma = { 0.1 };
        h.height = 0.5;
        m.addHill(h);
        const double A = 1.0 / (1.0 - std::exp(-6.25)), B = -std::exp(-6.25) * A;
        const double at0 = m.hillBias({ 2.0 }, nullptr);
        const double at2 = m.hillBias({ 2.2 }, nullptr); // dp2 = 2
        const double in = m.hillBias({ 2.0 + 0.1 * 3.53 }, nullptr); // dp2 = 6.23
        const double out = m.hillBias({ 2.0 + 0.1 * 3.54 }, nullptr); // dp2 = 6.2658
        check(std::abs(at0 - 0.5) < 1e-15, "V(centre) = h");
        check(std::abs(at2 - 0.5 * (A * std::exp(-2.0) + B)) < 1e-15, "V = h (A e^-dp2 + B) at dp2 = 2");
        const double dp2in = 0.5 * 3.53 * 3.53;
        std::cout << "    V(dp2 = 6.23) / h = " << in / 0.5 << std::endl;
        check(std::abs(in - 0.5 * (A * std::exp(-dp2in) + B)) < 1e-15 && in > 0.0 && in < 1e-4 * 0.5,
            "just inside the cutoff (dp2 = 6.23): h (A e^-dp2 + B), below 1e-4 h");
        check(out == 0.0, "exactly 0 beyond dp2 = 6.25");
    }

    std::cout << "5. well-tempered height" << std::endl;
    {
        CVMetadynamics m;
        CVMetadynamics::Settings st;
        st.biasfactor = 15.0;
        st.temperature = 298.15;
        st.height_kjmol = 1.2;
        m.setup(cvFile(R"({"cvs":[{"name":"x","type":"distance","atoms":[1,2],"sigma":0.1}]})"), 2, st, err);
        const double kdT = CurcumaUnit::Constants::GAS_CONSTANT_KJ_MOL_K * 298.15 * 14.0; // kJ/mol
        check(std::abs(CurcumaUnit::Energy::hartree_to_kjmol(m.kTDelta()) - kdT) < 1e-10, "kB dT = R T (gamma - 1)");
        Geometry R(2, 3);
        R << 0, 0, 0, 1.5, 0, 0;
        Geometry g;
        m.evaluate(R, g);
        const auto h1 = m.deposit(0.0);
        m.evaluate(R, g);
        const auto h2 = m.deposit(0.1);
        const double W0 = CurcumaUnit::Energy::kjmol_to_hartree(1.2);
        check(std::abs(h1.height - W0) < 1e-18, "first hill has W0");
        check(std::abs(h2.height - W0 * std::exp(-W0 / m.kTDelta())) < 1e-18, "second hill on top: W0 exp(-V/(kB dT))");
    }

    std::cout << "6. HILLS round trip and a PLUMED HILLS file" << std::endl;
    {
        CVMetadynamics::Settings st;
        st.biasfactor = 8.0;
        st.temperature = 300.0;
        const json f = cvFile(R"({"cvs":[{"name":"t","type":"dihedral","atoms":[1,2,3,4],"sigma":5,"unit":"deg"},
                                         {"name":"d","type":"distance","atoms":[1,4],"sigma":0.02,"unit":"nm"}]})");
        CVMetadynamics a, b;
        a.setup(f, 4, st, err);
        b.setup(f, 4, st, err);
        for (int n = 0; n < 10; ++n) {
            Geometry g;
            a.evaluate(randomGeometry(rng, 4), g);
            a.deposit(0.025 * n);
        }
        const std::string file = "test_cv_mtd_roundtrip.HILLS";
        {
            std::ofstream out(file);
            out << a.hillsHeader();
            for (const auto& h : a.hills())
                out << a.hillLine(h);
        }
        int n = 0;
        check(b.readHills(file, n, err) && n == 10, "read back 10 hills " + err);
        double maxrel = 0.0;
        for (int t = 0; t < 50; ++t) {
            const std::vector<double> s = { std::uniform_real_distribution<double>(-PI, PI)(rng), std::uniform_real_distribution<double>(0.5, 4.0)(rng) };
            const double va = a.hillBias(s, nullptr), vb = b.hillBias(s, nullptr);
            maxrel = std::max(maxrel, std::abs(va - vb) / std::max(std::abs(va), 1e-300));
        }
        std::cout << "    max rel. bias difference after round trip: " << maxrel << std::endl;
        check(maxrel < 1e-13, "bias after HILLS round trip identical (rel. < 1e-13; WT height and nm conversion undone)");
        std::remove(file.c_str());

        // first lines of a PLUMED HILLS file (bundled 2.10.0-dev) (torsion, WT, gamma 60), as written by METAD
        const std::string plumed = "plumed_snippet.HILLS";
        {
            std::ofstream out(plumed);
            out << "#! FIELDS time tor sigma_tor height biasf\n#! SET multivariate false\n"
                   "#! SET kerneltype stretched-gaussian\n#! SET min_tor -pi\n#! SET max_tor pi\n"
                   "                      0      1.060700749498681                    0.1      2.033898305084746                     60\n"
                   "                  0.025      1.144173829533766                    0.1      2.014377728200027                     60\n";
        }
        CVMetadynamics p;
        CVMetadynamics::Settings sp;
        sp.biasfactor = 60.0;
        sp.temperature = 298.15;
        p.setup(cvFile(R"({"cvs":[{"name":"tor","type":"dihedral","atoms":[1,2,3,4],"sigma":0.1}]})"), 4, sp, err);
        check(p.readHills(plumed, n, err) && n == 2, "PLUMED HILLS snippet read " + err);
        check(std::abs(CurcumaUnit::Energy::hartree_to_kjmol(p.hills()[0].height) - 2.033898305084746 * 59.0 / 60.0) < 1e-12,
            "PLUMED WT height column divided by gamma/(gamma-1) (2.0339 -> 2.0 kJ/mol)");
        CVMetadynamics q;
        CVMetadynamics::Settings sq = sp;
        sq.stretched = false;
        q.setup(cvFile(R"({"cvs":[{"name":"tor","type":"dihedral","atoms":[1,2,3,4],"sigma":0.1}]})"), 4, sq, err);
        check(!q.readHills(plumed, n, err), "kernel mismatch is refused: " + err);
        std::remove(plumed.c_str());
    }

    std::cout << "7. FES" << std::endl;
    {
        CVMetadynamics m;
        CVMetadynamics::Settings st;
        st.biasfactor = 5.0;
        st.temperature = 300.0;
        m.setup(cvFile(R"({"cvs":[{"name":"t","type":"dihedral","atoms":[1,2,3,4],"sigma":0.3}]})"), 4, st, err);
        CVMetadynamics::Hill h;
        h.center = { 0.0 };
        h.sigma = { 0.3 };
        h.height = CurcumaUnit::Energy::kjmol_to_hartree(4.0);
        m.addHill(h);
        const std::string file = "test_cv_mtd.fes.csv";
        err.clear();
        check(m.writeFes(file, 360, err), "FES written " + err);
        std::ifstream in(file);
        std::string line;
        std::getline(in, line);
        std::getline(in, line);
        double fmax = 0.0, fmin = 1e9;
        int rows = 0;
        while (std::getline(in, line)) {
            std::stringstream ss(line);
            std::string x, fk;
            std::getline(ss, x, ',');
            std::getline(ss, fk, ',');
            fmax = std::max(fmax, std::stod(fk));
            fmin = std::min(fmin, std::stod(fk));
            ++rows;
        }
        std::remove(file.c_str());
        // F = -5/4 V: maximum of V = 4 kJ/mol at the hill centre is the minimum of F; F_max - F_min = 5 kJ/mol
        check(rows == 360 && std::abs(fmin) < 1e-12 && std::abs(fmax - 5.0) < 1e-5, "periodic grid of 360 points, F = -gamma/(gamma-1) V, range 5 kJ/mol");
    }

    std::cout << "8. parser rejections" << std::endl;
    {
        CVMetadynamics m;
        CVMetadynamics::Settings st;
        const char* bad[] = {
            R"({"cvs":[{"name":"x","type":"distance","atoms":[1,2]}]})", // biased without sigma
            R"({"cvs":[{"name":"x","type":"distance","atoms":[1,9],"sigma":0.1}]})", // atom out of range
            R"({"cvs":[{"name":"x","type":"distance","atoms":[2,2],"sigma":0.1}]})", // atom twice
            R"({"cvs":[{"name":"x","type":"combination","sigma":0.1,"terms":[{"type":"distance","atoms":[1,2]},{"type":"dihedral","atoms":[1,2,3,4]}]}]})", // mixed
            R"({"cvs":[{"name":"x","type":"dihedral","atoms":[1,2,3,4],"sigma":0.1,"unit":"A"}]})", // unit
            R"({"cvs":[{"name":"x","type":"distance","atoms":[1,2],"sigma":0.1},{"name":"x","type":"distance","atoms":[1,3],"sigma":0.1}]})", // name twice
            R"({"cvs":[{"name":"x","type":"distance","atoms":[1,2],"sigma":0.1}],"walls":[{"cv":"y","type":"upper","at":1,"kappa":1}]})", // unknown cv
            R"({"cvs":[{"name":"x","type":"distance","atoms":[1,2],"sigma":0.1}],"walls":[{"cv":"x","type":"upper","at":1,"kappa":-1}]})", // kappa
            R"({"cvs":[{"name":"x","type":"angle","atoms":[1,2,3],"sigma":0.1}]})", // type
            R"({"cvs":[]})",
            R"({"cvs":[{"name":"x","type":"distance","atoms":[1,2],"bias":false}]})" // pace > 0, nothing biased
        };
        for (const char* b : bad) {
            const bool ok = m.setup(json::parse(b), 4, st, err);
            check(!ok, std::string("rejected: ") + err);
        }
        st.pace = 0;
        check(m.setup(json::parse(R"({"cvs":[{"name":"x","type":"distance","atoms":[1,2],"bias":false}],
                                       "walls":[{"cv":"x","type":"harmonic","at":1.5,"kappa":100}]})"), 4, st, err),
            "walls only with pace 0 accepted");
    }

    std::cout << "9. Phase 2: rmsd, q = rmsd(P) - rmsd(M), path_s, path_z" << std::endl;
    {
        // 7 atoms (C C C C C H H), a reference, its mirror image and a 6-frame path between them
        const int n = 7;
        std::vector<int> el = { 6, 6, 6, 6, 6, 1, 1 };
        auto writeXYZ = [&](const std::string& f, const std::vector<Geometry>& frames) {
            std::ofstream out(f);
            out.precision(17);
            for (const auto& G : frames) {
                out << G.rows() << "\n\n";
                for (int a = 0; a < G.rows(); ++a)
                    out << (el[a] == 6 ? "C" : "H") << " " << G(a, 0) << " " << G(a, 1) << " " << G(a, 2) << "\n";
            }
        };
        Geometry P0 = randomGeometry(rng, n), M0 = P0;
        M0.col(2) *= -1.0; // mirror image
        std::vector<Geometry> path;
        for (int k = 0; k < 6; ++k)
            path.push_back(P0 + (M0 - P0) * (k / 5.0));
        writeXYZ("cvt_P.xyz", { P0 });
        writeXYZ("cvt_M.xyz", { M0 });
        writeXYZ("cvt_path.xyz", path);
        ColVar::ParseContext ctx;
        ctx.natoms = n;
        ctx.elements = el;
        const json f = cvFile(R"({"cvs":[
            {"name":"rp","type":"rmsd","reference":"cvt_P.xyz","atoms":"1-5","sigma":0.05},
            {"name":"q","type":"combination","sigma":0.01,"unit":"nm","terms":[
                {"type":"rmsd","reference":"cvt_P.xyz","atoms":"heavy","coeff":1},
                {"type":"rmsd","reference":"cvt_M.xyz","atoms":"heavy","coeff":-1}]},
            {"name":"s","type":"path_s","path":"cvt_path.xyz","atoms":"1-5","lambda":2.0,"sigma":0.3},
            {"name":"z","type":"path_z","path":"cvt_path.xyz","atoms":"1-5","lambda":2.0,"bias":false}],
           "walls":[{"cv":"z","type":"upper","at":0.05,"kappa":500}]})");
        CVMetadynamics m;
        CVMetadynamics::Settings st;
        st.pace = 1;
        st.biasfactor = 8.0;
        st.temperature = 300.0;
        err.clear();
        const bool setup_ok = m.setup(f, ctx, st, err);
        check(setup_ok, "Phase 2 setup " + err);
        check(ctx.paths.size() == 1, "path_s and path_z of one path share one PathCV");
        for (std::size_t c = 0; c < m.cvs().size(); ++c) {
            const auto& cv = m.cvs()[c];
            double worst = 0.0;
            for (int trial = 0; trial < 6; ++trial) {
                const Geometry R = P0 + 0.4 * randomGeometry(rng, n);
                worst = std::max(worst, fdError([&](const Geometry& X, Geometry* g) { return ColVar::value(cv, X, g); }, R));
            }
            std::cout << "    " << cv.name << ": max rel. error " << worst << std::endl;
            check(worst < 1e-6, "CV '" + cv.name + "' gradient == FD (rel. < 1e-6)");
        }
        // whole bias (hills on rp, q, s; wall on z) vs FD
        Geometry g;
        for (int k = 0; k < 5; ++k) {
            m.evaluate(P0 + 0.3 * randomGeometry(rng, n), g);
            m.deposit(k);
        }
        const Geometry R = P0 + 0.3 * randomGeometry(rng, n);
        const double worst = fdError([&](const Geometry& X, Geometry* gr) {
            Geometry tmp;
            const double v = m.evaluate(X, tmp);
            if (gr)
                *gr = tmp;
            return v; },
            R);
        std::cout << "    bias on rp, q, s + wall on z: max rel. error " << worst << " (V = " << m.evaluate(R, g) << " Eh)" << std::endl;
        check(worst < 1e-6, "Phase 2 bias dV/dR == FD (rel. < 1e-6)");

        // values: rmsd(P0) = 0, q(P0) = -rmsd(P0, M0), s at frame k = k + 1 for a large lambda, z(P0) ~ 0
        const auto& cvs = m.cvs();
        const double rpm = ColVar::value(cvs[0], M0, nullptr);
        check(std::abs(ColVar::value(cvs[0], P0, nullptr)) < 1e-10, "rmsd to its own reference = 0");
        // q over the heavy atoms (1-5, as rp): q(P) = 0 - rmsd(P, M) = -rp(M)
        check(std::abs(ColVar::value(cvs[1], P0, nullptr) + rpm) < 1e-10, "q(P) = -rmsd(P, M)");
        // rotation + translation invariance of rmsd, q, s, z
        Eigen::Matrix3d Rot = Eigen::AngleAxisd(0.7, Eigen::Vector3d(1, 2, 3).normalized()).toRotationMatrix();
        Geometry Rr = (R * Rot.transpose()).rowwise() + Eigen::RowVector3d(1.0, -2.0, 0.5);
        double maxinv = 0.0;
        for (const auto& cv : cvs)
            maxinv = std::max(maxinv, std::abs(ColVar::value(cv, R, nullptr) - ColVar::value(cv, Rr, nullptr)));
        check(maxinv < 1e-10, "rmsd, q, s, z invariant under rotation + translation");
        // s convention: PLUMED 1..N
        ColVar::ParseContext c2;
        c2.natoms = n;
        c2.elements = el;
        ColVar::CV sharp;
        ColVar::parse(json::parse(R"({"name":"s","type":"path_s","path":"cvt_path.xyz","lambda":5000,"sigma":0.1})"), c2, sharp, err);
        const double s0 = ColVar::value(sharp, path[0], nullptr), s3 = ColVar::value(sharp, path[3], nullptr), s5 = ColVar::value(sharp, path[5], nullptr);
        std::cout << "    s at frames 1, 4, 6 (lambda 5000): " << s0 << " " << s3 << " " << s5 << std::endl;
        check(std::abs(s0 - 1.0) < 1e-6 && std::abs(s3 - 4.0) < 1e-6 && std::abs(s5 - 6.0) < 1e-6, "path_s = frame number 1..N on the frames (PLUMED PATHMSD)");
        // kabschRmsd == PathCV: a 2-frame path of identical frames has z = d^2 - ln 2 / lambda
        writeXYZ("cvt_two.xyz", { P0, P0 });
        ColVar::CV z2, r2;
        ColVar::parse(json::parse(R"({"name":"z","type":"path_z","path":"cvt_two.xyz","lambda":3.0,"bias":false})"), c2, z2, err);
        ColVar::parse(json::parse(R"({"name":"r","type":"rmsd","reference":"cvt_P.xyz","bias":false})"), c2, r2, err);
        const double d = ColVar::value(r2, R, nullptr), z = ColVar::value(z2, R, nullptr);
        check(std::abs(d * d - (z + std::log(2.0) / 3.0)) < 1e-12, "rmsd term == PathCV metric (z of a doubled frame = d^2 - ln2/lambda)");
        // rejections
        const char* bad[] = {
            R"({"name":"x","type":"combination","sigma":0.1,"terms":[{"type":"rmsd","reference":"cvt_P.xyz"},{"type":"path_s","path":"cvt_path.xyz"}]})",
            R"({"name":"x","type":"rmsd","reference":"missing.xyz","sigma":0.1})",
            R"({"name":"x","type":"rmsd","reference":"cvt_P.xyz","atoms":"1-2","sigma":0.1})",
            R"({"name":"x","type":"path_s","path":"cvt_P.xyz","sigma":0.1})",
            R"({"name":"x","type":"path_z","path":"cvt_path.xyz","unit":"A","sigma":0.1})",
            R"({"name":"x","type":"path_s","path":"cvt_path.xyz","lambda":-1,"sigma":0.1})" };
        for (const char* b : bad) {
            ColVar::CV x;
            err.clear();
            const bool ok = ColVar::parse(json::parse(b), c2, x, err);
            check(!ok, std::string("rejected: ") + err);
        }
        ColVar::CV x;
        err.clear();
        const bool ok = ColVar::parse(json::parse(R"({"name":"x","type":"rmsd","reference":"cvt_P.xyz","sigma":0.1})"), n, x, err);
        check(!ok, "rmsd without molecule context rejected: " + err);
        for (const char* fn : { "cvt_P.xyz", "cvt_M.xyz", "cvt_path.xyz", "cvt_two.xyz" })
            std::remove(fn);
    }

    std::cout << (failures ? "FAILED: " + std::to_string(failures) + " check(s)" : std::string("All checks passed")) << std::endl;
    return failures ? 1 : 0;
}
