/*
 * <Native CV metadynamics (standard and well-tempered) for SimpleMD (cvmtd).>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * Claude Generated (Dec 2026): AI-generated, machine-tested only; human production testing pending.
 *
 * Metadynamics (Laio and Parrinello, PNAS 99, 12562 (2002)) adds Gaussian hills on a few collective
 * variables s = (s_1..s_d) at the walker's position every `pace` steps:
 *
 *     V(s, t) = sum_hills h_n exp( -1/2 sum_k (s_k - c_nk)^2 / sigma_k^2 )
 *
 * Well-tempered (Barducci, Bussi, Parrinello, PRL 100, 020603 (2008)): h_n = W0 exp(-V(c_n)/(kB dT)),
 * dT = (gamma - 1) T with the bias factor gamma; then F(s) = -(gamma/(gamma - 1)) V(s, t -> inf).
 * Standard MTD (gamma <= 1): constant h, F(s) ~ -V(s).
 *
 * Kernel: PLUMED (>= 2.8) cuts the Gaussian at dp2 = 1/2 sum_k (ds_k/sigma_k)^2 = 6.25 and stretches it
 * so it reaches zero there: h (A e^{-dp2} + B), A = 1/(1 - e^{-6.25}), B = -e^{-6.25} A ("stretched",
 * default, identical to PLUMED's METAD); "gaussian" is the plain, uncut kernel.
 *
 * The bias force on the atoms follows from the chain rule, -dV/dR = -sum_k dV/ds_k ds_k/dR; SimpleMD adds
 * +dV/dR to its GRADIENT (it integrates v -= dt g/m). The PLUMED interface had exactly this sign wrong
 * before Oct 30, 2026: the sign test in test_cases/cli/simplemd/18_cv_mtd guards it.
 *
 * Units inside: R in Angstrom, s in Angstrom or rad, energies in Eh, gradient in Eh/Angstrom (SimpleMD).
 * Files COLVAR/HILLS are in PLUMED units (time ps, nm, rad, kJ/mol) so plumed sum_hills reads them.
 * Docs: docs/CV_METADYNAMICS.md
 */

#pragma once

#include "collective_variables.h"

#include <string>
#include <vector>

class CVMetadynamics {
public:
    struct Hill {
        std::vector<double> center; ///< one entry per biased CV, internal units
        std::vector<double> sigma; ///< same
        double height = 0.0; ///< actual height [Eh] (HILLS stores h gamma/(gamma-1) for WT, as PLUMED)
        double time_ps = 0.0;
    };
    enum class WallType { Upper,
        Lower,
        Harmonic };
    /// PLUMED UPPER_WALLS/LOWER_WALLS (EPS 1, OFFSET 0): kappa (s - at)^exp beyond `at`; RESTRAINT: kappa/2 (s - at)^2.
    struct Wall {
        int cv = -1; ///< index into cvs()
        WallType type = WallType::Harmonic;
        double at = 0.0; ///< internal units
        double kappa = 0.0; ///< Eh / (internal unit)^exponent
        double exponent = 2.0;
    };
    struct Settings {
        double height_kjmol = 1.0; ///< W0
        int pace = 100; ///< deposit every pace steps; 0 = never (fixed bias: walls and/or hills read from a file)
        double biasfactor = 0.0; ///< gamma > 1: well-tempered; <= 1: standard metadynamics
        double temperature = 298.15; ///< T of the well-tempered damping [K]
        bool stretched = true; ///< PLUMED's stretched, truncated Gaussian (true) or the plain one
    };

    /// Read CVs and walls from the cv file (json), see docs/CV_METADYNAMICS.md. ctx gives the molecule
    /// (atom count, elements for rmsd/path terms) and the directory relative file names start from.
    bool setup(const json& cvfile, ColVar::ParseContext& ctx, const Settings& settings, std::string& error);
    /// Same for distance/dihedral CVs only (no molecule needed).
    bool setup(const json& cvfile, int natoms, const Settings& settings, std::string& error);

    /// Total bias V_hills + V_walls [Eh] at R and its gradient dV/dR [Eh/Angstrom]; stores s for deposit() and COLVAR.
    double evaluate(const Geometry& R, Geometry& grad);

    /// Hill sum at the biased-CV values s (one entry per biased CV); dVds (optional) gets dV/ds.
    double hillBias(const std::vector<double>& s, std::vector<double>* dVds) const;
    /// Wall sum at the values of ALL CVs; dVds (optional, size cvs().size()) gets dV/ds added.
    double wallBias(const std::vector<double>& s_all, std::vector<double>* dVds) const;
    /// Height of a hill deposited at s: W0 (standard) or W0 exp(-V(s)/(kB dT)) (well-tempered) [Eh].
    double depositionHeight(const std::vector<double>& s) const;

    /// True after the step `step` (counted from 1) if a hill is due.
    bool depositDue(int step) const { return m_settings.pace > 0 && step > 0 && step % m_settings.pace == 0; }
    /// Deposit a hill at the CV values of the last evaluate(); returns it (for the HILLS line).
    const Hill& deposit(double time_ps);
    void addHill(const Hill& hill) { m_hills.push_back(hill); }

    const std::vector<ColVar::CV>& cvs() const { return m_cvs; }
    const std::vector<int>& biased() const { return m_biased; }
    const std::vector<Wall>& walls() const { return m_walls; }
    const std::vector<Hill>& hills() const { return m_hills; }
    const std::vector<double>& values() const { return m_s; }
    std::vector<double> biasedValues() const;
    double lastHillBias() const { return m_v_hills; }
    double lastWallBias() const { return m_v_walls; }
    const Settings& settings() const { return m_settings; }
    bool wellTempered() const { return m_settings.biasfactor > 1.0; }
    /// kB dT = kB T (gamma - 1) [Eh]; 0 for standard metadynamics.
    double kTDelta() const;

    // PLUMED-format text (time in ps, CVs in nm/rad, energies in kJ/mol)
    std::string colvarHeader() const;
    std::string colvarLine(double time_ps, double epot_eh, double ekin_eh) const;
    std::string hillsHeader() const;
    std::string hillLine(const Hill& hill) const;
    /// Append the hills of a PLUMED-format HILLS file (this code's or PLUMED's) for the same biased CVs.
    bool readHills(const std::string& filename, int& n_read, std::string& error);
    /// F(s) from the hills on a grid (1 or 2 biased CVs), F_min = 0; bins <= 0: 200 (1D) or 100 x 100 (2D).
    bool writeFes(const std::string& filename, int bins, std::string& error) const;
    /// Multi-line description for the log.
    std::string summary() const;

private:
    std::vector<ColVar::CV> m_cvs;
    std::vector<int> m_biased; ///< indices of the biased CVs in m_cvs (the hill dimensions)
    std::vector<Wall> m_walls;
    std::vector<Hill> m_hills;
    Settings m_settings;
    double m_height0 = 0.0; ///< W0 [Eh]
    std::vector<double> m_s; ///< all CV values at the last evaluate()
    double m_v_hills = 0.0, m_v_walls = 0.0;
};
