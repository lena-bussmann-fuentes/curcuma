#!/bin/bash
# Test: native CV metadynamics in SimpleMD (-cvmtd_file), docs/CV_METADYNAMICS.md
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026)
#
# The CV and bias gradients are checked in test_cv_mtd (C++); this test runs the MD (butane, GFN-FF):
#   - SIGN: a harmonic wall on d(C1,C11) at 2.8 A pulls <d> below the free value, one at 4.6 A pushes it above
#     (PLUMED's force sign was reversed before Oct 30, 2026: such a test would have shown it at once)
#   - NVE with a fixed hill list (-cvmtd_pace 0 -cvmtd_hills_in): Epot + Ekin + V is conserved far better
#     than Epot + Ekin (force = -dV/dR in sign and size)
#   - files: COLVAR/HILLS in PLUMED format, WT height column h gamma/(gamma-1), fes.csv
#   - -cvmtd_file with -mtd (PLUMED) is refused

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="simplemd - 18: native CV metadynamics (cvmtd)"
TEST_DIR="$SCRIPT_DIR"

run_md() { # dir, extra args
    local dir=$1; shift
    rm -rf "$dir"; mkdir -p "$dir"; cp input.xyz "$dir/"
    (cd "$dir" && $CURCUMA -md input.xyz -method gfnff -md.temperature 300 -threads 1 -no_bmt "$@" > md.log 2>&1; echo $? > rc.txt)
}

wall_json() { # at (Angstrom)
    echo "{\"cvs\":[{\"name\":\"d14\",\"type\":\"distance\",\"atoms\":[1,11],\"bias\":false}],\"walls\":[{\"cv\":\"d14\",\"type\":\"harmonic\",\"at\":$1,\"kappa\":200}]}"
}

main() {
    test_header "$TEST_NAME"
    cd "$TEST_DIR"

    # --- SIGN ---
    wall_json 2.8 > cv_low.json
    wall_json 4.6 > cv_high.json
    echo '{"cvs":[{"name":"d14","type":"distance","atoms":[1,11],"bias":false}]}' > cv_free.json
    for v in low high free; do
        run_md run_$v -md.max_time 3000 -md.time_step 1 -md.seed 3 -cvmtd_file ../cv_$v.json -cvmtd_pace 0
        assert_equals "0" "$(cat run_$v/rc.txt)" "MD with wall '$v' exits cleanly"
    done
    local means
    means=$(python3 - <<'PY'
import glob
def mean(v):
    f = glob.glob(f"run_{v}/**/input.COLVAR", recursive=True)[0]
    x = [float(l.split()[1]) * 10 for l in open(f) if not l.startswith('#') and float(l.split()[0]) > 0.5]
    return sum(x) / len(x)
lo, fr, hi = mean('low'), mean('free'), mean('high')
print(f"{lo:.3f} {fr:.3f} {hi:.3f}", "ok" if lo < fr - 0.1 and hi > fr + 0.3 else "wrong")
PY
)
    echo "<d14> low/free/high [A]: $means"
    assert_equals "ok" "$(echo "$means" | awk '{print $4}')" "a harmonic wall pulls <d> toward its target (bias sign)"

    # --- deposit hills (WT), then NVE with these hills fixed ---
    echo '{"cvs":[{"name":"tor","type":"dihedral","atoms":[1,5,8,11],"sigma":0.25}]}' > cv_tor.json
    run_md run_wt -md.max_time 3000 -md.time_step 1 -md.seed 5 -cvmtd_file ../cv_tor.json -cvmtd_height 1.2 -cvmtd_pace 25 -cvmtd_biasfactor 10
    assert_equals "0" "$(cat run_wt/rc.txt)" "WT-MTD run exits cleanly"
    local hills colvar fes
    hills=$(find run_wt -name input.HILLS | head -1)
    colvar=$(find run_wt -name input.COLVAR | head -1)
    fes=$(find run_wt -name input.fes.csv | head -1)
    assert_string_in_file "#! FIELDS time tor sigma_tor height biasf" "$hills" "HILLS header in PLUMED format"
    assert_string_in_file "#! SET kerneltype stretched-gaussian" "$hills" "HILLS kernel type"
    assert_string_in_file "#! FIELDS time tor metad.bias md.epot md.ekin" "$colvar" "COLVAR header"
    assert_equals "120" "$(grep -vc '^#' "$hills")" "120 hills in 3 ps at pace 25"
    assert_equals "1.333333333333333" "$(grep -v '^#' "$hills" | head -1 | awk '{print $4}')" "first WT height column = 1.2 * 10/9 kJ/mol"
    assert_file_exists "$fes" "fes.csv written"

    cp "$hills" start.HILLS
    run_md run_nve -md.max_time 2000 -md.time_step 0.5 -md.thermostat none -md.seed 7 -cvmtd_file ../cv_tor.json -cvmtd_pace 0 \
        -cvmtd_hills_in ../start.HILLS -cvmtd_colvar_stride 1
    assert_equals "0" "$(cat run_nve/rc.txt)" "NVE with fixed hills exits cleanly"
    assert_string_in_file "120 hills read" "run_nve/md.log" "hills of cvmtd_hills_in read"
    local cons
    cons=$(python3 - "$(find run_nve -name input.COLVAR | head -1)" <<'PY'
import sys, statistics as st
rows = [list(map(float, l.split())) for l in open(sys.argv[1]) if not l.startswith('#')]
E = [r[3] + r[4] for r in rows]; EV = [r[2] + r[3] + r[4] for r in rows]; V = [r[2] for r in rows]
s, sv = st.pstdev(E), st.pstdev(EV)
print(f"{s:.4f} {sv:.4f} {max(V)-min(V):.2f}", "ok" if sv < 0.2 and sv < 0.25 * s and max(V) - min(V) > 1.0 else "bad")
PY
)
    echo "std(Epot+Ekin) std(Epot+Ekin+V) range(V) [kJ/mol]: $cons"
    assert_equals "ok" "$(echo "$cons" | awk '{print $4}')" "NVE: Epot + Ekin + V conserved (bias force consistent with bias energy)"

    # --- refused combination ---
    run_md run_bad -md.max_time 10 -cvmtd_file ../cv_tor.json -mtd true
    assert_string_in_file "exclude each other" "run_bad/md.log" "-cvmtd_file with -mtd is refused"

    print_test_summary
}

main "$@"
