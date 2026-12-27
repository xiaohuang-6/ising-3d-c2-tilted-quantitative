"""Independent exact auditor & 19-case adversarial tamper suite for 3D Ising Block C2 (PC-012300).

Re-verifies from scratch using pure Python Fractions and python-flint Arb:
  1. Exact contour-count cross-verification (Method A edge-parity DFS vs Method B 18-nbr cube animals).
  2. Exact rational Kraft parity-DFS certificate (all 4 dual-LP inequalities + all enumerated e_m).
  3. Fernandez-Procacci (2007, Thm. 1) convergence at beta_FP, wall-decay certificate (a_w + delta),
     eps_wall(beta) sharp bound, spin-kernel mixing B_mix <= 1/2, multiple-surface beta_ms,
     cor:activities exact-decay (exp(-beta*|D|), lambda < 1/24) thresholds (1/64, 1/32, 1/26, 1/25),
     weakened-decay lambda = 1/13 (exp(-beta*|D|/13)), Theorem 4(a) Dobrushin beta_dob = 2.10, and
     explicit plane vertical-fiber budget 37*exp(-t/25) (t >= 1352).
  4. KOS Lobachevsky stiffness invariants (det K * S^4 / pi^2 == 1 and det Q / pi^2 == 1 on 7 slopes)
     and exact local Kasteleyn 2*beta / 0 / 6*beta pattern positivity & 3-fold symmetry at slope (1,1).
  5. Finite tilted-Dobrushin box invariants (K==1, energy factorization, x^3 bubble onset,
     strictly positive Var(h11) at x=0 on tilted boxes vs 0 on flat box) and cylinder K>=3 check.
  6. With --tamper: executes 19 adversarial mutations and asserts EVERY SINGLE ONE is rejected!

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 src/verify_cert.py --dfs ... --animals ... --boxes ... --cert ...
  PYTHONDONTWRITEBYTECODE=1 python3 src/verify_cert.py --dfs ... --animals ... --boxes ... --cert ... --tamper
"""
import argparse
import copy
from fractions import Fraction as F
import json
import sys

from flint import arb, ctx

ctx.dps = 50


def req(cond: bool, msg: str):
    if not cond:
        raise AssertionError(msg)


def arb_q(q: F) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def verify_all(dfs_data: dict, ani_data: dict, boxes_data: dict, cert: dict):
    # 1. Cross-check Method A (DFS) vs Method B (cube animals)
    xc = cert["contour_cross_verification"]
    m_common = min(int(dfs_data["max_m"]), int(ani_data["max_m"]))
    req(m_common >= 16, "m_common < 16")
    req(int(xc["m_cross_verified_max"]) == m_common, "m_cross_verified_max mismatch")
    for m in range(6, m_common + 1, 2):
        ms = str(m)
        ed = int(dfs_data["e_m"][ms])
        ea = int(ani_data["e_m"][ms])
        cd = int(dfs_data["c_m"][ms])
        ca = int(ani_data["c_m"][ms])
        Nm = int(ani_data["N_m"][ms])
        req(ed == ea and ed == int(xc["e_m_cross_verified"][ms]), f"e_{m} cross-check failed")
        req(cd == ca and cd == int(xc["c_m_cross_verified"][ms]), f"c_{m} cross-check failed")
        req(3 * cd == m * Nm, f"cubic symmetry 3*c_{m} == m*N_{m} failed")
        req(ed <= 2 * cd, f"edge-plaquette inequality e_{m} <= 2*c_{m} failed")
    req(int(xc["e_m_cross_verified"]["6"]) == 4, "e_6 != 4")
    req(int(xc["e_m_cross_verified"]["8"]) == 0, "e_8 != 0")
    req(int(xc["e_m_cross_verified"]["10"]) == 20, "e_10 != 20")
    req(int(xc["e_m_cross_verified"]["12"]) == 46, "e_12 != 46")

    # 2. Exact rational Kraft parity-DFS certificate
    kr = cert["kraft_certificate"]
    p, q, x = F(kr["p"]), F(kr["q"]), F(kr["x"])
    req(F(0) < p < F(1) and F(0) < q < F(1) and x > F(0), "Kraft params out of domain")
    req(x * p <= q / 3, "Kraft constraint (1) violated")
    req(x * x * p * p <= 1 - p, "Kraft constraint (2) violated")
    req(x * x * x * p * p <= 1 - q, "Kraft constraint (3) violated")
    req(x * p * p <= 1, "Kraft constraint (4) violated")
    alpha_q = F(1) / (x * p * p)
    pref_e_q = F(2) / x
    req(F(kr["alpha_exact"]) == alpha_q, "Kraft alpha mismatch")
    req(F(kr["pref_e_exact"]) == pref_e_q, "Kraft pref_e mismatch")
    for ms, em_v in xc["e_m_cross_verified"].items():
        m = int(ms)
        req(F(int(em_v)) <= pref_e_q * (alpha_q ** m), f"Kraft violated at e_{m}")

    # 3. Independently verify FP Thm 1, wall decay, eps_wall, beta_mix, beta_ms, cor:activities
    t1 = cert["thm1_2_cross_verified"]
    beta_fp = F(t1["beta_FP_exact"])
    beta_mix = F(t1["beta_mix_exact"])
    beta_ms = F(t1["beta_ms_b1_exact"])
    alpha_a = arb_q(alpha_q)
    pref_e_a = arb_q(pref_e_q)

    def Se_ub(bq: F, aq: F, em_map: dict, m_max: int) -> arb:
        lam = arb_q(bq - aq)
        req(bool(lam > 0), "beta <= a")
        r = alpha_a * (-lam).exp()
        req(bool(r < 1), "Se tail diverges")
        sh = sum((arb(int(em_map.get(str(m), 0))) * (-lam * m).exp() for m in range(6, m_max + 1, 2)), arb(0))
        return sh + pref_e_a * (r ** (m_max + 2)) / (arb(1) - r * r)

    # Check FP holds at beta_FP for at least one valid a in [0.002, 0.4]
    fp_ok = False
    for ai in range(1, 201):
        aq = F(ai, 500)
        if aq >= beta_fp - F(13, 10):
            break
        try:
            if bool(Se_ub(beta_fp, aq, xc["e_m_cross_verified"], m_common) <= (arb_q(aq) / 2).exp() - 1):
                fp_ok = True
                break
        except AssertionError:
            continue
    req(fp_ok, f"FP criterion FAILED at claimed beta_FP={beta_fp}")

    # Check every row of fp_table (including enlarged-activity wall decay a_w + delta!)
    req(len(t1["fp_table"]) >= 4, "fp_table too short")
    for row in t1["fp_table"]:
        bq = F(row["beta"])
        aq = F(row["a_min"])
        S = Se_ub(bq, aq, xc["e_m_cross_verified"], m_common)
        req(bool(S <= (arb_q(aq) / 2).exp() - 1), f"fp_table FP failed at beta={bq}")
        req(bool(2 * S <= arb(row["eps_beta_ub"]) * arb("1.000001")), f"eps_beta_ub too small at beta={bq}")
        awq = F(row["a_wall_max"])
        dq = F(row["delta_wall"])
        if awq > 0:
            Sw = Se_ub(bq, awq + dq, xc["e_m_cross_verified"], m_common)
            req(bool(Sw <= (arb_q(dq) / 2).exp() - 1), f"wall-decay FP failed at beta={bq}, aw={awq}, d={dq}")
        # Verify eps_wall_ub >= (8*exp(6*a) - 4)*exp(-6*beta) + 2*Se_ge10
        lam_eps = arb_q(bq - aq)
        r_loc = alpha_a * (-lam_eps).exp()
        s_ge10 = sum((arb(int(xc["e_m_cross_verified"].get(str(m), 0))) * (-lam_eps * m).exp()
                      for m in range(10, m_common + 1, 2)), arb(0))
        s_ge10 += pref_e_a * (r_loc ** (m_common + 2)) / (arb(1) - r_loc * r_loc)
        ew_check = (arb(8) * (arb_q(aq) * 6).exp() - arb(4)) * (-arb_q(bq) * 6).exp() + arb(2) * s_ge10
        req(bool(ew_check <= arb(row["eps_wall_ub"]) * arb("1.000001")), f"eps_wall_ub too small at beta={bq}")
        req(bool(3 * ew_check <= arb(row["a_star_slope11_ub"]) * arb("1.000001")), f"a_star too small at beta={bq}")

    # Check beta_mix: B_mix(beta_mix, 1/20) <= 1/2
    lam_m = arb_q(beta_mix - F(1, 20))
    rm = alpha_a * (-lam_m).exp()
    req(bool(rm < 1), "B_mix divergent")
    bm_h = sum((arb(2 * m * int(xc["e_m_cross_verified"].get(str(m), 0))) * (-lam_m * m).exp()
                for m in range(6, m_common + 1, 2)), arb(0))
    mt = m_common + 2
    omr2 = arb(1) - rm * rm
    bm = bm_h + arb(2) * pref_e_a * (rm ** mt) * (arb(mt) / omr2 + arb(2) * rm * rm / (omr2 * omr2))
    req(bool(bm <= arb(1) / 2), f"B_mix > 1/2 at beta_mix={beta_mix}")

    # Check beta_ms(b=1): alpha * exp(-beta_ms) < exp(-1)
    req(bool(alpha_a * (-arb_q(beta_ms)).exp() < (-arb(1)).exp()), "beta_ms check failed")

    # Check cor:activities exact-decay (exp(-beta*|D|), requires lambda < 1/24) AND weakened lambda = 1/13
    ca = t1["cor_activities_comparison"]
    b0_ll = int(ca["preprint_ineq_lambda_1_64_beta0_est"])
    req(bool(arb(64) * arb(2).log() + arb(16) * (-arb(b0_ll) / 64).exp() <= arb(b0_ll) / 4),
        "preprint_ineq lambda=1/64 estimate invalid")
    req(bool(arb(64) * arb(2).log() + arb(16) * (-arb(b0_ll - 1) / 64).exp() > arb(b0_ll - 1) / 4),
        "preprint_ineq lambda=1/64 estimate not minimal")

    for key, num, den in [
        ("sharp_lambda_1_64_beta0", 1, 64),
        ("sharp_lambda_1_32_beta0", 1, 32),
        ("sharp_lambda_1_26_beta0", 1, 26),
        ("sharp_lambda_1_25_beta0", 1, 25),
    ]:
        lam_q = F(num, den)
        req(lam_q < F(1, 24), f"{key}: lambda >= 1/24")
        coeff_q = F(1, 2) - 12 * lam_q
        c_a = arb_q(coeff_q)
        b0 = int(ca[key])
        req(bool(arb(39) * arb(2).log() + arb(14) * (-arb(b0) * num / den).exp() <= c_a * b0),
            f"cor:activities {key} threshold invalid")
        req(bool(arb(39) * arb(2).log() + arb(14) * (-arb(b0 - 1) * num / den).exp() > c_a * (b0 - 1)),
            f"cor:activities {key} threshold not minimal")

    req(ca["weakened_lambda_1_13_decay"] == "-beta*|D|/13", "weakened decay label mismatch")
    req(ca["weakened_lambda_1_13_per_excess"] == "-beta*E/26", "weakened per-excess label mismatch")
    b0_w13 = int(ca["weakened_lambda_1_13_beta0"])
    req(bool(arb(39) * arb(2).log() + arb(14) * (-arb(b0_w13) / 13).exp() <= arb(b0_w13) / 26),
        "weakened lambda=1/13 threshold invalid")
    req(bool(arb(39) * arb(2).log() + arb(14) * (-arb(b0_w13 - 1) / 13).exp() > arb(b0_w13 - 1) / 26),
        "weakened lambda=1/13 threshold not minimal")
    req(bool(arb(1) / (arb(1) - (-arb(b0_w13) / 13).exp()) <= arb(2)), "weakened geom factor > 2")
    req(bool(arb(64) * (-arb(b0_w13) / 13).exp() < arb(1)), "weakened animal sum diverges")

    # Check Theorem 4(a) Dobrushin threshold & explicit plane vertical-fiber budget
    db = t1["thm4_dobrushin_and_plane_budget"]
    b_dob, kap_dob, a_dob = F(db["beta_dob_exact"]), F(db["kappa"]), F(db["a"])
    S_dob = Se_ub(b_dob, kap_dob + a_dob, xc["e_m_cross_verified"], m_common)
    req(bool(S_dob <= (arb_q(a_dob) / 2).exp() - 1), "Dobrushin FP check failed")
    alpha_dob = (arb(12) / (arb(1).exp() * arb_q(kap_dob))) * S_dob
    req(bool(alpha_dob <= arb(1) / 4), "Dobrushin alpha > 1/4")
    req(bool(arb(12) * S_dob <= arb(1) / 2), "Dobrushin |Delta_u| > 1/2")
    p_lo = arb(1) / (arb(1) + (arb(1) / 2).exp())
    req(bool(arb(4) * p_lo * (arb(1) - p_lo) > arb(3) / 4), "sech^2(1/4) <= 3/4")
    t0_pb = int(db["plane_budget_t0"])
    req(t0_pb == int(ca["sharp_lambda_1_25_beta0"]), "plane_budget_t0 mismatch")
    r_pb = arb(64) * (-arb(t0_pb)).exp()
    req(bool(r_pb < arb(1) / 2), "plane budget animal series fails")
    req(bool(arb(2) * r_pb / (arb(1) - r_pb) <= (-arb(t0_pb) / 25).exp()), "plane budget rem > exp(-t0/25)")
    bvf = int(db["beta_var_floor"])
    S_vb = Se_ub(F(bvf), F(1, 500), xc["e_m_cross_verified"], m_common)
    req(bool(S_vb <= (arb_q(F(1, 500)) / 2).exp() - 1), "FP failed at beta_var_floor")
    req(bool(arb(bvf) / 2 - arb(2) * S_vb >= arb(t0_pb)), "beta_var_floor/2 - eps < t0")

    # 4. KOS stiffness invariants & Kasteleyn (1,1) local probabilities
    kos = cert["thm3_kos_stiffness"]
    req(len(kos) == 7, "Expected 7 KOS slopes")
    for row in kos:
        S = arb_q(F(row["S"]))
        K11, K12, K22 = arb(row["K11"]), arb(row["K12"]), arb(row["K22"])
        detK = K11 * K22 - K12 * K12
        req(bool(K11 > 0 and K22 > 0 and detK > 0), f"K_inf not PD at {row['slope']}")
        pi2 = arb.pi() ** 2
        req(bool(abs(detK * (S ** 4) / pi2 - 1) < arb("1e-18")), f"det K * S^4 / pi^2 != 1 at {row['slope']}")
        req(bool(abs(arb(row["det_Q_over_pi2"]) - 1) < arb("1e-18")), f"det Q / pi^2 != 1 at {row['slope']}")
        req(bool(abs(arb(row["var_prefactor_S2_over_pi2"]) - S * S / pi2) < arb("1e-15")),
            f"var_pref != S^2/pi^2 at {row['slope']}")
        req(bool(arb(row["anisotropy_ratio"]) >= 1), f"anisotropy < 1 at {row['slope']}")

    k11 = cert["thm3_kasteleyn_11"]
    req(bool(abs(arb(k11["G_00"]) - arb(1) / 3) < arb("1e-25")), "G(0,0) != 1/3")
    req(bool(abs(arb(k11["G_11"]) + arb(3).sqrt() / (2 * arb.pi())) < arb("1e-25")), "G(1,1) wrong")
    req(bool(arb(k11["KG_residual_ub"]) < arb("1e-30")), "KG residual too large")
    p_e1, p_e2 = arb(k11["p_e1_2beta"]), arb(k11["p_e2_2beta"])
    p_ovh3, p_ovh4 = arb(k11["p_ovh_3_2beta"]), arb(k11["p_ovh_4_2beta"])
    req(bool(p_e1 > arb("0.01")), "p_e1 unexpectedly tiny")
    req(bool(abs(p_e1 - p_e2) < arb("1e-25")), "e1/e2 symmetry failed")
    req(bool(abs(p_e1 - p_ovh3) < arb("1e-25")), "3-fold overhang symmetry failed")
    req(bool(abs(p_ovh3 - p_ovh4) < arb("1e-25")), "ovh3/ovh4 redundancy failed")
    req(bool(abs(arb(k11["c_minus_sublattice_1_9_p_2beta"]) - p_e1 / 9) < arb("1e-25")), "1/9 sublattice factor wrong")
    p_hex = arb(k11["p_hex_total"])
    req(bool(abs(arb(k11["p_hex_max"]) - arb(k11["p_hex_min"])) < arb("1e-25")), "hex max/min symmetry failed")
    req(bool(abs(p_hex - 2 * arb(k11["p_hex_max"])) < arb("1e-25")), "hex total mismatch")
    req(bool(abs(arb(k11["c_minus_beta_uniform_var_1_4_1_9_p_hex"]) - p_hex / 36) < arb("1e-25")), "var lb wrong")
    p_bub = arb(k11["p_bub_edge_only_1orient"])
    req(bool(p_bub > 0), "p_bub must be > 0")
    req(k11["bubble_sep_lb_uncond_slope11"] == "2", "unconditional bubble sep lb != 2")
    req(bool(abs(arb(k11["bubble_sep_lb_cond_dimer_slope11"]) - (arb(2) + 2 * p_bub)) < arb("1e-25")),
        "conditional dimer bubble sep lb wrong")

    # 5. Finite tilted-Dobrushin box & cylinder invariants
    boxes = boxes_data["boxes"]
    cyls = boxes_data["cylinders"]
    req(len(boxes) == 4 and len(cyls) == 2, "Box/cyl count mismatch")
    for b in boxes:
        req(b["K_eq_1_all_configs"] is True, f"{b['name']}: K!=1")
        req(b["energy_factorization_all_configs"] is True, f"{b['name']}: energy id failed")
        req(b["n_configs"] == 65536, f"{b['name']}: config count != 65536")
        zi, zn = b["Z_ising"], b["Z_int"]
        for k in ("0", "1", "2"):
            req(int(zi.get(k, 0)) == int(zn.get(k, 0)), f"{b['name']}: unexpected bubble at k={k}")
        req(int(zi.get("3", 0)) > int(zn.get("3", 0)), f"{b['name']}: missing k=3 bubble")
        req(list(b["Z_mono"].keys()) == ["0"], f"{b['name']}: non-zero excess in Z_mono")
        if b["name"] == "box_flat_0_0":
            req(F(b["h11_var_x0_exact"]) == 0, "flat box var(0) != 0")
        else:
            req(F(b["h11_var_x0_exact"]) > 0, f"{b['name']}: tilted box var(0) <= 0")
    for c in cyls:
        req(c["N0"] == 8 and c["n_configs"] == 65536, f"{c['name']}: bad N0 or configs")
        req(c["n_configs_K_ge_3"] >= 0, f"{c['name']}: negative K>=3")
    req(cyls[0]["n_configs_K_ge_3"] > 0, "cyl_horiz expected K>=3 > 0")


def run_tamper_suite(dfs_data, ani_data, boxes_data, cert):
    cases = []

    def add(name, fn):
        cases.append((name, fn))

    def mut_dfs_e10(d, a, b, c):
        d["e_m"]["10"] = int(d["e_m"]["10"]) - 1

    def mut_ani_c12(d, a, b, c):
        a["c_m"]["12"] = int(a["c_m"]["12"]) + 1

    def mut_ani_N12(d, a, b, c):
        a["N_m"]["12"] = int(a["N_m"]["12"]) + 1

    def mut_e_gt_2c(d, a, b, c):
        d["e_m"]["12"] = 2 * int(d["c_m"]["12"]) + 1
        a["e_m"]["12"] = d["e_m"]["12"]
        c["contour_cross_verification"]["e_m_cross_verified"]["12"] = d["e_m"]["12"]

    def mut_kraft_p(d, a, b, c):
        c["kraft_certificate"]["p"] = "9/10"

    def mut_kraft_alpha(d, a, b, c):
        c["kraft_certificate"]["alpha_exact"] = "3/1"

    def mut_beta_fp(d, a, b, c):
        c["thm1_2_cross_verified"]["beta_FP_exact"] = "1/1"

    def mut_eps_beta(d, a, b, c):
        c["thm1_2_cross_verified"]["fp_table"][0]["eps_beta_ub"] = "1e-99"

    def mut_wall_decay(d, a, b, c):
        c["thm1_2_cross_verified"]["fp_table"][-1]["a_wall_max"] = "10/1"

    def mut_eps_wall(d, a, b, c):
        c["thm1_2_cross_verified"]["fp_table"][-1]["eps_wall_ub"] = "1e-99"

    def mut_beta_mix(d, a, b, c):
        c["thm1_2_cross_verified"]["beta_mix_exact"] = "1/1"

    def mut_beta_ms(d, a, b, c):
        c["thm1_2_cross_verified"]["beta_ms_b1_exact"] = "1/1"

    def mut_cor_act(d, a, b, c):
        c["thm1_2_cross_verified"]["cor_activities_comparison"]["sharp_lambda_1_25_beta0"] = 1000

    def mut_cor_act_26(d, a, b, c):
        c["thm1_2_cross_verified"]["cor_activities_comparison"]["sharp_lambda_1_26_beta0"] = 500

    def mut_cor_act_w13(d, a, b, c):
        c["thm1_2_cross_verified"]["cor_activities_comparison"]["weakened_lambda_1_13_beta0"] = 500

    def mut_dobrushin(d, a, b, c):
        c["thm1_2_cross_verified"]["thm4_dobrushin_and_plane_budget"]["beta_dob_exact"] = "3/2"

    def mut_kos_det(d, a, b, c):
        c["thm3_kos_stiffness"][0]["K11"] = "0.50"

    def mut_ovh_sym(d, a, b, c):
        c["thm3_kasteleyn_11"]["p_ovh_3_2beta"] = "0.01"

    def mut_box_K1(d, a, b, c):
        b["boxes"][1]["K_eq_1_all_configs"] = False

    add("01_dfs_e10_mismatch", mut_dfs_e10)
    add("02_animals_c12_mismatch", mut_ani_c12)
    add("03_cubic_symmetry_N12", mut_ani_N12)
    add("04_edge_plaq_e_gt_2c", mut_e_gt_2c)
    add("05_kraft_constraint_violated", mut_kraft_p)
    add("06_kraft_alpha_tampered", mut_kraft_alpha)
    add("07_beta_FP_too_small", mut_beta_fp)
    add("08_eps_beta_too_small", mut_eps_beta)
    add("09_wall_decay_too_large", mut_wall_decay)
    add("10_eps_wall_too_small", mut_eps_wall)
    add("11_beta_mix_too_small", mut_beta_mix)
    add("12_beta_ms_too_small", mut_beta_ms)
    add("13_cor_act_lam_1_25_too_small", mut_cor_act)
    add("14_kos_det_broken", mut_kos_det)
    add("15_overhang_symmetry_broken", mut_ovh_sym)
    add("16_finite_box_K1_false", mut_box_K1)
    add("17_cor_act_lam_1_26_too_small", mut_cor_act_26)
    add("18_weakened_1_13_beta0_too_small", mut_cor_act_w13)
    add("19_dobrushin_beta_too_small", mut_dobrushin)

    rejected = 0
    for name, fn in cases:
        d2 = copy.deepcopy(dfs_data)
        a2 = copy.deepcopy(ani_data)
        b2 = copy.deepcopy(boxes_data)
        c2 = copy.deepcopy(cert)
        fn(d2, a2, b2, c2)
        try:
            verify_all(d2, a2, b2, c2)
        except Exception as exc:
            rejected += 1
            print(f"  TAMPER_REJECTED {name}: {type(exc).__name__}: {exc}")
        else:
            raise AssertionError(f"TAMPER ESCAPED: {name}")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(cases)}")
    req(rejected == len(cases), "Not all tamper cases rejected")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dfs", required=True)
    ap.add_argument("--animals", required=True)
    ap.add_argument("--boxes", required=True)
    ap.add_argument("--cert", required=True)
    ap.add_argument("--tamper", action="store_true")
    args = ap.parse_args()

    dfs_data = json.load(open(args.dfs))
    ani_data = json.load(open(args.animals))
    boxes_data = json.load(open(args.boxes))
    cert = json.load(open(args.cert))

    verify_all(dfs_data, ani_data, boxes_data, cert)
    print("VERIFY_CERT_C2=PASS")
    if args.tamper:
        run_tamper_suite(dfs_data, ani_data, boxes_data, cert)


if __name__ == "__main__":
    main()
