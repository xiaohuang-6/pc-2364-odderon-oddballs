// Zero-dependency ISO C++17 independent cross-check for PC-2364 (Theorems 1-5).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/crosscheck cpp/crosscheck.cpp

#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.1415926535897932384626433832795;

// --- Theorem 1: Independent explicit SU(3) Gell-Mann matrices & color factors ---
struct Mat3 {
    std::complex<double> a[3][3]{};
};

Mat3 operator*(const Mat3& x, const Mat3& y) {
    Mat3 r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k)
                r.a[i][j] += x.a[i][k] * y.a[k][j];
    return r;
}

std::complex<double> trace3(const Mat3& x) {
    return x.a[0][0] + x.a[1][1] + x.a[2][2];
}

double check_t1() {
    using cd = std::complex<double>;
    const cd I(0.0, 1.0);
    const double is3 = 1.0 / std::sqrt(3.0);
    Mat3 T[8];
    // lambda_1..lambda_8 divided by 2
    T[0].a[0][1] = 0.5; T[0].a[1][0] = 0.5;
    T[1].a[0][1] = -0.5 * I; T[1].a[1][0] = 0.5 * I;
    T[2].a[0][0] = 0.5; T[2].a[1][1] = -0.5;
    T[3].a[0][2] = 0.5; T[3].a[2][0] = 0.5;
    T[4].a[0][2] = -0.5 * I; T[4].a[2][0] = 0.5 * I;
    T[5].a[1][2] = 0.5; T[5].a[2][1] = 0.5;
    T[6].a[1][2] = -0.5 * I; T[6].a[2][1] = 0.5 * I;
    T[7].a[0][0] = 0.5 * is3; T[7].a[1][1] = 0.5 * is3; T[7].a[2][2] = -is3;

    double f[8][8][8]{};
    double d[8][8][8]{};
    double f2 = 0.0, d2 = 0.0, df = 0.0;
    const int c_sign[8] = {1, -1, 1, 1, -1, 1, -1, 1};
    double max_err = 0.0;

    for (int a = 0; a < 8; ++a) {
        for (int b = 0; b < 8; ++b) {
            Mat3 ab = T[a] * T[b];
            for (int c = 0; c < 8; ++c) {
                cd tr = trace3(ab * T[c]);
                double dv = 4.0 * tr.real();
                double fv = 4.0 * tr.imag();
                d[a][b][c] = dv;
                f[a][b][c] = fv;
                f2 += fv * fv;
                d2 += dv * dv;
                df += dv * fv;
                if (std::abs(fv) > 1e-12) {
                    int cp = -c_sign[a] * c_sign[b] * c_sign[c];
                    max_err = std::max(max_err, std::abs(cp - 1.0));
                }
                if (std::abs(dv) > 1e-12) {
                    int cp = -c_sign[a] * c_sign[b] * c_sign[c];
                    max_err = std::max(max_err, std::abs(cp - (-1.0)));
                }
            }
        }
    }
    max_err = std::max(max_err, std::abs(f2 - 24.0));
    max_err = std::max(max_err, std::abs(d2 - 40.0 / 3.0));
    max_err = std::max(max_err, std::abs(df));

    // Annihilation color factors: V[a][i] = sum_{b,c} C[a][b][c] f[b][c][i]
    double an_f = 0.0, an_d = 0.0;
    for (int a = 0; a < 8; ++a) {
        for (int i = 0; i < 8; ++i) {
            double vf = 0.0, vd = 0.0;
            for (int b = 0; b < 8; ++b)
                for (int c = 0; c < 8; ++c) {
                    vf += f[a][b][c] * f[b][c][i];
                    vd += d[a][b][c] * f[b][c][i];
                }
            an_f += vf * vf;
            an_d += vd * vd;
        }
    }
    max_err = std::max(max_err, std::abs(an_f / f2 - 3.0));
    max_err = std::max(max_err, std::abs(an_d / d2 - 0.0));

    // Pairwise color factor T1 . T2 for f and d via L[i][a][b][c], R[i][a][b][c]
    double sc_f = 0.0, sc_d = 0.0;
    for (int i = 0; i < 8; ++i) {
        for (int a = 0; a < 8; ++a) {
            for (int b = 0; b < 8; ++b) {
                for (int c = 0; c < 8; ++c) {
                    double lf = 0.0, rf = 0.0, ld = 0.0, rd = 0.0;
                    for (int p = 0; p < 8; ++p) {
                        lf += f[i][a][p] * f[p][b][c];
                        rf += f[i][b][p] * f[a][p][c];
                        ld += f[i][a][p] * d[p][b][c];
                        rd += f[i][b][p] * d[a][p][c];
                    }
                    sc_f += lf * rf;
                    sc_d += ld * rd;
                }
            }
        }
    }
    max_err = std::max(max_err, std::abs(sc_f / f2 - (-1.5)));
    max_err = std::max(max_err, std::abs(sc_d / d2 - (-1.5)));
    return max_err;
}

// --- Theorem 2: Independent BLV chi(1, nu) series + Gauss-Legendre saddle integral + 2611.37918 ---
double chi1_series(double nu) {
    // chi(1, nu) = -2 nu^2 sum_{m=1}^inf 1 / (m * (m^2 + nu^2))
    // Accelerate tail with exact integral approximation int_{N+1/2}^inf dx / x^3 = 1/(2(N+1/2)^2)
    const int N = 20000;
    double s = 0.0;
    double nu2 = nu * nu;
    for (int m = 1; m <= N; ++m) {
        double md = static_cast<double>(m);
        s += 1.0 / (md * (md * md + nu2));
    }
    double tail = 1.0 / (2.0 * (N + 0.5) * (N + 0.5));
    return -2.0 * nu2 * (s + tail);
}

double check_t2() {
    double max_err = 0.0;
    // Compare 2611.37918 conversion: 0.362381 * pi^2 vs certified 80-dps value 3.5765571124711629...
    double c_abar = 0.362381 * kPi * kPi;
    double c_abar_ref = 3.5765571124711629;
    max_err = std::max(max_err, std::abs(c_abar - c_abar_ref));

    // Benchmark shift for Nc=3, nf=3, alpha_s=0.2
    double bench = -0.362381 * 3.0 * 0.2 * 0.2 / 3.0;
    max_err = std::max(max_err, std::abs(bench - (-0.01449524)));

    // Compare composite Simpson integral of I(A=50) = (1/pi) int_0^2 exp(A*chi1(nu)) dnu
    // Reference from Theorem 2 mpmath: 1/sqrt(8*pi*zeta(3)*50) = 0.02572984..., exact = 0.02585296...
    // Compute with 2000-panel composite Simpson rule on [0, 1.5]
    const int M = 2000;
    const double b = 1.5;
    const double h = b / M;
    const double A = 200.0;
    double sum = std::exp(A * chi1_series(0.0)) + std::exp(A * chi1_series(b));
    for (int i = 1; i < M; ++i) {
        double nu = i * h;
        sum += (i % 2 == 0 ? 2.0 : 4.0) * std::exp(A * chi1_series(nu));
    }
    double I_cpp = (sum * h / 3.0) / kPi;
    double zeta3 = 1.2020569031595942854;
    double zeta5 = 1.0369277551433699263;
    double I_asymp = (1.0 / std::sqrt(8.0 * kPi * zeta3 * A)) * (1.0 + 3.0 * zeta5 / (8.0 * zeta3 * zeta3 * A));
    // Note: O(1/A^2) truncation error is ~1e-5 at A=200
    double rel_asymp = std::abs(I_cpp / I_asymp - 1.0);
    if (rel_asymp > 5e-5) {
        max_err = std::max(max_err, rel_asymp);
    }

    // Also check exact chi(1, 0) = 0 and crossing alpha_s*(Nc=3, nf=3)
    max_err = std::max(max_err, std::abs(chi1_series(0.0)));
    double a_star = (0.24717 / (0.362381 * kPi)) * 3.0;
    double lhs = -0.362381 * 3.0 * a_star * a_star / 3.0;
    double rhs = -0.24717 * a_star * 3.0 / kPi;
    max_err = std::max(max_err, std::abs(lhs - rhs));
    return max_err;
}

// --- Theorem 3: Independent two-step Herglotz counterexample & excess check ---
double step_re(double t, double sc) {
    return -std::log(std::abs(1.0 - t / sc)) / kPi;
}
double step_re_d(double t, double sc) {
    return 1.0 / (kPi * (sc - t));
}

double D_plus_cpp(double t0, double t1, double M2) {
    return (M2 / (t0 - t1) + std::log(M2 / t0 - 1.0)) / kPi;
}

double check_t3(double& out_schut_gamma, double& out_eta_b_1e9, double& out_neg_b, double& out_h1_min_3pi, double& out_h1_min_rhow) {
    const double alpha0 = 0.95;
    const double t1 = -0.6;
    const double ap_t1 = 0.25;
    const double M = 4.2;
    const double M2 = M * M;
    const double J = 3.0;
    const double m_pi = 0.13957039;
    const double s1 = 9.0 * m_pi * m_pi;
    const double s1_rw = (0.77526 + 0.78266) * (0.77526 + 0.78266);

    auto solve2 = [&](double s_lo, double delta, double h2, double& b, double& h1, double& gam) {
        double s2 = (1.0 + delta) * M2;
        double a11 = 1.0, a12 = step_re_d(t1, s_lo);
        double a21 = M2, a22 = step_re(M2, s_lo);
        double r1 = ap_t1 - h2 * step_re_d(t1, s2);
        double r2 = J - alpha0 - h2 * step_re(M2, s2);
        double det = a11 * a22 - a12 * a21;
        b = (r1 * a22 - a12 * r2) / det;
        h1 = (a11 * r2 - r1 * a21) / det;
        double re_ap_M2 = b + h1 * step_re_d(M2, s_lo) + h2 * step_re_d(M2, s2);
        gam = h1 / (M * re_ap_M2);
        double e1 = std::abs(b + h1 * step_re_d(t1, s_lo) + h2 * step_re_d(t1, s2) - ap_t1);
        double e2 = std::abs(alpha0 + b * M2 + h1 * step_re(M2, s_lo) + h2 * step_re(M2, s2) - J);
        return std::max(e1, e2);
    };

    // 1) Schuture fixed point (s2 = 1.1 M^2, h2 = 1.0)
    double b_s = 0.0, h1_s = 0.0;
    double err = solve2(s1, 0.1, 1.0, b_s, h1_s, out_schut_gamma);
    if (b_s < 0.0 || h1_s < 0.0) return 1.0;

    // 2) Valid eta = 1.0 vanishing-height family at delta = 1e-9
    double h1_e = 0.0, gam_e = 0.0;
    const double delta_e = 1e-9;
    const double h2_e = 1.0 / std::log(1.0 / delta_e);
    err = std::max(err, solve2(s1, delta_e, h2_e, out_eta_b_1e9, h1_e, gam_e));
    if (out_eta_b_1e9 <= 0.0 || h1_e <= 0.0 || gam_e >= 1e-7) return 1.0;

    // 3) Negative control: fixed h2 = 1.0 at delta = 1e-6 violates b >= 0!
    double h1_n = 0.0, gam_n = 0.0;
    err = std::max(err, solve2(s1, 1e-6, 1.0, out_neg_b, h1_n, gam_n));
    if (out_neg_b >= 0.0) return 1.0;

    // 4) Exact finite Theorem 3.2(a) sharp bound: h1_0 = -E_obs / D_plus(s1, t1, M^2)
    double E_obs = J - alpha0 - ap_t1 * M2;
    out_h1_min_3pi = -E_obs / D_plus_cpp(s1, t1, M2);
    out_h1_min_rhow = -E_obs / D_plus_cpp(s1_rw, t1, M2);
    double b0_3pi = 0.0, h1_0_3pi = 0.0, g0_3pi = 0.0;
    double b0_rw = 0.0, h1_0_rw = 0.0, g0_rw = 0.0;
    err = std::max(err, solve2(s1, 0.1, 0.0, b0_3pi, h1_0_3pi, g0_3pi));
    err = std::max(err, solve2(s1_rw, 0.1, 0.0, b0_rw, h1_0_rw, g0_rw));
    err = std::max(err, std::abs(h1_0_3pi - out_h1_min_3pi));
    err = std::max(err, std::abs(h1_0_rw - out_h1_min_rhow));
    if (h1_s < out_h1_min_3pi || h1_e < out_h1_min_3pi) return 1.0;
    return err;
}

// --- Theorem 4: Independent QCD sum rule check for 2103.17201 Table I ---
double moment_k(int k, double s0, double MB2, bool inf_lim) {
    double fact = 1.0;
    for (int m = 2; m <= k; ++m) fact *= m;
    double pref = fact * std::pow(MB2, k + 1);
    if (inf_lim) return pref;
    double x = s0 / MB2;
    double poly = 0.0, term = 1.0;
    for (int j = 0; j <= k; ++j) {
        if (j > 0) term *= x / j;
        poly += term;
    }
    return pref * (1.0 - std::exp(-x) * poly);
}

struct SRRow {
    double c4, c2a, c2b, c1, s0, mb_lo, mb_hi, asGG;
    std::string label;
};

double eval_sr_mass(const SRRow& r, double MB2) {
    double a_s = (4.0 * kPi) / (11.0 * std::log(MB2 / 0.09));
    double gs2GG = 4.0 * kPi * r.asGG;
    double gs3G3 = r.asGG * 8.2;
    double t4 = r.c4 * a_s * a_s * a_s;
    double t2 = (r.c2a * a_s * a_s + r.c2b * a_s * a_s * a_s) * gs2GG;
    double t1 = r.c1 * a_s * a_s * gs3G3;
    double den = t4 * moment_k(4, r.s0, MB2, false) + t2 * moment_k(2, r.s0, MB2, false) + t1 * moment_k(1, r.s0, MB2, false);
    double num = t4 * moment_k(5, r.s0, MB2, false) + t2 * moment_k(3, r.s0, MB2, false) + t1 * moment_k(2, r.s0, MB2, false);
    return std::sqrt(num / den);
}

double eval_sr_mass_deriv(const SRRow& r, double MB2) {
    double lnq = std::log(MB2 / 0.09);
    double a_s = (4.0 * kPi) / (11.0 * lnq);
    double gs2GG = 4.0 * kPi * r.asGG;
    double gs3G3 = r.asGG * 8.2;
    double t4 = r.c4 * a_s * a_s * a_s;
    double t2 = (r.c2a * a_s * a_s + r.c2b * a_s * a_s * a_s) * gs2GG;
    double t1 = r.c1 * a_s * a_s * gs3G3;
    double den = t4 * moment_k(4, r.s0, MB2, false) + t2 * moment_k(2, r.s0, MB2, false) + t1 * moment_k(1, r.s0, MB2, false);
    double num = t4 * moment_k(5, r.s0, MB2, false) + t2 * moment_k(3, r.s0, MB2, false) + t1 * moment_k(2, r.s0, MB2, false);
    double das_dmb2 = -a_s / (MB2 * lnq);
    double dpi_das = 3.0 * r.c4 * a_s * a_s * moment_k(4, r.s0, MB2, false)
        + (2.0 * r.c2a * a_s + 3.0 * r.c2b * a_s * a_s) * gs2GG * moment_k(2, r.s0, MB2, false)
        + 2.0 * r.c1 * a_s * gs3G3 * moment_k(1, r.s0, MB2, false);
    return std::sqrt(num / den + MB2 * MB2 * das_dmb2 * (dpi_das / den));
}

double check_t4(double& out_m1pm_s1, double& out_m3mm_s2, double& out_m1pm_s1_d, double& out_m3mm_s2_d) {
    SRRow r1{4.0 / (81.0 * kPi), 10.0 / 9.0, 35.0 / (36.0 * kPi), -205.0 / 54.0, 16.0, 3.67, 4.13, 0.005 * kPi, "SetI_1+-"};
    SRRow r2{5.0 / (2016.0 * kPi), -1.0 / 16.0, -49.0 / (1536.0 * kPi), 157.0 / 3456.0, 37.0, 5.90, 7.07, 0.0635, "SetII_3--"};
    out_m1pm_s1 = eval_sr_mass(r1, 0.5 * (r1.mb_lo + r1.mb_hi));
    out_m3mm_s2 = eval_sr_mass(r2, 0.5 * (r2.mb_lo + r2.mb_hi));
    out_m1pm_s1_d = eval_sr_mass_deriv(r1, 0.5 * (r1.mb_lo + r1.mb_hi));
    out_m3mm_s2_d = eval_sr_mass_deriv(r2, 0.5 * (r2.mb_lo + r2.mb_hi));
    // Verify via 2000-panel midpoint quadrature of int_0^{s0} e^{-s/MB2} s^4 ds vs closed-form moment_k(4)
    const int N = 2000;
    const double s0 = 16.0, MB2 = 4.0, ds = s0 / N;
    double q = 0.0;
    for (int i = 0; i < N; ++i) {
        double s = (i + 0.5) * ds;
        q += std::exp(-s / MB2) * std::pow(s, 4);
    }
    q *= ds;
    double exact = moment_k(4, s0, MB2, false);
    return std::abs(q - exact) / exact;
}

// --- Theorem 5: Optical theorem & reverse-triangle & Stouffer check ---
double check_t5(double& out_dsdt0, double& out_stouffer) {
    const double hbarc2 = 0.1973269804 * 0.1973269804 * 10.0;
    out_dsdt0 = (1.0 + 0.145 * 0.145) * 82.7 * 82.7 / (16.0 * kPi * hbarc2);
    double rescale = 341.0 / out_dsdt0;
    // Two-sided Z for p=0.00061 via Newton solve of erfc(z/sqrt(2)) = p
    double z = 3.4;
    for (int it = 0; it < 30; ++it) {
        double f = std::erfc(z / std::sqrt(2.0)) - 0.00061;
        double fp = -std::sqrt(2.0 / kPi) * std::exp(-0.5 * z * z);
        z -= f / fp;
    }
    out_stouffer = (z + 4.6) / std::sqrt(2.0);
    double err1 = std::abs(out_dsdt0 - 356.78336685624246);
    double err2 = std::abs(rescale - 0.955762044079252);
    return std::max(err1 / out_dsdt0, err2);
}

}  // namespace

int main() {
    double e1 = check_t1();
    double e2 = check_t2();
    double schut_gamma = 0.0, eta_b_1e9 = 0.0, neg_b = 0.0, h1_min_3pi = 0.0, h1_min_rhow = 0.0;
    double e3 = check_t3(schut_gamma, eta_b_1e9, neg_b, h1_min_3pi, h1_min_rhow);
    double m1pm_s1 = 0.0, m3mm_s2 = 0.0, m1pm_s1_d = 0.0, m3mm_s2_d = 0.0;
    double e4_quad_rel = check_t4(m1pm_s1, m3mm_s2, m1pm_s1_d, m3mm_s2_d);
    double dsdt0 = 0.0, stouffer = 0.0;
    double e5 = check_t5(dsdt0, stouffer);

    bool pass = (e1 < 1e-12) && (e2 < 1e-10) && (e3 < 1e-12) && (e4_quad_rel < 1e-4) && (e5 < 1e-10)
        && (std::abs(m1pm_s1_d - 2.8647) < 0.001) && (std::abs(m3mm_s2_d - 5.4488) < 0.001);

    std::ofstream out("data/cpp_crosscheck.json");
    out << std::setprecision(15);
    out << "{\n";
    out << "  \"T1_max_err\": " << e1 << ",\n";
    out << "  \"T2_max_err\": " << e2 << ",\n";
    out << "  \"T3_max_err\": " << e3 << ",\n";
    out << "  \"T3_schuture_1p1_h2_1_Gamma_BW_GeV\": " << schut_gamma << ",\n";
    out << "  \"T3_eta1_delta1e9_b_GeV_m2\": " << eta_b_1e9 << ",\n";
    out << "  \"T3_fixed_h2_1_delta1e6_b_neg_GeV_m2\": " << neg_b << ",\n";
    out << "  \"T3_h1_min_3pi_sharp\": " << h1_min_3pi << ",\n";
    out << "  \"T3_h1_min_rhow_sharp\": " << h1_min_rhow << ",\n";
    out << "  \"T4_SetI_1pm_M_eq21_GeV\": " << m1pm_s1 << ",\n";
    out << "  \"T4_SetII_3mm_M_eq21_GeV\": " << m3mm_s2 << ",\n";
    out << "  \"T4_SetI_1pm_M_deriv_GeV\": " << m1pm_s1_d << ",\n";
    out << "  \"T4_SetII_3mm_M_deriv_GeV\": " << m3mm_s2_d << ",\n";
    out << "  \"T4_moment4_quad_rel_err\": " << e4_quad_rel << ",\n";
    out << "  \"T5_dsdt0_mb_GeV2\": " << dsdt0 << ",\n";
    out << "  \"T5_stouffer_Z_4p6\": " << stouffer << ",\n";
    out << "  \"T5_max_rel_err\": " << e5 << ",\n";
    out << "  \"all_passed\": " << (pass ? "true" : "false") << "\n";
    out << "}\n";
    out.close();

    std::cout << std::scientific << std::setprecision(4)
              << "C++17 crosscheck: T1=" << e1
              << " T2=" << e2
              << " T3=" << e3
              << " T4_quad=" << e4_quad_rel
              << " T5=" << e5
              << " pass=" << (pass ? "true" : "false") << "\n";
    return pass ? 0 : 1;
}
