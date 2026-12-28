// Independent zero-dependency ISO C++17 cross-check for PC-145.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror crosscheck.cpp -o crosscheck_bin
#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884L;

// 2-panel/composite 32-point Gauss-Legendre rule on [a, b]
double gauss_legendre_32(double (*f)(double, double), double param, double a, double b) {
    // 16 positive nodes and weights on [-1, 1]
    static constexpr double x[16] = {
        0.0483076656877383162, 0.1444719615827964935, 0.2392873622521370745, 0.3318686022821276498,
        0.4213512761306353454, 0.5068999089322293900, 0.5877157572407623290, 0.6630442669302152010,
        0.7321821187402896804, 0.7944837959679424070, 0.8493676137325699701, 0.8963211557660521240,
        0.9349060759377396892, 0.9647622555875064308, 0.9856115115452683354, 0.9972638618494815635,
    };
    static constexpr double w[16] = {
        0.0965400885147278006, 0.0956387200792748594, 0.0938443990808045656, 0.0911738786957638847,
        0.0876520930044038111, 0.0833119242269467552, 0.0781938957870703065, 0.0723457941088485062,
        0.0658222227763618468, 0.0586840934785355471, 0.0509980592623761762, 0.0428358980222266807,
        0.0342738629130214331, 0.0253920653092620595, 0.0162743947309056706, 0.0070186100094700966,
    };
    const double mid = 0.5 * (a + b);
    const double half = 0.5 * (b - a);
    double sum = 0.0;
    for (int i = 0; i < 16; ++i) {
        sum += w[i] * (f(mid + half * x[i], param) + f(mid - half * x[i], param));
    }
    return half * sum;
}

double composite_gl(double (*f)(double, double), double param, double a, double b, int panels) {
    const double h = (b - a) / panels;
    double tot = 0.0;
    for (int i = 0; i < panels; ++i) {
        tot += gauss_legendre_32(f, param, a + i * h, a + (i + 1) * h);
    }
    return tot;
}

double fd_func(double x, double) {
    if (x > 500.0) return 0.0;
    return (x * x) / (std::exp(x) + 1.0);
}

double k1_func(double t, double z) {
    const double arg = z * std::cosh(t);
    if (arg > 700.0) return 0.0;
    return std::exp(-arg) * std::cosh(t);
}

double k2_func(double t, double z) {
    const double arg = z * std::cosh(t);
    if (arg > 700.0) return 0.0;
    return std::exp(-arg) * std::cosh(2.0 * t);
}

double b0_fin_func(double x, double param) {
    // param = M_N^2 / M_h^2, mu = M_h, p^2 = 0
    const double delta_over_mu2 = (1.0 - x) * param + x;
    return -std::log(delta_over_mu2);
}

// Compute real symmetric 6x6 matrix eigenvalues via cyclic Jacobi (zero dependencies)
std::vector<double> jacobi_eigenvalues(std::vector<std::vector<double>> A) {
    const int n = static_cast<int>(A.size());
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                off += std::abs(A[p][q]);
            }
        }
        if (off < 1e-18) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                if (std::abs(A[p][q]) < 1e-22) continue;
                const double tau = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
                const double t = (tau >= 0.0)
                    ? 1.0 / (tau + std::sqrt(1.0 + tau * tau))
                    : -1.0 / (-tau + std::sqrt(1.0 + tau * tau));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;
                const double app = A[p][p];
                const double aqq = A[q][q];
                const double apq = A[p][q];
                A[p][p] = app - t * apq;
                A[q][q] = aqq + t * apq;
                A[p][q] = 0.0;
                A[q][p] = 0.0;
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    const double arp = A[r][p];
                    const double arq = A[r][q];
                    A[r][p] = c * arp - s * arq;
                    A[p][r] = A[r][p];
                    A[r][q] = s * arp + c * arq;
                    A[q][r] = A[r][q];
                }
            }
        }
    }
    std::vector<double> ev(n);
    for (int i = 0; i < n; ++i) ev[i] = A[i][i];
    std::sort(ev.begin(), ev.end(), [](double a, double b) { return std::abs(a) < std::abs(b); });
    return ev;
}

double mbb_min_val(double a1, double a2, double a3) {
    const double s = a1 + a2 + a3;
    const double mx = std::max({a1, a2, a3});
    return std::max(0.0, 2.0 * mx - s);
}

double mbb_NO_edge(double m1, double s12, double s13, double dm21, double dm31, bool upper_edge) {
    const double c12 = 1.0 - s12;
    const double c13 = 1.0 - s13;
    const double a1 = c12 * c13 * m1;
    const double a2 = s12 * c13 * std::sqrt(m1 * m1 + dm21);
    const double a3 = s13 * std::sqrt(m1 * m1 + dm31);
    return upper_edge ? (a1 - a2 - a3) : (a1 + a3 - a2);
}

double bisect_edge(double s12, double s13, double dm21, double dm31, bool upper_edge) {
    double lo = 0.0, hi = 0.05;
    for (int i = 0; i < 120; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (mbb_NO_edge(mid, s12, s13, dm21, dm31, upper_edge) < 0.0) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

}  // namespace

int main() {
    // 1. Constants & T1 scale map
    const double G_F = 1.1663787e-5;
    const double v_GeV = 1.0 / std::sqrt(std::sqrt(2.0) * G_F);
    const double v_EW_GeV = v_GeV / std::sqrt(2.0);
    const double m_e_GeV = 0.51099895069e-3;
    const double dm21 = 7.449e-5;
    const double dm31 = 2.506e-3;
    const double m3 = std::sqrt(dm31);
    const double y_dirac_m3 = std::sqrt(2.0) * (m3 * 1e-9) / v_GeV;
    const double Lambda_W_m3 = (v_GeV * v_GeV) / (m3 * 1e-9);

    // 2. T1: 2x2 seesaw exact vs leading Schur complement check (mD=100 GeV, M=1e6 GeV)
    const double mD_t = 100.0;
    const double M_t = 1.0e6;
    const std::vector<double> ev2 = jacobi_eigenvalues({{0.0, mD_t}, {mD_t, M_t}});
    const double m_light_num = std::abs(ev2[0]);
    const double m_light_schur = (mD_t * mD_t) / M_t;
    const double seesaw_rel_err = std::abs(m_light_num - m_light_schur) / m_light_schur;

    // Also 3+3 Type-I seesaw numerical eigenvalue check vs Schur complement (-mD M_R^{-1} mD^T)
    std::vector<std::vector<double>> M6(6, std::vector<double>(6, 0.0));
    const double mD3[3][3] = {{1.2, 0.3, -0.5}, {0.4, 2.1, 0.7}, {-0.2, 0.5, 3.0}};
    const double MR3[3] = {1.0e4, 2.5e4, 5.0e4};
    for (int i = 0; i < 3; ++i) {
        M6[3 + i][3 + i] = MR3[i];
        for (int j = 0; j < 3; ++j) {
            M6[i][3 + j] = mD3[i][j];
            M6[3 + j][i] = mD3[i][j];
        }
    }
    const std::vector<double> ev6 = jacobi_eigenvalues(M6);
    std::vector<std::vector<double>> mnu3(3, std::vector<double>(3, 0.0));
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double acc = 0.0;
            for (int k = 0; k < 3; ++k) acc -= mD3[i][k] * mD3[j][k] / MR3[k];
            mnu3[i][j] = acc;
        }
    }
    const std::vector<double> ev3 = jacobi_eigenvalues(mnu3);
    double max_33_rel_err = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double err = std::abs(std::abs(ev6[i]) - std::abs(ev3[i])) / std::abs(ev3[i]);
        if (err > max_33_rel_err) max_33_rel_err = err;
    }

    // 3. T2: Fujikawa-Shrock coeff (mu_B / eV) & Z-pole shift
    const double mu_FS_coeff = (3.0 * G_F * m_e_GeV * 1e-9) / (4.0 * std::sqrt(2.0) * kPi * kPi);
    const double M_Z_eV = 91.1880e9;
    const double z_shift = 3.0 * (m3 / M_Z_eV) * (m3 / M_Z_eV);

    // 4. T3: NuFIT 7.0 ATM-tables m_bb funnel + IO floor + blind-spot norms
    const double s12 = 0.3038;
    const double s13 = 0.02237;
    const double m1_lo = bisect_edge(s12, s13, dm21, dm31, false);
    const double m1_hi = bisect_edge(s12, s13, dm21, dm31, true);
    const double m1_mid = 0.5 * (m1_lo + m1_hi);
    const double m2_mid = std::sqrt(m1_mid * m1_mid + dm21);
    const double m3_mid = std::sqrt(m1_mid * m1_mid + dm31);
    const double sum_m2 = m1_mid * m1_mid + m2_mid * m2_mid + m3_mid * m3_mid;
    const double row_e_sq = (1.0 - s12) * (1.0 - s13) * m1_mid * m1_mid
        + s12 * (1.0 - s13) * m2_mid * m2_mid + s13 * m3_mid * m3_mid;
    const double mutau_sq = sum_m2 - 2.0 * row_e_sq;

    // Verify 3x3 exact PMNS matrix numerical identity for Frobenius / row_e / mutau norms at m_ee = 0
    const double c12 = std::sqrt(1.0 - s12), ss12 = std::sqrt(s12);
    const double c13 = std::sqrt(1.0 - s13), ss13 = std::sqrt(s13);
    const double c23 = std::sqrt(1.0 - 0.480), ss23 = std::sqrt(0.480);
    const std::complex<double> phase_d = std::exp(std::complex<double>(0.0, -211.0 * kPi / 180.0));
    const double a1 = c12 * c12 * c13 * c13 * m1_mid;
    const double a2 = ss12 * ss12 * c13 * c13 * m2_mid;
    const double a3 = ss13 * ss13 * m3_mid;
    // Choose Majorana phases forming closed triangle a1 + a2 e^{i phi2} + a3 e^{i phi3} = 0
    const double cos_p2 = (a3 * a3 - a1 * a1 - a2 * a2) / (2.0 * a1 * a2);
    const double phi2 = std::acos(std::max(-1.0, std::min(1.0, cos_p2)));
    const double sin_p2 = std::sin(phi2);
    const double phi3 = std::atan2(-a2 * sin_p2, -a1 - a2 * cos_p2);
    std::complex<double> U[3][3] = {
        {c12 * c13, ss12 * c13, ss13 * phase_d},
        {-ss12 * c23 - c12 * ss23 * ss13 * std::conj(phase_d),
         c12 * c23 - ss12 * ss23 * ss13 * std::conj(phase_d), ss23 * c13},
        {ss12 * ss23 - c12 * c23 * ss13 * std::conj(phase_d),
         -c12 * ss23 - ss12 * c23 * ss13 * std::conj(phase_d), c23 * c13},
    };
    const std::complex<double> Pdiag[3] = {
        1.0, std::exp(std::complex<double>(0.0, 0.5 * phi2)),
        std::exp(std::complex<double>(0.0, 0.5 * (phi3 + 2.0 * 211.0 * kPi / 180.0)))
    };
    // Note: U[0][2] has e^{-i delta}, so U[0][2]^2 has e^{-2i delta}; Pdiag[2]^2 cancels it!
    const double ms[3] = {m1_mid, m2_mid, m3_mid};
    std::complex<double> Mnu[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            std::complex<double> s(0.0, 0.0);
            for (int k = 0; k < 3; ++k) s += U[i][k] * Pdiag[k] * ms[k] * Pdiag[k] * U[j][k];
            Mnu[i][j] = s;
        }
    }
    const double mee_abs_meV = std::abs(Mnu[0][0]) * 1000.0;
    const double num_frob = std::norm(Mnu[0][0]) + 2.0 * std::norm(Mnu[0][1]) + 2.0 * std::norm(Mnu[0][2])
        + std::norm(Mnu[1][1]) + 2.0 * std::norm(Mnu[1][2]) + std::norm(Mnu[2][2]);
    const double num_row_e = std::norm(Mnu[0][0]) + std::norm(Mnu[0][1]) + std::norm(Mnu[0][2]);
    const double num_mutau = std::norm(Mnu[1][1]) + 2.0 * std::norm(Mnu[1][2]) + std::norm(Mnu[2][2]);
    const double identity_err = std::max({
        std::abs(num_frob - sum_m2) / sum_m2,
        std::abs(num_row_e - row_e_sq) / row_e_sq,
        std::abs(num_mutau - mutau_sq) / mutau_sq,
    });

    // IO m3=0 floor (ATM-tables best fit)
    const double s12_io = 0.3034, s13_io = 0.02244, dm21_io = 7.437e-5, dm32_io = 2.505e-3;
    const double io_a1 = (1.0 - s12_io) * (1.0 - s13_io) * std::sqrt(dm32_io - dm21_io);
    const double io_a2 = s12_io * (1.0 - s13_io) * std::sqrt(dm32_io);
    const double io_mbb_min_meV = mbb_min_val(io_a1, io_a2, 0.0) * 1000.0;

    // 5. T4: Quadrature cross-check of I_FD, Y_N^eq(SM), K_1(1), K_2(1), m_*, and M_1_min(m1=0)
    const double I_FD = composite_gl(fd_func, 0.0, 0.0, 120.0, 16);
    const double K1_1 = composite_gl(k1_func, 1.0, 0.0, 6.0, 12);
    const double K2_1 = composite_gl(k2_func, 1.0, 0.0, 6.0, 12);
    const double zeta3 = I_FD * (2.0 / 3.0);
    const double g_star = 106.75;
    const double Y_eq_SM = (135.0 * zeta3) / (4.0 * std::pow(kPi, 4.0) * g_star);
    const double M_Pl_full = 1.22089e19;
    const double m_star_eV = (16.0 * std::pow(kPi, 2.5) * std::sqrt(g_star) * v_EW_GeV * v_EW_GeV)
        / (3.0 * std::sqrt(5.0) * M_Pl_full) * 1e9;
    const double M1_min_k1 = (16.0 * kPi * v_EW_GeV * v_EW_GeV * 8.7e-11)
        / (3.0 * (28.0 / 79.0) * Y_eq_SM * m3 * 1e-9);

    // 6. T5: Passarino-Veltman B_0(0; M_N^2, M_h^2, mu=M_h) GL quadrature vs analytic
    const double M_h = 125.2, M_N = 10.0;
    const double r = (M_N * M_N) / (M_h * M_h);
    const double B0_gl = composite_gl(b0_fin_func, r, 0.0, 1.0, 16);
    const double B0_exact = 1.0 + (r / (1.0 - r)) * std::log(r);
    const double B0_err = std::abs(B0_gl - B0_exact);

    // Emit clean JSON
    std::cout << std::setprecision(15);
    std::cout << "{\n";
    std::cout << "  \"b0_p0_analytic\": " << B0_exact << ",\n";
    std::cout << "  \"b0_p0_gl_abs_err\": " << B0_err << ",\n";
    std::cout << "  \"blind_spot_identity_max_rel_err\": " << identity_err << ",\n";
    std::cout << "  \"blind_spot_mee_exact_zero_meV\": " << mee_abs_meV << ",\n";
    std::cout << "  \"blind_spot_mutau_norm_meV\": " << std::sqrt(mutau_sq) * 1000.0 << ",\n";
    std::cout << "  \"blind_spot_row_e_norm_meV\": " << std::sqrt(row_e_sq) * 1000.0 << ",\n";
    std::cout << "  \"fujikawa_shrock_muB_per_eV\": " << mu_FS_coeff << ",\n";
    std::cout << "  \"io_m3_0_bf_mbb_min_meV\": " << io_mbb_min_meV << ",\n";
    std::cout << "  \"i_fd_gl\": " << I_FD << ",\n";
    std::cout << "  \"k1_z1_gl\": " << K1_1 << ",\n";
    std::cout << "  \"k2_z1_gl\": " << K2_1 << ",\n";
    std::cout << "  \"lambda_w_m3_c1_GeV\": " << Lambda_W_m3 << ",\n";
    std::cout << "  \"m1_min_thermal_kappa1_SM_GeV\": " << M1_min_k1 << ",\n";
    std::cout << "  \"m_star_SM_eV\": " << m_star_eV << ",\n";
    std::cout << "  \"no_funnel_bf_m1_hi_meV\": " << m1_hi * 1000.0 << ",\n";
    std::cout << "  \"no_funnel_bf_m1_lo_meV\": " << m1_lo * 1000.0 << ",\n";
    std::cout << "  \"seesaw_2x2_rel_err\": " << seesaw_rel_err << ",\n";
    std::cout << "  \"seesaw_3x3_max_rel_err\": " << max_33_rel_err << ",\n";
    std::cout << "  \"v_GeV\": " << v_GeV << ",\n";
    std::cout << "  \"y_dirac_m3\": " << y_dirac_m3 << ",\n";
    std::cout << "  \"y_eq_SM\": " << Y_eq_SM << ",\n";
    std::cout << "  \"z_width_shift_3_m3_over_MZ_sq\": " << z_shift << "\n";
    std::cout << "}\n";
    return 0;
}
