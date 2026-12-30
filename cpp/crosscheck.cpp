// Independent zero-dependency ISO C++17 cross-check for PC-1570.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o /tmp/pc1570_cc
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <vector>

using cd = std::complex<double>;

static constexpr double kPi = 3.141592653589793238462643383279502884;

// Complex Gaussian elimination with partial pivoting (for exact Lindblad steady state).
static std::vector<cd> solve_complex(std::vector<std::vector<cd>> A, std::vector<cd> b) {
    const std::size_t n = b.size();
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t piv = col;
        double best = std::abs(A[col][col]);
        for (std::size_t r = col + 1; r < n; ++r) {
            double v = std::abs(A[r][col]);
            if (v > best) { best = v; piv = r; }
        }
        if (piv != col) { std::swap(A[piv], A[col]); std::swap(b[piv], b[col]); }
        cd d = A[col][col];
        for (std::size_t r = col + 1; r < n; ++r) {
            cd f = A[r][col] / d;
            if (f == cd(0.0, 0.0)) continue;
            for (std::size_t c = col; c < n; ++c) A[r][c] -= f * A[col][c];
            b[r] -= f * b[col];
        }
    }
    std::vector<cd> x(n, cd(0.0, 0.0));
    for (std::size_t i = n; i-- > 0;) {
        cd s = b[i];
        for (std::size_t c = i + 1; c < n; ++c) s -= A[i][c] * x[c];
        x[i] = s / A[i][i];
    }
    return x;
}

static double kerr_g2_lindblad(double Delta, double U, double kappa, double gp, double F, std::size_t Ncut) {
    const std::size_t d = Ncut + 1;
    const std::size_t m = d * d;
    std::vector<std::vector<cd>> H(d, std::vector<cd>(d, cd(0.0, 0.0)));
    std::vector<std::vector<cd>> a(d, std::vector<cd>(d, cd(0.0, 0.0)));
    std::vector<std::vector<cd>> n_op(d, std::vector<cd>(d, cd(0.0, 0.0)));
    for (std::size_t i = 0; i < d; ++i) {
        n_op[i][i] = cd(static_cast<double>(i), 0.0);
        H[i][i] = cd(Delta * static_cast<double>(i) + 0.5 * U * static_cast<double>(i * (i - 1)), 0.0);
        if (i > 0) {
            double sq = std::sqrt(static_cast<double>(i));
            a[i - 1][i] = cd(sq, 0.0);
            H[i - 1][i] = cd(F * sq, 0.0);
            H[i][i - 1] = cd(F * sq, 0.0);
        }
    }
    auto idx = [d](std::size_t r, std::size_t c) { return r + c * d; };
    std::vector<std::vector<cd>> L(m, std::vector<cd>(m, cd(0.0, 0.0)));
    // -i [H, rho]
    for (std::size_t r = 0; r < d; ++r) {
        for (std::size_t c = 0; c < d; ++c) {
            std::size_t row = idx(r, c);
            for (std::size_t k = 0; k < d; ++k) {
                L[row][idx(k, c)] += cd(0.0, -1.0) * H[r][k];
                L[row][idx(r, k)] += cd(0.0,  1.0) * H[k][c];
            }
            // kappa D[a] rho
            if (r + 1 < d && c + 1 < d) {
                L[row][idx(r + 1, c + 1)] += cd(kappa * std::sqrt(static_cast<double>((r + 1) * (c + 1))), 0.0);
            }
            L[row][row] += cd(-0.5 * kappa * static_cast<double>(r + c), 0.0);
            // 2*gp D[n] rho -> -(r - c)^2 * gp
            double diff = static_cast<double>(r) - static_cast<double>(c);
            L[row][row] += cd(-gp * diff * diff, 0.0);
        }
    }
    std::vector<cd> rhs(m, cd(0.0, 0.0));
    for (std::size_t col = 0; col < m; ++col) L[0][col] = cd(0.0, 0.0);
    for (std::size_t k = 0; k < d; ++k) L[0][idx(k, k)] = cd(1.0, 0.0);
    rhs[0] = cd(1.0, 0.0);
    auto v = solve_complex(std::move(L), std::move(rhs));
    double nbar = 0.0, n2 = 0.0;
    for (std::size_t k = 0; k < d; ++k) {
        double pk = v[idx(k, k)].real();
        nbar += static_cast<double>(k) * pk;
        n2 += static_cast<double>(k * (k - 1)) * pk;
    }
    return n2 / (nbar * nbar);
}

// 64-point Gauss-Legendre rule via Newton refinement on Legendre polynomials.
static void gl_rule(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(static_cast<std::size_t>(n));
    w.resize(static_cast<std::size_t>(n));
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kPi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 50; ++iter) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        x[static_cast<std::size_t>(i)] = -z;
        x[static_cast<std::size_t>(n - 1 - i)] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[static_cast<std::size_t>(i)] = wi;
        w[static_cast<std::size_t>(n - 1 - i)] = wi;
    }
}

static double sphere_avg_g2(double alpha, const std::vector<double>& gx, const std::vector<double>& gw) {
    // Split [0, 2] into 4 subintervals for high accuracy across sharp transition
    const double knots[5] = {0.0, 0.25, 0.75, 1.5, 2.0};
    double a12 = std::pow(alpha, 12);
    double sum = 0.0;
    for (int seg = 0; seg < 4; ++seg) {
        double lo = knots[seg], hi = knots[seg + 1];
        double mid = 0.5 * (lo + hi), h = 0.5 * (hi - lo);
        for (std::size_t i = 0; i < gx.size(); ++i) {
            double s = mid + h * gx[i];
            double p = 3.0 * s * s - 2.25 * s * s * s + 0.1875 * std::pow(s, 5);
            double s12 = std::pow(s, 12);
            sum += h * gw[i] * p * s12 / (s12 + a12);
        }
    }
    return sum;
}

static double sphere_coh_amp_g2(double alpha, const std::vector<double>& gx, const std::vector<double>& gw) {
    const double knots[5] = {0.0, 0.25, 0.75, 1.5, 2.0};
    double a6 = std::pow(alpha, 6);
    double a12 = a6 * a6;
    double re = 0.0, im = 0.0;
    for (int seg = 0; seg < 4; ++seg) {
        double lo = knots[seg], hi = knots[seg + 1];
        double mid = 0.5 * (lo + hi), h = 0.5 * (hi - lo);
        for (std::size_t i = 0; i < gx.size(); ++i) {
            double s = mid + h * gx[i];
            double p = 3.0 * s * s - 2.25 * s * s * s + 0.1875 * std::pow(s, 5);
            double s6 = std::pow(s, 6);
            double s12 = s6 * s6;
            double d = s12 + a12;
            re += h * gw[i] * p * s12 / d;
            im += h * gw[i] * p * (-a6 * s6) / d;
        }
    }
    return re * re + im * im;
}

static double g2_pulsed_delteil(double d_delteil_ueV, double U_ueV, double Gam_ueV, double tau_L_ps, std::size_t nt) {
    const double hbar_ueV_ps = 6.62607015e-34 / (2.0 * kPi * 1.602176634e-19) * 1.0e18;
    const double d_rot = -d_delteil_ueV;
    const double sigma_t = tau_L_ps / (2.0 * std::sqrt(2.0 * std::log(2.0)));
    const double tau_p = hbar_ueV_ps / Gam_ueV;
    const double T = std::max(6.5 * sigma_t, 9.0 * tau_p);
    const double dt = (2.0 * T) / static_cast<double>(nt - 1);
    const cd d_tilde(d_rot / hbar_ueV_ps, -0.5 * Gam_ueV / hbar_ueV_ps);
    const cd d2_tilde((2.0 * d_rot + U_ueV) / hbar_ueV_ps, -Gam_ueV / hbar_ueV_ps);
    const double inv_4sig2 = 1.0 / (4.0 * sigma_t * sigma_t);
    const cd neg_i(0.0, -1.0);
    const double rt2 = std::sqrt(2.0);
    std::vector<cd> c1(nt, cd(0.0, 0.0)), c2(nt, cd(0.0, 0.0));
    for (std::size_t k = 0; k + 1 < nt; ++k) {
        double tk = -T + static_cast<double>(k) * dt;
        cd s1 = c1[k], s2 = c2[k];
        double f1 = std::exp(-tk * tk * inv_4sig2);
        cd k1_1 = neg_i * d_tilde * s1 + neg_i * f1;
        cd k1_2 = neg_i * d2_tilde * s2 + neg_i * rt2 * f1 * s1;
        double tm = tk + 0.5 * dt;
        double fm = std::exp(-tm * tm * inv_4sig2);
        cd m1_1 = s1 + 0.5 * dt * k1_1, m1_2 = s2 + 0.5 * dt * k1_2;
        cd k2_1 = neg_i * d_tilde * m1_1 + neg_i * fm;
        cd k2_2 = neg_i * d2_tilde * m1_2 + neg_i * rt2 * fm * m1_1;
        cd m2_1 = s1 + 0.5 * dt * k2_1, m2_2 = s2 + 0.5 * dt * k2_2;
        cd k3_1 = neg_i * d_tilde * m2_1 + neg_i * fm;
        cd k3_2 = neg_i * d2_tilde * m2_2 + neg_i * rt2 * fm * m2_1;
        double tn = tk + dt;
        double fn = std::exp(-tn * tn * inv_4sig2);
        cd e1s = s1 + dt * k3_1, e2s = s2 + dt * k3_2;
        cd k4_1 = neg_i * d_tilde * e1s + neg_i * fn;
        cd k4_2 = neg_i * d2_tilde * e2s + neg_i * rt2 * fn * e1s;
        c1[k + 1] = s1 + (dt / 6.0) * (k1_1 + 2.0 * k2_1 + 2.0 * k3_1 + k4_1);
        c2[k + 1] = s2 + (dt / 6.0) * (k1_2 + 2.0 * k2_2 + 2.0 * k3_2 + k4_2);
    }
    std::vector<cd> dc2(nt);
    for (std::size_t k = 0; k < nt; ++k) dc2[k] = rt2 * c2[k] - c1[k] * c1[k];
    const cd lam = neg_i * d_tilde;
    const cd e1 = std::exp(lam * dt);
    const cd phi0 = (e1 - cd(1.0, 0.0)) / lam;
    const cd phi1 = (e1 * (lam * dt - cd(1.0, 0.0)) + cd(1.0, 0.0)) / (lam * lam * dt);
    std::vector<cd> I_tail(nt, cd(0.0, 0.0));
    for (std::size_t k = nt - 1; k-- > 0;) {
        cd av = std::conj(c1[k]), bv = std::conj(c1[k + 1]);
        I_tail[k] = e1 * I_tail[k + 1] + av * phi0 + (bv - av) * phi1;
    }
    double norm1 = 0.0, bb = 0.0, ab = 0.0;
    for (std::size_t k = 0; k < nt; ++k) {
        double w = (k == 0 || k + 1 == nt) ? 0.5 * dt : dt;
        norm1 += w * std::norm(c1[k]);
        bb += w * std::norm(dc2[k]);
        ab += w * (std::conj(c1[k]) * dc2[k] * I_tail[k]).real();
    }
    return 1.0 + ((2.0 * hbar_ueV_ps / Gam_ueV) * bb + 4.0 * ab) / (norm1 * norm1);
}

int main() {
    // T1: Eq. (S8), eta, G_crit, and Pauli f_3 (GL-64 on xi in [0, inf) via xi = tan(theta))
    const double G = 0.4155, k = 1.8, g = 0.2;
    const double Lam = std::sqrt(0.5 * g * (k + g) + G * G);
    const double Om = 2.0 * std::sqrt(G * Lam - 0.25 * g * g);
    const double eta = (Lam * Lam + G * G) / (Om * Lam);
    const double disc = 0.25 * (g * g * (k + g) * (k + g) + std::pow(g, 4));
    const double Gcrit = std::sqrt(0.5 * (-0.5 * g * (k + g) + std::sqrt(disc)));

    std::vector<double> gx, gw;
    gl_rule(64, gx, gw);
    double p3_int = 0.0;
    for (std::size_t i = 0; i < gx.size(); ++i) {
        double theta = 0.25 * kPi * (gx[i] + 1.0);
        double jac = 0.25 * kPi;
        double xi = std::tan(theta);
        double sec2 = 1.0 + xi * xi;
        double t = (xi * xi - 1.0) / sec2;
        double C1 = 4.0 * t;
        p3_int += jac * gw[i] * sec2 * std::pow(xi, 6) * std::pow(C1, 4) / std::pow(sec2, 12);
    }
    const double f3 = (9.0 * std::pow(2.0, 20) * 27.0 / (10.0 * 64.0)) * p3_int;

    // T2: Exact Lindblad steady state + finite-U dephased g^(2)(0)=0.5 thresholds + weak-drive pulsed Delteil 2019 check
    const double g2_deph = kerr_g2_lindblad(-0.4, 10.0, 1.0, 1.0, 1e-4, 5);
    const double g2_u5_f08 = kerr_g2_lindblad(0.0, 5.0, 1.0, 0.0, 0.8, 9);
    auto solve_u05_deph = [](double gp) {
        double lo = 0.5, hi = 12.0;
        for (int it = 0; it < 64; ++it) {
            double mid = 0.5 * (lo + hi);
            if (kerr_g2_lindblad(0.0, mid, 1.0, gp, 1e-4, 5) > 0.5) lo = mid; else hi = mid;
        }
        return 0.5 * (lo + hi);
    };
    const double deph_u05_0p5 = solve_u05_deph(0.5);
    const double deph_u05_1p0 = solve_u05_deph(1.0);
    const double deph_u05_2p0 = solve_u05_deph(2.0);
    const double hbar_ueV_ps = 6.62607015e-34 / (2.0 * kPi * 1.602176634e-19) * 1.0e18;
    const double Gam_del = hbar_ueV_ps / 11.0;
    const double tau_L_91 = 4.0 * std::log(2.0) * hbar_ueV_ps / 20.0;
    const double del_p_33 = g2_pulsed_delteil(-0.75 * Gam_del, 13.0, Gam_del, 33.0, 2001);
    const double del_p_91 = g2_pulsed_delteil(-0.75 * Gam_del, 13.0, Gam_del, tau_L_91, 2001);

    // T3: Sphere-averaged g^(2)(0) (incoherent AND coherent amplitude models) + bisection for alpha(0.5) + 30 um^3 sphere
    const double g2_alpha1 = sphere_avg_g2(1.0, gx, gw);
    const double g2_coh_alpha1 = sphere_coh_amp_g2(1.0, gx, gw);
    double lo = 0.5, hi = 2.0;
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (sphere_avg_g2(mid, gx, gw) > 0.5) lo = mid; else hi = mid;
    }
    const double alpha_05 = 0.5 * (lo + hi);
    double loc = 0.2, hic = 2.0;
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (loc + hic);
        if (sphere_coh_amp_g2(mid, gx, gw) > 0.5) loc = mid; else hic = mid;
    }
    const double alpha_coh_05 = 0.5 * (loc + hic);
    // Unified sphere 30 um^3 at n=25, gamma=50 ueV (Table I |M|=2: C6 = 25^11*(0.1257 + 0.03641*25 - 0.000666*625)*(h/e))
    const double h_over_e = 6.62607015e-34 / 1.602176634e-19;
    const double c6_25 = std::pow(25.0, 11) * (0.1257 + 0.03641 * 25.0 - 0.000666 * 625.0) * h_over_e;
    const double rb_25_50 = std::pow(c6_25 / 0.05, 1.0 / 6.0);
    const double R_30 = std::cbrt(90.0 / (4.0 * kPi));
    const double alpha_30 = rb_25_50 / R_30;
    const double g2_incoh_30 = sphere_avg_g2(alpha_30, gx, gw);
    const double g2_coh_30 = sphere_coh_amp_g2(alpha_30, gx, gw);

    // T4: Fano-EIT ratio Eq. (11) at b=0.5, gp=gamp=Dg2=1, Oms=0.5, gs=0.01 + DSP cubic root (delta_bw=0.02)
    const double b = 0.5, gp_c = 1.0, gamp = 1.0, Dg2 = 1.0, Oms = 0.5, gs = 0.01;
    const double r_om = b * Oms / gp_c;
    const double alpha0 = gp_c * gp_c / gamp + Dg2;
    const double eit_ratio = ((gs * (gp_c * gp_c + Dg2 * gamp) + std::pow(gp_c * r_om - Oms, 2) * Dg2) /
                              (gamp * (gs + r_om * r_om * Dg2) + Oms * Oms)) / alpha0;
    const double k_d = 0.2, gr_d = 0.005, G_d = 0.5, ge_d = 0.5, db_d = 0.02;
    const double A_bw = db_d * db_d * ge_d / (G_d * G_d);
    double xlo = 1e-12, xhi = 1.0;
    for (int it = 0; it < 120; ++it) {
        double xm = 0.5 * (xlo + xhi);
        double f = 2.0 * k_d * xm * xm * xm + (k_d + gr_d) * xm * xm - A_bw;
        if (f > 0.0) xhi = xm; else xlo = xm;
    }
    const double x_opt = 0.5 * (xlo + xhi);
    const double geff = (k_d * x_opt + gr_d + A_bw / x_opt) / (1.0 + x_opt);
    const double inherit = std::pow(1.0 / (1.0 + x_opt), 2) * (gr_d / geff);

    // T5: Pileup factor at f_rep=1e5 Hz, tau=13 us; SBR_min(0.5); HBT 5-sigma two-bin counts at g2=0.95 and opt-det u=1e-3
    const double geom_1e5 = 1.0 / std::expm1(1.0 / (1e5 * 13e-6));
    const double sbr_min_05 = 1.0 + std::sqrt(2.0);
    const double nc_095 = 25.0 * 0.95 * (1.0 + 0.95) / (0.05 * 0.05);
    const double u_c = 1.0e-3;
    const double d_opt_c = 0.25 * (std::sqrt(u_c * u_c + 4.0) - u_c);
    const double g2_opt_c = (d_opt_c * d_opt_c + 0.25) / ((d_opt_c + 0.5 * u_c) * (d_opt_c + 0.5 * u_c) + 0.25);
    const double nc_opt_u1e3 = 25.0 * g2_opt_c * (1.0 + g2_opt_c) / ((1.0 - g2_opt_c) * (1.0 - g2_opt_c));

    std::cout << std::setprecision(16)
              << "{\n"
              << "  \"schema\": \"pc-1570-cpp/1\",\n"
              << "  \"t1_G_crit_meV\": " << Gcrit << ",\n"
              << "  \"t1_Lambda_meV\": " << Lam << ",\n"
              << "  \"t1_Omega_meV\": " << Om << ",\n"
              << "  \"t1_eta\": " << eta << ",\n"
              << "  \"t1_pauli_f3\": " << f3 << ",\n"
              << "  \"t2_delteil_pulsed_m0p75_33ps\": " << del_p_33 << ",\n"
              << "  \"t2_delteil_pulsed_m0p75_91ps\": " << del_p_91 << ",\n"
              << "  \"t2_deph_u05_gp0p5\": " << deph_u05_0p5 << ",\n"
              << "  \"t2_deph_u05_gp1p0\": " << deph_u05_1p0 << ",\n"
              << "  \"t2_deph_u05_gp2p0\": " << deph_u05_2p0 << ",\n"
              << "  \"t2_g2_deph_U10_gp1\": " << g2_deph << ",\n"
              << "  \"t2_g2_coh_U5_F0p8\": " << g2_u5_f08 << ",\n"
              << "  \"t3_alpha_coh_amp_g2_0p5\": " << alpha_coh_05 << ",\n"
              << "  \"t3_alpha_g2_0p5\": " << alpha_05 << ",\n"
              << "  \"t3_g2_avg_alpha_1\": " << g2_alpha1 << ",\n"
              << "  \"t3_g2_coh_amp_30um3_n25_50ueV\": " << g2_coh_30 << ",\n"
              << "  \"t3_g2_coh_amp_alpha_1\": " << g2_coh_alpha1 << ",\n"
              << "  \"t3_g2_incoh_30um3_n25_50ueV\": " << g2_incoh_30 << ",\n"
              << "  \"t4_dsp_inherit_db0p02\": " << inherit << ",\n"
              << "  \"t4_dsp_x_opt_db0p02\": " << x_opt << ",\n"
              << "  \"t4_eit_ratio_b0p5\": " << eit_ratio << ",\n"
              << "  \"t5_geom_1e5\": " << geom_1e5 << ",\n"
              << "  \"t5_nc_5sigma_0p95_twobin\": " << nc_095 << ",\n"
              << "  \"t5_nc_5sigma_opt_u1e3_twobin\": " << nc_opt_u1e3 << ",\n"
              << "  \"t5_sbr_min_0p5\": " << sbr_min_05 << "\n"
              << "}\n";
    return 0;
}
