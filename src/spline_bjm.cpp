// Spline BJM optimized numerical backend for the local Spline BJM reproduction.
//
// Batched subject-by-component Gaussian/posterior kernels with:
//   * covariance-state factorization reuse: Omega^{-1} and log|Omega| arrive
//     precomputed once per covariance state (finite / LTS) from R, and the
//     per-(subject, state) posterior precision Oinv + Z' R^{-1} Z is
//     factorized exactly once and reused across every finite node of that
//     subject and across every fused output of the pass;
//   * fused normal-equation accumulation: E-step weights and the
//     posterior-weighted GLS pieces (X' V^{-1} X, X' V^{-1} y) come from one
//     pass over the data at a fixed parameter state, which is mathematically
//     identical to the reference estep() -> mean_normal() sequence because
//     both evaluate the same z;
//   * fused posterior-moment accumulation: refreshed E-step weights and the
//     covariance M-step moments (E[b b'], residual expected squares) come
//     from one pass at the post-mean-update state, identical to the reference
//     estep() -> variance_update() sequence;
//   * deterministic, single-threaded accumulation in the reference order
//     (subjects ascending, finite nodes ascending, tail last), so repeated
//     calls on identical inputs are bitwise reproducible.
//
// Configuration logic (family normalization, covariance construction,
// packing / unpacking, optimization, smoothing) stays in R.  This file only
// consumes fully validated numeric arrays.
//
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
#include <vector>

using Eigen::LLT;
using Eigen::Map;
using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace {

const double kLog2Pi = std::log(2.0 * M_PI);
// Reference threshold from function 15: components with weight <= 1e-10 do
// not contribute to the mean or covariance accumulations.
const double kWeightFloor = 1e-10;

double llt_logdet(const LLT<MatrixXd>& factor) {
  return 2.0 * factor.matrixLLT().diagonal().array().log().sum();
}

void require_spd(const MatrixXd& value, LLT<MatrixXd>& factor,
                 const char* label) {
  MatrixXd symmetric = 0.5 * (value + value.transpose());
  factor.compute(symmetric);
  if (factor.info() != Eigen::Success) {
    Rcpp::stop("%s must be positive definite.", label);
  }
}

// One covariance state: everything that is constant across subjects.
struct CovState {
  MatrixXd Oinv;    // q x q
  double logdetO;
  VectorXd rvar;    // length K, per-marker residual variance
};

// Per-(subject, state) reusable factorization products.
struct SubjectState {
  bool ready = false;
  VectorXd rinv;        // n
  double logdetR = 0.0;
  MatrixXd C;           // q x q posterior covariance
  double logdetM = 0.0; // log det of the posterior precision
  VectorXd Ry;          // n      (mean pass)  R^{-1} y
  VectorXd cy;          // q      (mean pass)  C Z' R^{-1} y
  VectorXd v;           // n      (variance pass) diag(Z C Z')
};

void build_subject_state(const Map<MatrixXd>& Z,
                         const Map<VectorXd>& y,
                         const Rcpp::IntegerVector& mk,
                         const CovState& cs,
                         bool need_mean,
                         bool need_variance,
                         SubjectState& st) {
  const int n = Z.rows();
  const int q = Z.cols();
  st.rinv.resize(n);
  double logdetR = 0.0;
  for (int j = 0; j < n; ++j) {
    const double variance = cs.rvar[mk[j] - 1];
    st.rinv[j] = 1.0 / variance;
    logdetR += std::log(variance);
  }
  st.logdetR = logdetR;
  MatrixXd RZ = st.rinv.asDiagonal() * Z;
  MatrixXd precision = cs.Oinv;
  precision.noalias() += Z.transpose() * RZ;
  LLT<MatrixXd> factor;
  require_spd(precision, factor, "posterior precision");
  st.C = factor.solve(MatrixXd::Identity(q, q));
  st.logdetM = llt_logdet(factor);
  if (need_mean) {
    st.Ry = st.rinv.cwiseProduct(y);
    st.cy.noalias() = st.C * (Z.transpose() * st.Ry);
  }
  if (need_variance) {
    MatrixXd ZC = Z * st.C;
    st.v = ZC.cwiseProduct(Z).rowwise().sum();
  }
  st.ready = true;
}

VectorXd finite_mean(const Map<MatrixXd>& A,
                     const Map<VectorXd>& basis,
                     const Map<VectorXd>& theta,
                     int df,
                     int M) {
  Eigen::Map<const MatrixXd> Theta(theta.data(), df, M);
  return A * (Theta.transpose() * basis);
}

// Marginal Gaussian log likelihood of one component; also returns the
// residual r and the projected score s = Z' R^{-1} r for reuse.
double component_ll(const Map<VectorXd>& y,
                    const Map<MatrixXd>& Z,
                    const VectorXd& mean,
                    const CovState& cs,
                    const SubjectState& st,
                    VectorXd& r_out,
                    VectorXd& s_out) {
  const int n = y.size();
  r_out.noalias() = y - mean;
  VectorXd Rr = st.rinv.cwiseProduct(r_out);
  s_out.noalias() = Z.transpose() * Rr;
  VectorXd msol = st.C * s_out;
  const double quad = r_out.dot(Rr) - s_out.dot(msol);
  return -0.5 * (static_cast<double>(n) * kLog2Pi +
                 st.logdetR + cs.logdetO + st.logdetM + quad);
}

void small_gls(const Map<MatrixXd>& A,
               const Map<MatrixXd>& Z,
               const SubjectState& st,
               MatrixXd& G,
               VectorXd& r) {
  MatrixXd RA = st.rinv.asDiagonal() * A;
  MatrixXd T = Z.transpose() * RA;
  MatrixXd CT = st.C * T;
  G.noalias() = A.transpose() * RA;
  G.noalias() -= T.transpose() * CT;
  r.noalias() = A.transpose() * st.Ry;
  r.noalias() -= T.transpose() * st.cy;
}

void accumulate_finite_mean(const Map<VectorXd>& basis,
                            const MatrixXd& G,
                            const VectorXd& r,
                            double weight,
                            int df,
                            int M,
                            MatrixXd& normal,
                            VectorXd& rhs) {
  const MatrixXd bb = basis * basis.transpose();
  for (int a = 0; a < M; ++a) {
    rhs.segment(a * df, df).noalias() += weight * r[a] * basis;
    for (int c = 0; c < M; ++c) {
      normal.block(a * df, c * df, df, df).noalias() +=
        weight * G(a, c) * bb;
    }
  }
}

void accumulate_tail_mean(const MatrixXd& G,
                          const VectorXd& r,
                          double weight,
                          MatrixXd& normal,
                          VectorXd& rhs) {
  normal.noalias() += weight * G;
  rhs.noalias() += weight * r;
}

void accumulate_variance(const Map<VectorXd>& y,
                         const Map<MatrixXd>& Z,
                         const VectorXd& mean,
                         const Rcpp::IntegerVector& mk,
                         const SubjectState& st,
                         double weight,
                         int nr,
                         MatrixXd& Mb,
                         double& sw,
                         VectorXd& num,
                         VectorXd& den,
                         VectorXd& comp_num,
                         VectorXd& comp_den) {
  const int n = y.size();
  VectorXd r = y - mean;
  VectorXd Rr = st.rinv.cwiseProduct(r);
  VectorXd s = Z.transpose() * Rr;
  VectorXd m = st.C * s;
  Mb.noalias() += weight * st.C;
  Mb.noalias() += weight * (m * m.transpose());
  sw += weight;
  VectorXd e = r;
  e.noalias() -= Z * m;
  comp_num.setZero();
  comp_den.setZero();
  for (int j = 0; j < n; ++j) {
    const int bin = (nr == 1) ? 0 : (mk[j] - 1);
    comp_num[bin] += e[j] * e[j] + st.v[j];
    comp_den[bin] += 1.0;
  }
  num.noalias() += weight * comp_num;
  den.noalias() += weight * comp_den;
}

}  // namespace

// Batched subject-by-component pass over the complete mixture.
//
// `subjects` is a list of per-subject lists prepared and validated in R:
//   y (numeric n), Z (n x q), mk (integer n, values 1..K),
//   A (n x nE base design), Bf (list of length-df spline bases),
//   p (finite-node prior masses), and tail (LTS prior mass).
// Covariance states arrive prefactorized from R (Omega^{-1}, log|Omega|,
// per-marker residual variances) once per state, not once per component.
//
// Always returns the E-step quantities (ll, W, wE) evaluated at
// (theta_finite, theta_tail).  With compute_mean, additionally accumulates
// the posterior-weighted normal equations; with compute_variance, the
// covariance M-step moments split by regime.
// [[Rcpp::export]]
Rcpp::List cpp_sbjm_batch(Rcpp::List subjects,
                            const Eigen::Map<Eigen::MatrixXd> Oinv_finite,
                            double logdetO_finite,
                            const Eigen::Map<Eigen::VectorXd> rvar_finite,
                            const Eigen::Map<Eigen::MatrixXd> Oinv_lts,
                            double logdetO_lts,
                            const Eigen::Map<Eigen::VectorXd> rvar_lts,
                            const Eigen::Map<Eigen::VectorXd> theta_finite,
                            const Eigen::Map<Eigen::VectorXd> theta_tail,
                            int nr,
                            bool compute_mean,
                            bool compute_variance,
                            bool omega_trend_active,
                            const Eigen::Map<Eigen::VectorXd> omega_trend_slope,
                            bool residual_trend_active,
                            const Eigen::Map<Eigen::VectorXd> residual_trend_slope) {
  const int N = subjects.size();
  const int nD = theta_finite.size();
  const int nE = theta_tail.size();
  const int K = rvar_finite.size();
  const int q = Oinv_finite.rows();
  if (N < 1) Rcpp::stop("batch kernel needs at least one subject.");
  Rcpp::List first_subject = subjects[0];
  Rcpp::NumericMatrix first_design = first_subject["A"];
  const int M = first_design.ncol();
  if (M < 1 || nD < 1 || nD % M != 0 || !(nE == 0 || nE == M)) {
    Rcpp::stop("finite coefficients must match the base design; LTS count must be zero or its width.");
  }
  const int df = nD / M;
  const bool trend_active = omega_trend_active || residual_trend_active;
  if (Oinv_finite.cols() != q || Oinv_lts.rows() != q ||
      Oinv_lts.cols() != q || rvar_lts.size() != K ||
      !(nr == 1 || nr == K) || q < 1 || K < 1 || nD < 1 ||
      !std::isfinite(logdetO_finite) || !std::isfinite(logdetO_lts)) {
    Rcpp::stop("batch kernel covariance-state inputs do not agree.");
  }
  if (omega_trend_active &&
      (omega_trend_slope.size() != K ||
       !omega_trend_slope.allFinite() || q % K != 0)) {
    Rcpp::stop("omega trend must have one finite slope per marker.");
  }
  if (residual_trend_active &&
      (residual_trend_slope.size() != K ||
       !residual_trend_slope.allFinite())) {
    Rcpp::stop("residual trend must have K finite slopes.");
  }
  if (trend_active && compute_variance) {
    Rcpp::stop("trend covariance moments are updated by the component kernel.");
  }

  CovState state_finite{MatrixXd(Oinv_finite), logdetO_finite,
                        VectorXd(rvar_finite)};
  CovState state_lts{MatrixXd(Oinv_lts), logdetO_lts, VectorXd(rvar_lts)};
  VectorXd omega_coordinate_slope = VectorXd::Zero(q);
  if (omega_trend_active) {
    const int block_size = q / K;
    for (int m = 0; m < K; ++m) {
      omega_coordinate_slope.segment(m * block_size, block_size)
        .setConstant(omega_trend_slope[m]);
    }
  }

  Rcpp::List W_out(N);
  Rcpp::NumericVector wE_out(N);
  double ll_total = 0.0;
  Rcpp::NumericVector ll_subject(N);

  MatrixXd Aff, Aee;
  VectorXd bf, be;
  if (compute_mean) {
    Aff = MatrixXd::Zero(nD, nD);
    bf = VectorXd::Zero(nD);
    Aee = MatrixXd::Zero(nE, nE);
    be = VectorXd::Zero(nE);
  }
  MatrixXd Mb_finite, Mb_lts;
  double sw_finite = 0.0, sw_lts = 0.0;
  VectorXd num_finite, den_finite, num_lts, den_lts, comp_num, comp_den;
  if (compute_variance) {
    Mb_finite = MatrixXd::Zero(q, q);
    Mb_lts = MatrixXd::Zero(q, q);
    num_finite = VectorXd::Zero(nr);
    den_finite = VectorXd::Zero(nr);
    num_lts = VectorXd::Zero(nr);
    den_lts = VectorXd::Zero(nr);
    comp_num = VectorXd::Zero(nr);
    comp_den = VectorXd::Zero(nr);
  }

  VectorXd r_buffer, s_buffer;
  std::vector<double> lp;
  std::vector<double> weights;

  for (int s = 0; s < N; ++s) {
    Rcpp::List subj = subjects[s];
    const Map<VectorXd> y(Rcpp::as<Map<VectorXd> >(subj["y"]));
    const Map<MatrixXd> Z(Rcpp::as<Map<MatrixXd> >(subj["Z"]));
    Rcpp::IntegerVector mk = subj["mk"];
    const Map<MatrixXd> A(Rcpp::as<Map<MatrixXd> >(subj["A"]));
    Rcpp::List Bf = subj["Bf"];
    Rcpp::NumericVector node_time = subj["u"];
    Rcpp::NumericVector prior = subj["p"];
    const double tail_prior = Rcpp::as<double>(subj["tail"]);
    const int n = y.size();
    const int nf = Bf.size();
    const bool has_tail = tail_prior > 0.0;
    if (nE == 0 && tail_prior != 0.0) {
      Rcpp::stop("no-LTS batches cannot contain aggregate tail mass.");
    }
    if (Z.rows() != n || Z.cols() != q || A.rows() != n ||
        A.cols() != M || mk.size() != n ||
        prior.size() != nf || node_time.size() != nf ||
        (nf + (has_tail ? 1 : 0)) < 1) {
      Rcpp::stop("batch kernel subject %d has inconsistent dimensions.",
                 s + 1);
    }

    auto finite_node_state = [&](int k) {
      MatrixXd node_Oinv = state_finite.Oinv;
      double node_logdetO = state_finite.logdetO;
      if (omega_trend_active) {
        VectorXd inverse_multiplier =
          (-0.5 * omega_coordinate_slope.array() * node_time[k]).exp();
        node_Oinv = inverse_multiplier.asDiagonal() *
          state_finite.Oinv * inverse_multiplier.asDiagonal();
        node_logdetO += omega_coordinate_slope.sum() * node_time[k];
      }
      VectorXd node_rvar = state_finite.rvar;
      if (residual_trend_active) {
        node_rvar.array() *=
          (residual_trend_slope.array() * node_time[k]).exp();
      }
      return CovState{
        node_Oinv, node_logdetO, node_rvar
      };
    };

    SubjectState st_finite, st_tail;
    std::vector<SubjectState> st_finite_trend;
    if (nf > 0) {
      if (trend_active) {
        st_finite_trend.resize(nf);
        for (int k = 0; k < nf; ++k) {
          CovState node_state = finite_node_state(k);
          build_subject_state(Z, y, mk, node_state, compute_mean, false,
                              st_finite_trend[k]);
        }
      } else {
        build_subject_state(Z, y, mk, state_finite, compute_mean,
                            compute_variance, st_finite);
      }
    }
    if (has_tail) {
      build_subject_state(Z, y, mk, state_lts, compute_mean,
                          compute_variance, st_tail);
    }

    MatrixXd G_finite, G_tail;
    VectorXd r_small_finite, r_small_tail;
    if (compute_mean && nf > 0 && !trend_active) {
      G_finite.resize(M, M);
      r_small_finite.resize(M);
      small_gls(A, Z, st_finite, G_finite, r_small_finite);
    }
    if (compute_mean && has_tail) {
      G_tail.resize(M, M);
      r_small_tail.resize(M);
      small_gls(A, Z, st_tail, G_tail, r_small_tail);
    }

    // Pass 1: component log masses in reference order (nodes, then tail).
    lp.clear();
    for (int k = 0; k < nf; ++k) {
      const Map<VectorXd> basis(Rcpp::as<Map<VectorXd> >(Bf[k]));
      if (basis.size() != df) {
        Rcpp::stop("batch kernel subject %d node %d basis is misshaped.",
                   s + 1, k + 1);
      }
      CovState node_state = finite_node_state(k);
      const SubjectState& finite_state = trend_active
        ? st_finite_trend[k] : st_finite;
      const VectorXd mean = finite_mean(A, basis, theta_finite, df, M);
      const double ll = component_ll(y, Z, mean, node_state,
                                     finite_state, r_buffer, s_buffer);
      if (nE == 0 && !std::isfinite(ll)) {
        Rcpp::stop("invalid no-LTS component at subject %d node %d; no mass was discarded.", s + 1, k + 1);
      }
      lp.push_back(ll + std::log(prior[k]));
    }
    if (has_tail) {
      const VectorXd mean = A * theta_tail;
      const double ll = component_ll(y, Z, mean, state_lts,
                                     st_tail, r_buffer, s_buffer);
      lp.push_back(ll + std::log(tail_prior));
    }

    // Log-sum-exp normalization in the reference accumulation order.
    double mx = lp[0];
    for (std::size_t c = 1; c < lp.size(); ++c) {
      if (lp[c] > mx) mx = lp[c];
    }
    double sum_exp = 0.0;
    for (std::size_t c = 0; c < lp.size(); ++c) {
      sum_exp += std::exp(lp[c] - mx);
    }
    const double norm = mx + std::log(sum_exp);
    weights.assign(lp.size(), 0.0);
    for (std::size_t c = 0; c < lp.size(); ++c) {
      weights[c] = std::exp(lp[c] - norm);
    }
    Rcpp::NumericVector W_subject(nf);
    for (int k = 0; k < nf; ++k) W_subject[k] = weights[k];
    W_out[s] = W_subject;
    wE_out[s] = has_tail ? weights[nf] : 0.0;
    ll_total += norm;
    ll_subject[s] = norm;

    if (!compute_mean && !compute_variance) continue;

    // Pass 2: weighted accumulation, skipping the reference weight floor.
    for (int k = 0; k < nf; ++k) {
      const double w = weights[k];
      if (w <= kWeightFloor) continue;
      const Map<VectorXd> basis(Rcpp::as<Map<VectorXd> >(Bf[k]));
      const SubjectState& finite_state = trend_active
        ? st_finite_trend[k] : st_finite;
      if (compute_mean) {
        if (trend_active) {
          MatrixXd G_node(M, M);
          VectorXd r_node(M);
          small_gls(A, Z, finite_state, G_node, r_node);
          accumulate_finite_mean(
            basis, G_node, r_node, w, df, M, Aff, bf
          );
        } else {
          accumulate_finite_mean(
            basis, G_finite, r_small_finite, w, df, M, Aff, bf
          );
        }
      }
      if (compute_variance) {
        const VectorXd mean = finite_mean(A, basis, theta_finite, df, M);
        accumulate_variance(y, Z, mean, mk, finite_state, w, nr,
                            Mb_finite, sw_finite, num_finite, den_finite,
                            comp_num, comp_den);
      }
    }
    if (has_tail && wE_out[s] > kWeightFloor) {
      const double w = wE_out[s];
      if (compute_mean) {
        accumulate_tail_mean(G_tail, r_small_tail, w, Aee, be);
      }
      if (compute_variance) {
        const VectorXd mean = A * theta_tail;
        accumulate_variance(y, Z, mean, mk, st_tail, w, nr,
                            Mb_lts, sw_lts, num_lts, den_lts,
                            comp_num, comp_den);
      }
    }
  }

  Rcpp::List result = Rcpp::List::create(
    Rcpp::Named("ll") = ll_total,
    Rcpp::Named("ll_subject") = ll_subject,
    Rcpp::Named("W") = W_out,
    Rcpp::Named("wE") = wE_out
  );
  if (compute_mean) {
    result["Aff"] = Aff;
    result["bf"] = bf;
    result["Aee"] = Aee;
    result["be"] = be;
  }
  if (compute_variance) {
    result["Mb_finite"] = Mb_finite;
    result["Mb_lts"] = Mb_lts;
    result["sw_finite"] = sw_finite;
    result["sw_lts"] = sw_lts;
    result["num_finite"] = num_finite;
    result["den_finite"] = den_finite;
    result["num_lts"] = num_lts;
    result["den_lts"] = den_lts;
  }
  return result;
}

// ---------------------------------------------------------------------------
// Drop-in per-component kernels.
//
// These match the contract of src/sbjm_gaussian.cpp exactly, so this backend
// environment can also be installed through the documented
// options(sbjm.cpp_backend = ..., sbjm.use_cpp = TRUE) hook consumed by
// functions 12, 13, and 15 of the reference implementation.
// ---------------------------------------------------------------------------

// One Gaussian component, optionally fused with its marginal GLS equations.
// R is either a positive variance vector or a positive-definite matrix.
// [[Rcpp::export]]
Rcpp::List cpp_sbjm_gaussian_kernel(
    const Eigen::VectorXd& r,
    const Eigen::MatrixXd& Z,
    SEXP R,
    const Eigen::MatrixXd& Oinv,
    double logdetO,
    Rcpp::Nullable<Rcpp::NumericMatrix> X = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> y = R_NilValue,
    bool return_rinv = true) {
  const int n = r.size();
  const int q = Z.cols();
  if (Z.rows() != n || q < 1 ||
      Oinv.rows() != q || Oinv.cols() != q ||
      !std::isfinite(logdetO)) {
    Rcpp::stop("Gaussian kernel dimensions do not agree.");
  }

  const bool matrix_R = Rf_isMatrix(R);
  MatrixXd Rinv_matrix;
  VectorXd Rinv_vector;
  MatrixXd RZ;
  VectorXd Rr;
  double logdetR = 0.0;

  if (matrix_R) {
    MatrixXd Rmat = Rcpp::as<MatrixXd>(R);
    if (Rmat.rows() != n || Rmat.cols() != n) {
      Rcpp::stop("matrix R must be n by n.");
    }
    LLT<MatrixXd> factor_R;
    require_spd(Rmat, factor_R, "R");
    Rinv_matrix = factor_R.solve(MatrixXd::Identity(n, n));
    logdetR = llt_logdet(factor_R);
    RZ.noalias() = Rinv_matrix * Z;
    Rr.noalias() = Rinv_matrix * r;
  } else {
    Rinv_vector = Rcpp::as<VectorXd>(R);
    if (Rinv_vector.size() != n ||
        (Rinv_vector.array() <= 0.0).any() ||
        !Rinv_vector.allFinite()) {
      Rcpp::stop("vector R must contain n positive residual variances.");
    }
    logdetR = Rinv_vector.array().log().sum();
    Rinv_vector = Rinv_vector.cwiseInverse();
    RZ = Rinv_vector.asDiagonal() * Z;
    Rr = Rinv_vector.cwiseProduct(r);
  }

  MatrixXd ZtRZ = Z.transpose() * RZ;
  VectorXd ZtRr = Z.transpose() * Rr;
  MatrixXd precision = Oinv + ZtRZ;
  LLT<MatrixXd> factor_precision;
  require_spd(precision, factor_precision, "posterior precision");
  MatrixXd C = factor_precision.solve(MatrixXd::Identity(q, q));
  VectorXd m = C * ZtRr;

  const double quadratic = r.dot(Rr) - ZtRr.dot(m);
  const double logdet = logdetR + logdetO + llt_logdet(factor_precision);
  const double ll = -0.5 * (
    static_cast<double>(n) * kLog2Pi + logdet + quadratic
  );

  Rcpp::List result = Rcpp::List::create(
    Rcpp::Named("ll") = ll,
    Rcpp::Named("C") = C,
    Rcpp::Named("m") = m,
    Rcpp::Named("ZtRZ") = ZtRZ
  );

  if (return_rinv) {
    result["Rinv"] = matrix_R
      ? Rcpp::wrap(Rinv_matrix)
      : Rcpp::wrap(Rinv_vector);
  }

  const bool has_X = X.isNotNull();
  const bool has_y = y.isNotNull();
  if (has_X != has_y) {
    Rcpp::stop("X and y must either both be supplied or both be NULL.");
  }
  if (has_X) {
    MatrixXd design = Rcpp::as<MatrixXd>(X);
    VectorXd response = Rcpp::as<VectorXd>(y);
    if (design.rows() != n || response.size() != n) {
      Rcpp::stop("X and y have incompatible dimensions.");
    }
    MatrixXd RX;
    VectorXd Ry;
    if (matrix_R) {
      RX.noalias() = Rinv_matrix * design;
      Ry.noalias() = Rinv_matrix * response;
    } else {
      RX = Rinv_vector.asDiagonal() * design;
      Ry = Rinv_vector.cwiseProduct(response);
    }
    MatrixXd ZtRX = Z.transpose() * RX;
    VectorXd ZtRy = Z.transpose() * Ry;
    MatrixXd CZtRX = C * ZtRX;
    result["XtVX"] =
      MatrixXd(design.transpose() * RX - ZtRX.transpose() * CZtRX);
    result["XtVy"] =
      VectorXd(design.transpose() * Ry - ZtRX.transpose() * (C * ZtRy));
  }
  return result;
}

// Marginal GLS equations when posterior covariance C is already available.
// Rinv is either a positive inverse-variance vector or an n by n matrix.
// [[Rcpp::export]]
Rcpp::List cpp_sbjm_gls_kernel(
    const Eigen::MatrixXd& X,
    const Eigen::VectorXd& y,
    const Eigen::MatrixXd& Z,
    SEXP Rinv,
    const Eigen::MatrixXd& C) {
  const int n = X.rows();
  if (y.size() != n || Z.rows() != n ||
      C.rows() != Z.cols() || C.cols() != Z.cols()) {
    Rcpp::stop("GLS kernel dimensions do not agree.");
  }

  MatrixXd RX;
  VectorXd Ry;
  if (Rf_isMatrix(Rinv)) {
    MatrixXd inverse = Rcpp::as<MatrixXd>(Rinv);
    if (inverse.rows() != n || inverse.cols() != n) {
      Rcpp::stop("matrix Rinv must be n by n.");
    }
    RX.noalias() = inverse * X;
    Ry.noalias() = inverse * y;
  } else {
    VectorXd inverse = Rcpp::as<VectorXd>(Rinv);
    if (inverse.size() != n ||
        (inverse.array() <= 0.0).any() ||
        !inverse.allFinite()) {
      Rcpp::stop("vector Rinv must contain n positive inverse variances.");
    }
    RX = inverse.asDiagonal() * X;
    Ry = inverse.cwiseProduct(y);
  }

  MatrixXd ZtRX = Z.transpose() * RX;
  VectorXd ZtRy = Z.transpose() * Ry;
  MatrixXd CZtRX = C * ZtRX;
  return Rcpp::List::create(
    Rcpp::Named("XtVX") =
      MatrixXd(X.transpose() * RX - ZtRX.transpose() * CZtRX),
    Rcpp::Named("XtVy") =
      VectorXd(X.transpose() * Ry - ZtRX.transpose() * (C * ZtRy))
  );
}
