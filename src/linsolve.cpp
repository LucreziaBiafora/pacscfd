#include "pacscfd/linsolve.hpp"

#include <algorithm>
#include <cmath>

namespace pacscfd {


void DirectLU::factorize(const SparseMatrix& A) {
  PACS_REQUIRE(A.rows() == A.cols(), "DirectLU: matrice non quadrata");
  n_ = static_cast<int>(A.rows());
  ColMatrix Ac = A;  // SparseLU lavora per colonne
  lu_ = std::make_shared<Eigen::SparseLU<ColMatrix>>();
  lu_->analyzePattern(Ac);
  lu_->factorize(Ac);
  PACS_REQUIRE(lu_->info() == Eigen::Success, "DirectLU: fattorizzazione fallita (matrice singolare?)");
}

void DirectLU::solve(const Vec& b, Vec& x) const {
  PACS_REQUIRE(factored(), "DirectLU::solve: matrice non fattorizzata");
  PACS_REQUIRE(static_cast<int>(b.size()) == n_, "DirectLU::solve: b di dimensione errata");
  x = lu_->solve(b);
}

void ILU::factorize(const SparseMatrix& A, double dropTol, double fill) {
  ilu_ = std::make_shared<Eigen::IncompleteLUT<double>>();
  ilu_->setDroptol(dropTol);
  ilu_->setFillfactor(static_cast<int>(fill));
  ilu_->compute(A);
  PACS_REQUIRE(ilu_->info() == Eigen::Success, "ILU: fattorizzazione fallita");
}

void ILU::solve(const Vec& r, Vec& z) const { z = ilu_->solve(r); }

SolveStats cg(const LinearOperator& A, const Vec& b, Vec& x, const ApplyFn& pc,
              const KrylovOptions& opt) {
  const int n = A.rows();
  PACS_REQUIRE(static_cast<int>(b.size()) == n, "cg: b di dimensione errata");
  if (static_cast<int>(x.size()) != n) x = Vec::Zero(n);
  SolveStats st;
  Vec r = Vec::Zero(n), z = Vec::Zero(n), p = Vec::Zero(n), Ap = Vec::Zero(n);
  A.apply(x, Ap);
  r = b - Ap;
  if (opt.project) opt.project(r);
  const double nb = std::max(b.norm(), 1e-300);
  double nr = r.norm();
  st.initialResidual = nr;
  const double tol = std::max(opt.atol, opt.rtol * nb);
  if (nr <= tol) {
    st.converged = true;
    st.finalResidual = nr;
    return st;
  }
  if (pc) pc(r, z); else z = r;
  if (opt.project) opt.project(z);
  p = z;
  double rz = r.dot(z);
  for (int it = 1; it <= opt.maxit; ++it) {
    A.apply(p, Ap);
    const double pAp = p.dot(Ap);
    if (!(pAp > 0.0)) {  // perdita di definita positivita' (o NaN)
      st.iterations = it;
      st.finalResidual = nr;
      return st;
    }
    const double alpha = rz / pAp;
    x += alpha * p;
    r -= alpha * Ap;
    if (opt.project) opt.project(r);
    nr = r.norm();
    st.history.push_back(nr / nb);
    st.iterations = it;
    if (nr <= tol) {
      st.converged = true;
      break;
    }
    if (pc) pc(r, z); else z = r;
    if (opt.project) opt.project(z);
    const double rz_new = r.dot(z);
    const double beta = rz_new / rz;
    rz = rz_new;
    p = z + beta * p;
  }
  st.finalResidual = nr;
  if (opt.project) opt.project(x);
  return st;
}

SolveStats fgmres(const LinearOperator& A, const Vec& b, Vec& x, const ApplyFn& pc,
                  const KrylovOptions& opt) {
  const int n = A.rows();
  PACS_REQUIRE(static_cast<int>(b.size()) == n, "fgmres: b di dimensione errata");
  if (static_cast<int>(x.size()) != n) x = Vec::Zero(n);
  const int m = std::max(1, std::min(opt.restart, n));
  SolveStats st;
  const double nb = std::max(b.norm(), 1e-300);
  const double tol = std::max(opt.atol, opt.rtol * nb);

  std::vector<Vec> V(m + 1), Z(m);
  std::vector<std::vector<double>> H(m + 1, std::vector<double>(m, 0.0));
  std::vector<double> cs(m), sn(m), g(m + 1);
  Vec r = Vec::Zero(n), w = Vec::Zero(n);
  bool first = true;
  int total = 0;
  while (total < opt.maxit) {
    A.apply(x, w);
    r = b - w;
    if (opt.project) opt.project(r);
    double beta = r.norm();
    if (first) {
      st.initialResidual = beta;
      first = false;
    }
    st.finalResidual = beta;
    if (beta <= tol) {
      st.converged = true;
      return st;
    }
    V[0] = r / beta;
    std::fill(g.begin(), g.end(), 0.0);
    g[0] = beta;
    int k = 0;
    for (; k < m && total < opt.maxit; ++k, ++total) {
      if (pc) pc(V[k], Z[k]); else Z[k] = V[k];
      A.apply(Z[k], w);
      if (opt.project) opt.project(w);
      for (int i = 0; i <= k; ++i) {  // Gram-Schmidt modificato
        H[i][k] = w.dot(V[i]);
        w -= H[i][k] * V[i];
      }
      H[k + 1][k] = w.norm();
      if (H[k + 1][k] > 1e-300) V[k + 1] = w / H[k + 1][k]; else V[k + 1] = Vec::Zero(n);
      for (int i = 0; i < k; ++i) {  // rotazioni precedenti
        const double t = cs[i] * H[i][k] + sn[i] * H[i + 1][k];
        H[i + 1][k] = -sn[i] * H[i][k] + cs[i] * H[i + 1][k];
        H[i][k] = t;
      }
      const double d = std::hypot(H[k][k], H[k + 1][k]);
      cs[k] = d > 0 ? H[k][k] / d : 1.0;
      sn[k] = d > 0 ? H[k + 1][k] / d : 0.0;
      H[k][k] = d;
      H[k + 1][k] = 0.0;
      g[k + 1] = -sn[k] * g[k];
      g[k] = cs[k] * g[k];
      const double res = std::abs(g[k + 1]);
      st.history.push_back(res / nb);
      st.finalResidual = res;
      if (res <= tol) {
        ++k;
        ++total;
        break;
      }
    }
    // risolvi il sistema triangolare H y = g e aggiorna x = x + Z y
    std::vector<double> y(k, 0.0);
    for (int i = k - 1; i >= 0; --i) {
      double s = g[i];
      for (int j = i + 1; j < k; ++j) s -= H[i][j] * y[j];
      y[i] = s / H[i][i];
    }
    for (int i = 0; i < k; ++i) x += y[i] * Z[i];
    st.iterations = total;
    if (st.finalResidual <= tol) {
      // verifica con il residuo vero
      A.apply(x, w);
      r = b - w;
      if (opt.project) opt.project(r);
      st.finalResidual = r.norm();
      if (st.finalResidual <= std::max(tol, 10 * tol)) {
        st.converged = true;
        return st;
      }
    }
  }
  st.iterations = total;
  return st;
}

}  // namespace pacscfd
