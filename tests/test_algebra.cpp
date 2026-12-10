#include <random>

#include "check.hpp"
#include "pacscfd/pacscfd.hpp"

using namespace pacscfd;

// Con Eigen verifichiamo che gli elementi costruiti in algebra.hpp
// li usiamo bene e che i nostri solutori (CG, FGMRES, wrapper LU/ILU) funzionino.

static SparseMatrix randomSparse(int n, unsigned seed, bool spd) {
  std::mt19937 g(seed);
  std::uniform_real_distribution<double> U(-1, 1);
  TripletList tb;
  for (int i = 0; i < n; ++i) {
    tb.emplace_back(i, i, 4.0 + (spd ? 0 : U(g)));
    for (int k = 0; k < 3; ++k) {
      const int j = std::uniform_int_distribution<int>(0, n - 1)(g);
      const double v = U(g);
      tb.emplace_back(i, j, v);
      if (spd) tb.emplace_back(j, i, v);
    }
  }
  return fromTriplets(n, n, tb);
}

void test_assembly_from_triplets() {
  TripletList tb{{0, 0, 1}, {0, 0, 2}, {2, 1, 5}, {1, 2, -1}};  // (0,0) duplicato -> somma
  SparseMatrix A = fromTriplets(3, 3, tb);
  CHECK_NEAR(A.coeff(0, 0), 3, 0);
  CHECK_NEAR(A.coeff(2, 1), 5, 0);
  CHECK_NEAR(A.coeff(0, 1), 0, 0);
  CHECK(A.nonZeros() == 3);
  Vec x(3);
  x << 1, 2, 3;
  Vec y = A * x;
  CHECK_NEAR(y[0], 3, 0);
  CHECK_NEAR(y[1], -3, 0);
  CHECK_NEAR(y[2], 10, 0);
  // blockDiag2 e Dirichlet
  SparseMatrix D = blockDiag2(A);
  CHECK(D.rows() == 6);
  CHECK_NEAR(D.coeff(3, 3), 3, 0);
  CHECK_NEAR(D.coeff(5, 4), 5, 0);
  CHECK_NEAR(D.coeff(0, 4), 0, 0);
  std::vector<char> mask{1, 0, 0, 0, 0, 0};
  applyDirichletToMatrix(D, mask);
  CHECK_NEAR(D.coeff(0, 0), 1, 0);
  CHECK_NEAR(D.coeff(3, 3), 3, 0);
  SparseMatrix P = randomSparse(10, 3, false);
  Vec r = rowSums(P);
  Vec ref = P * Vec::Ones(10);
  CHECK_NEAR((r - ref).norm(), 0, 1e-14);
}

void test_direct_lu() {
  for (unsigned seed = 1; seed <= 3; ++seed) {
    const int n = 200;
    SparseMatrix A = randomSparse(n, seed, false);
    std::mt19937 g(seed + 10);
    Vec xe(n);
    for (int i = 0; i < n; ++i) xe[i] = std::uniform_real_distribution<double>(-1, 1)(g);
    Vec b = A * xe;
    DirectLU lu(A);
    Vec x = lu.solve(b);
    CHECK_NEAR((x - xe).norm(), 0, 1e-10);
  }
  // matrice con zeri sulla diagonale (tipo punto-sella): il pivoting e' indispensabile
  TripletList tb{{0, 1, 1}, {1, 0, 1}, {2, 3, 2}, {3, 2, 2}, {0, 0, 0.0}};
  SparseMatrix S = fromTriplets(4, 4, tb);
  Vec rhs(4);
  rhs << 1, 2, 4, 6;
  Vec x = DirectLU(S).solve(rhs);
  CHECK_NEAR(x[0], 2, 1e-14);
  CHECK_NEAR(x[1], 1, 1e-14);
  CHECK_NEAR(x[2], 3, 1e-14);
  CHECK_NEAR(x[3], 2, 1e-14);
  // singolare -> eccezione leggibile
  TripletList ts{{0, 0, 1}, {1, 0, 1}};
  CHECK_THROWS(DirectLU(fromTriplets(2, 2, ts)), Error);
}

void test_krylov() {
  const int n = 400;
  SparseMatrix A = randomSparse(n, 5, true);
  Vec xe = Vec::Ones(n), b = A * xe, x = Vec::Zero(n);
  ILU ilu(A);
  ApplyFn pc = [&](const Vec& r, Vec& z) { ilu.solve(r, z); };
  auto st = cg(MatrixOperator(A), b, x, pc);
  CHECK(st.converged);
  CHECK_NEAR((x - xe).norm(), 0, 1e-8);
  SparseMatrix B = randomSparse(n, 6, false);
  Vec b2 = B * xe, x2 = Vec::Zero(n);
  auto st2 = fgmres(MatrixOperator(B), b2, x2, nullptr);
  CHECK(st2.converged);
  CHECK_NEAR((x2 - xe).norm(), 0, 1e-8);
  // GMRES con precondizionatore esatto converge in 1 iterazione
  DirectLU lu(B);
  Vec x3 = Vec::Zero(n);
  auto st3 = fgmres(MatrixOperator(B), b2, x3, [&](const Vec& r, Vec& z) { lu.solve(r, z); });
  CHECK(st3.converged && st3.iterations <= 2);
  // il nostro CG coincide con quello di Eigen (stessa soluzione, senza precondizionatore)
  Eigen::ConjugateGradient<SparseMatrix, Eigen::Lower | Eigen::Upper> ecg(A);
  ecg.setTolerance(1e-12);
  Vec xg = ecg.solve(b);
  Vec xm = Vec::Zero(n);
  cg(MatrixOperator(A), b, xm, nullptr);
  CHECK_NEAR((xg - xm).norm(), 0, 1e-8);
  // CG su sistema consistente semidefinito con proiezione (Laplaciano di Neumann 1D)
  const int m = 50;
  TripletList tb;
  for (int i = 0; i < m; ++i) {
    tb.emplace_back(i, i, (i == 0 || i == m - 1) ? 1.0 : 2.0);
    if (i > 0) tb.emplace_back(i, i - 1, -1);
    if (i < m - 1) tb.emplace_back(i, i + 1, -1);
  }
  SparseMatrix L = fromTriplets(m, m, tb);
  Vec rhs(m);
  for (int i = 0; i < m; ++i) rhs[i] = std::cos(M_PI * (i + 0.5) / m);
  rhs.array() -= rhs.mean();
  Vec p = Vec::Zero(m);
  KrylovOptions o;
  o.project = [](Vec& v) { v.array() -= v.mean(); };
  auto st4 = cg(MatrixOperator(L), rhs, p, nullptr, o);
  CHECK(st4.converged);
  CHECK_NEAR((L * p - rhs).norm(), 0, 1e-8);
}

// una famiglia polimorfica di prova per la factory
struct Shape {
  virtual ~Shape() = default;
  virtual double area() const = 0;
};
struct Unit : Shape {
  double area() const override { return 1.0; }
};
struct Square2 : Shape {
  explicit Square2(double s = 2.0) : s_(s) {}
  double area() const override { return s_ * s_; }
  double s_;
};
using ShapeFactory = Factory<Shape, std::string, double>;
namespace pacscfd {
void registerBuiltin(ShapeFactory& f) {
  f.add("unit", [](double) { return std::make_unique<Unit>(); });
}
}  // namespace pacscfd

void test_factory() {
  auto& F = ShapeFactory::instance();
  auto& F2 = ShapeFactory::instance();
  CHECK(&F == &F2);  // singleton
  CHECK(F.has("unit"));
  CHECK_NEAR(F.create("unit", 0.0)->area(), 1, 0);
  CHECK_THROWS(F.create("nonesiste", 1.0), InvalidInput);
}

int main() {
  RUN(test_assembly_from_triplets);
  RUN(test_direct_lu);
  RUN(test_krylov);
  RUN(test_factory);
  TEST_MAIN_END();
}
