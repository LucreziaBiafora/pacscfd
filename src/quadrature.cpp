#include "pacscfd/quadrature.hpp"

#include <cmath>

namespace pacscfd {

void TabulatedTriangleRule::addOrbit3(double a, double w) {
  const double b = 1.0 - 2.0 * a;
  pts_.push_back({a, a, b});
  pts_.push_back({a, b, a});
  pts_.push_back({b, a, a});
  for (int i = 0; i < 3; ++i) w_.push_back(w);
}
void TabulatedTriangleRule::addCentroid(double w) {
  pts_.push_back({1.0 / 3, 1.0 / 3, 1.0 / 3});
  w_.push_back(w);
}
void TabulatedTriangleRule::addOrbit6(double a, double b, double w) {
  const double c = 1.0 - a - b;
  const double p[6][3] = {{a, b, c}, {a, c, b}, {b, a, c}, {b, c, a}, {c, a, b}, {c, b, a}};
  for (auto& q : p) {
    pts_.push_back({q[0], q[1], q[2]});
    w_.push_back(w);
  }
}

TriCentroid::TriCentroid() : CloneableTriangleRule<TriCentroid>(1) { addCentroid(1.0); }

TriDegree2::TriDegree2() : CloneableTriangleRule<TriDegree2>(2) { addOrbit3(1.0 / 6, 1.0 / 3); }

TriDegree4::TriDegree4() : CloneableTriangleRule<TriDegree4>(4) {
  // Dunavant, 6 punti
  addOrbit3(0.445948490915965, 0.223381589678011);
  addOrbit3(0.091576213509771, 0.109951743655322);
}

TriDegree5::TriDegree5() : CloneableTriangleRule<TriDegree5>(5) {
  // Radon, 7 punti
  const double s = std::sqrt(15.0);
  addCentroid(9.0 / 40);
  addOrbit3((6.0 - s) / 21.0, (155.0 - s) / 1200.0);
  addOrbit3((6.0 + s) / 21.0, (155.0 + s) / 1200.0);
}

GaussLegendre::GaussLegendre(int n) {
  PACS_REQUIRE(n >= 1 && n <= 5, "GaussLegendre: n deve essere tra 1 e 5");
  // nodi su [-1,1]
  static const double X[6][5] = {{0},
                                  {0.0},
                                  {0.5773502691896257645},
                                  {0.0, 0.7745966692414833770},
                                  {0.3399810435848562648, 0.8611363115940525752},
                                  {0.0, 0.5384693101056830910, 0.9061798459386639928}};
  static const double W[6][5] = {{0},
                                  {2.0},
                                  {1.0},
                                  {0.8888888888888888889, 0.5555555555555555556},
                                  {0.6521451548625461426, 0.3478548451374538574},
                                  {0.5688888888888888889, 0.4786286704993664680,
                                   0.2369268850561890875}};
  auto add = [&](double x, double w) {
    x_.push_back(0.5 * (x + 1.0));
    w_.push_back(0.5 * w);
  };
  if (n == 1) {
    add(0.0, 2.0);
  } else if (n == 2) {
    add(-X[2][0], W[2][0]);
    add(X[2][0], W[2][0]);
  } else if (n == 3) {
    add(-X[3][1], W[3][1]);
    add(X[3][0], W[3][0]);
    add(X[3][1], W[3][1]);
  } else if (n == 4) {
    add(-X[4][1], W[4][1]);
    add(-X[4][0], W[4][0]);
    add(X[4][0], W[4][0]);
    add(X[4][1], W[4][1]);
  } else {
    add(-X[5][2], W[5][2]);
    add(-X[5][1], W[5][1]);
    add(X[5][0], W[5][0]);
    add(X[5][1], W[5][1]);
    add(X[5][2], W[5][2]);
  }
}

//Factory
void registerBuiltin(TriangleRuleFactory& f) {
  f.add("centroid", [] { return std::make_unique<TriCentroid>(); });
  f.add("deg2", [] { return std::make_unique<TriDegree2>(); });
  f.add("deg4", [] { return std::make_unique<TriDegree4>(); });
  f.add("deg5", [] { return std::make_unique<TriDegree5>(); });
}

std::unique_ptr<TriangleRule> triangleRuleForDegree(int degree) {
  auto& f = TriangleRuleFactory::instance();
  if (degree <= 1) return f.create("centroid");
  if (degree == 2) return f.create("deg2");
  if (degree <= 4) return f.create("deg4");
    PACS_REQUIRE(degree <= 5, "nessuna formula di quadratura di grado " << degree
                            << " (massimo disponibile: 5)");
  return f.create("deg5");
}

}  // namespace pacscfd
