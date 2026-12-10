#include <random>

#include "check.hpp"
#include "pacscfd/pacscfd.hpp"

using namespace pacscfd;

void test_triangle_rules_exactness() {
  // formule sul triangolo: pesi e coordinate baricentriche sommano a 1
  // (l'esattezza sui polinomi di un triangolo vero si verifica con fem.hpp)
  for (const char* id : {"centroid", "deg2", "deg4", "deg5"}) {
    auto rule = TriangleRuleFactory::instance().create(id);
    double wsum = 0;
    for (int q = 0; q < rule->size(); ++q) {
      wsum += rule->weight(q);
      const auto& l = rule->point(q);
      CHECK_NEAR(l[0] + l[1] + l[2], 1.0, 1e-14);
    }
    CHECK_NEAR(wsum, 1.0, 1e-13);
  }
  // Gauss-Legendre sul segmento
  for (int n = 1; n <= 5; ++n) {
    GaussLegendre gl(n);
    for (int k = 0; k <= gl.degree(); ++k) {
      double s = 0;
      for (int q = 0; q < gl.size(); ++q) s += gl.weight(q) * std::pow(gl.point(q), k);
      CHECK_NEAR(s, 1.0 / (k + 1), 1e-14);
    }
  }
  // clone() / ClonePtr: copia profonda
  ClonePtr<TriangleRule> a(TriangleRuleFactory::instance().create("deg4")), b = a;
  CHECK(b->size() == 6);
}

void test_mesh() {
  auto m = Mesh2D::rectangle(4, 3, 0, 2, 0, 1.5);
  CHECK(m->numTriangles() == 24);
  CHECK(m->numVertices() == 20);
  CHECK_NEAR(m->area(), 3.0, 1e-14);
  // euler: V - E + F = 1 (dominio semplicemente connesso)
  CHECK(m->numVertices() - m->numEdges() + m->numTriangles() == 1);
  CHECK(m->boundaryEdges().size() == 2 * (4 + 3));
  int count[5] = {};
  for (const auto& e : m->boundaryEdges()) ++count[e.tag];
  CHECK(count[1] == 3 && count[2] == 3 && count[3] == 4 && count[4] == 4);
  CHECK(m->tag("top") == 4);
  CHECK_THROWS(m->tag("nord"), InvalidInput);
  auto mc = Mesh2D::rectangle(3, 3, 0, 1, 0, 1, true);  // "crossed": 4 triangoli per cella
  CHECK(mc->numTriangles() == 36);
  CHECK_NEAR(mc->area(), 1.0, 1e-14);
  // triangolo degenere
  CHECK_THROWS(Mesh2D({{0, 0}, {1, 0}, {2, 0}}, {{0, 1, 2}}, {}), MeshError);
  // normali uscenti: flusso di u = x (campo (x,y)) attraverso il bordo = 2 * area
  // (verificato in test_postprocess)
}

int main() {
  RUN(test_triangle_rules_exactness);
  RUN(test_mesh);
  TEST_MAIN_END();
}
