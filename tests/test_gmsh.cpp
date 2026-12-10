#include <fstream>

#include "check.hpp"
#include "pacscfd/pacscfd.hpp"

using namespace pacscfd;

#ifndef PACSCFD_MESH_DIR
#define PACSCFD_MESH_DIR "meshes"
#endif
static std::string M(const char* f) { return std::string(PACSCFD_MESH_DIR) + "/" + f; }

void test_read_elbow() {
  for (const char* f : {"elbow1.msh", "elbow2.msh", "elbow3.msh", "elbow3bis.msh"}) {
    auto m = Mesh2D::fromGmsh(M(f));
    CHECK(m->numTriangles() > 10);
    CHECK(m->area() > 0);
    CHECK(m->tagNames().count("inlet") == 1);
    CHECK(m->tagNames().count("outlet") == 1);
    std::cout << "      " << f << ": " << m->numVertices() << " vertici, " << m->numTriangles()
              << " triangoli, area " << m->area() << ", tag:";
    for (const auto& [name, id] : m->tagNames()) std::cout << ' ' << name << '=' << id;
    std::cout << "\n";
    // ogni lato di bordo ha un tag noto e il perimetro e' chiuso: sum(nu.n) ~ 0 (teorema della divergenza)
    double sx = 0, sy = 0;
    for (const auto& e : m->boundaryEdges()) {
      const Point &a = m->vertex(e.v0), &b = m->vertex(e.v1);
      sx += b.y - a.y;
      sy += -(b.x - a.x);
    }
    CHECK_NEAR(sx, 0.0, 1e-9);
    CHECK_NEAR(sy, 0.0, 1e-9);
  }
  CHECK_THROWS(Mesh2D::fromGmsh(M("non_esiste.msh")), IOError);
}

void test_cylinder_mesh() {
  auto m = Mesh2D::fromGmsh(M("cylinder-ns.msh"));
  // canale 15 x 4 meno un disco di diametro 1 (raggio 0.5): area = 60 - pi/4 (la poligonale approssima il cerchio)
  const double exact = 60.0 - 3.14159265358979 / 4.0;
  std::cout << "      cylinder-ns: " << m->numTriangles() << " triangoli, area = " << m->area()
            << " (esatta " << exact << ")\n";
  CHECK_NEAR(m->area(), exact, 0.01);
  CHECK(m->boundaryTags().size() >= 3);
}

// Formato 2.2: elbow1_v22.msh e' elbow1.msh convertita nel formato 2.2.
// Le due letture devono dare la stessa mesh: vertici, triangoli e lati di bordo con i tag.
void test_read_v22() {
  auto a = Mesh2D::fromGmsh(M("elbow1.msh"));
  auto b = Mesh2D::fromGmsh(M("elbow1_v22.msh"));
  CHECK(a->numVertices() == b->numVertices());
  CHECK(a->numTriangles() == b->numTriangles());
  CHECK(a->tagNames() == b->tagNames());
  for (int i = 0; i < a->numVertices() && i < b->numVertices(); ++i) {
    CHECK_NEAR(a->vertex(i).x, b->vertex(i).x, 0);
    CHECK_NEAR(a->vertex(i).y, b->vertex(i).y, 0);
  }
  CHECK(a->triangles() == b->triangles());
  CHECK(a->boundaryEdges().size() == b->boundaryEdges().size());
  for (std::size_t k = 0; k < a->boundaryEdges().size() && k < b->boundaryEdges().size(); ++k) {
    CHECK(a->boundaryEdges()[k].edge == b->boundaryEdges()[k].edge);
    CHECK(a->boundaryEdges()[k].tag == b->boundaryEdges()[k].tag);
  }
}

int main() {
  RUN(test_read_elbow);
  RUN(test_cylinder_mesh);
  RUN(test_read_v22);
  TEST_MAIN_END();
}
