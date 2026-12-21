// test_element.cpp - geometria del triangolo ed elemento P1
#include "check.hpp"
#include "pacscfd/pacscfd.hpp"

using namespace pacscfd;

// la mappa porta i vertici di riferimento in quelli reali; area e orientamento
void test_geometry() {
    const Point a{1, 1}, b{3, 2}, c{0, 4};
    const CellGeometry g = cellGeometry(a, b, c);
    const Point pa = g.map({1, 0, 0}), pb = g.map({0, 1, 0}), pc = g.map({0, 0, 1});
    CHECK_NEAR(pa.x, a.x, 1e-14); CHECK_NEAR(pa.y, a.y, 1e-14);
    CHECK_NEAR(pb.x, b.x, 1e-14); CHECK_NEAR(pb.y, b.y, 1e-14);
    CHECK_NEAR(pc.x, c.x, 1e-14); CHECK_NEAR(pc.y, c.y, 1e-14);
    CHECK_NEAR(g.area, 3.5, 1e-14);
    CHECK_THROWS(cellGeometry(a, c, b), InvalidInput); // senso orario
}

// proprieta' che deve avere ogni elemento: phi_i(nodo j) = delta_ij, somma delle phi = 1
// (P1 riproduce le costanti) e quindi somma dei gradienti = 0
void test_p1() {
    const auto el = makeElement(1);
    CHECK(el->numLocalDofs() == 3);
    const CellGeometry g = cellGeometry({1, 1}, {3, 2}, {0, 4});
    const std::array<Bary, 3> nodi{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    for (int i = 0; i < 3; ++i) {
        const BasisValues b = el->eval(nodi[i], g);
        for (int j = 0; j < 3; ++j) CHECK_NEAR(b.phi[j], i == j ? 1.0 : 0.0, 1e-15);
    }
    const BasisValues b = el->eval({0.2, 0.3, 0.5}, g);
    double s = 0, gx = 0, gy = 0;
    for (int i = 0; i < b.n; ++i) { s += b.phi[i]; gx += b.dphi[i][0]; gy += b.dphi[i][1]; }
    CHECK_NEAR(s, 1.0, 1e-15);
    CHECK_NEAR(gx, 0.0, 1e-14);
    CHECK_NEAR(gy, 0.0, 1e-14);
    CHECK_THROWS(makeElement(3), InvalidInput);
}

// u = 2x - 3y + 1 e' lineare: P1 deve ricostruire esattamente il gradiente (2, -3)
void test_gradient_exact() {
    const Point a{1, 1}, b{3, 2}, c{0, 4};
    auto u = [](const Point& p) { return 2 * p.x - 3 * p.y + 1; };
    const std::array<double, 3> U{u(a), u(b), u(c)};
    const BasisValues bv = P1Element().eval({1.0 / 3, 1.0 / 3, 1.0 / 3}, cellGeometry(a, b, c));
    double gx = 0, gy = 0;
    for (int i = 0; i < 3; ++i) { gx += U[i] * bv.dphi[i][0]; gy += U[i] * bv.dphi[i][1]; }
    CHECK_NEAR(gx, 2.0, 1e-13);
    CHECK_NEAR(gy, -3.0, 1e-13);
}

// mesh + geometria + quadratura insieme: integrale di x^2 sul quadrato unitario = 1/3
void test_integral() {
    const auto m = Mesh2D::unitSquare(4);
    const auto rule = triangleRuleForDegree(2);
    double s = 0;
    for (int t = 0; t < m->numTriangles(); ++t) {
        const CellGeometry g = cellGeometry(*m, t);
        for (int q = 0; q < rule->size(); ++q) {
            const Point p = g.map(rule->point(q));
            s += g.area * rule->weight(q) * p.x * p.x;
        }
    }
    CHECK_NEAR(s, 1.0 / 3.0, 1e-13);
}

int main() {
    RUN(test_geometry);
    RUN(test_p1);
    RUN(test_gradient_exact);
    RUN(test_integral);
    TEST_MAIN_END();
}
