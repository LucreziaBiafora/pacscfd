// test_fespace.cpp - numerazione dei gradi di liberta' con P1
#include <set>

#include "check.hpp"
#include "pacscfd/pacscfd.hpp"

using namespace pacscfd;

// P1: un dof per vertice, e i dof di un triangolo sono i suoi vertici
void test_p1_numbering() {
    const auto m = Mesh2D::unitSquare(2);   // 9 vertici, 8 triangoli
    const FESpace V(m, makeElement(1));
    CHECK(V.numDofs() == 9);
    CHECK(V.numLocalDofs() == 3);
    for (int t = 0; t < m->numTriangles(); ++t)
        for (int k = 0; k < 3; ++k) CHECK(V.cellDofs(t)[k] == m->triangle(t)[k]);
    for (int i = 0; i < V.numDofs(); ++i) {
        CHECK_NEAR(V.dofPoint(i).x, m->vertex(i).x, 0.0);
        CHECK_NEAR(V.dofPoint(i).y, m->vertex(i).y, 0.0);
    }
}

// ogni dof compare in almeno un triangolo (nessuna incognita senza equazione)
void test_all_dofs_used() {
    const auto m = Mesh2D::unitSquare(3);
    const FESpace V(m, makeElement(1));
    std::set<int> used;
    for (int t = 0; t < m->numTriangles(); ++t)
        for (int k = 0; k < V.numLocalDofs(); ++k) used.insert(V.cellDofs(t)[k]);
    CHECK(static_cast<int>(used.size()) == V.numDofs());
}

// dof di bordo: sul lato sinistro (tag 1, x = 0) del quadrato 2x2 ci sono 3 vertici;
// tutti i tag insieme danno gli 8 vertici di bordo
void test_boundary_dofs() {
    const auto m = Mesh2D::unitSquare(2);
    const FESpace V(m, makeElement(1));
    const auto left = V.boundaryDofs(1);
    CHECK(left.size() == 3);
    for (int i : left) CHECK_NEAR(V.dofPoint(i).x, 0.0, 1e-15);
    std::set<int> all;
    for (int tag : m->boundaryTags())
        for (int i : V.boundaryDofs(tag)) all.insert(i);
    CHECK(all.size() == 8);
    CHECK(V.boundaryDofs(99).empty());  // tag inesistente: nessun dof
}

// interpolazione: i valori nei dof sono quelli della funzione
void test_interpolate() {
    const auto m = Mesh2D::unitSquare(3);
    const FESpace V(m, makeElement(1));
    const Vec u = V.interpolate([](double x, double y) { return 1 + 2 * x - 3 * y; });
    CHECK(u.size() == V.numDofs());
    for (int i = 0; i < V.numDofs(); ++i)
        CHECK_NEAR(u[i], 1 + 2 * V.dofPoint(i).x - 3 * V.dofPoint(i).y, 1e-14);
}

int main() {
    RUN(test_p1_numbering);
    RUN(test_all_dofs_used);
    RUN(test_boundary_dofs);
    RUN(test_interpolate);
    TEST_MAIN_END();
}
