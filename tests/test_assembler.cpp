// test_assembler.cpp - matrici di rigidezza e di massa, termine noto e di Neumann con P1
#include <memory>

#include "check.hpp"
#include "pacscfd/pacscfd.hpp"

using namespace pacscfd;

// un solo triangolo: la matrice locale calcolata a mano (v0 = (1,1), v1 = (3,2), v2 = (0,4))
void test_single_triangle() {
    auto m = std::make_shared<const Mesh2D>(std::vector<Point>{{1, 1}, {3, 2}, {0, 4}},
                                            std::vector<std::array<int, 3>>{{0, 1, 2}},
                                            std::vector<std::array<int, 3>>{});
    const FESpace V(m, makeElement(1));
    const SparseMatrix K = Assembler(V).stiffness();
    CHECK_NEAR(K.coeff(1, 1), 10.0 / 14, 1e-14);
    CHECK_NEAR(K.coeff(1, 0), -9.0 / 14, 1e-14);
    CHECK_NEAR(K.coeff(1, 2), -1.0 / 14, 1e-14);
    const SparseMatrix M = Assembler(V).mass();      // area/12 * [2 1 1; 1 2 1; 1 1 2]
    CHECK_NEAR(M.coeff(0, 0), 3.5 / 6, 1e-14);
    CHECK_NEAR(M.coeff(0, 1), 3.5 / 12, 1e-14);
}

// rigidezza: simmetrica, righe a somma zero (le costanti stanno nel nucleo),
// e per u lineare u^T K u = int |grad u|^2
void test_stiffness() {
    const auto m = Mesh2D::unitSquare(4);
    const FESpace V(m, makeElement(1));
    const SparseMatrix K = Assembler(V).stiffness();
    CHECK(K.rows() == V.numDofs() && K.cols() == V.numDofs());
    CHECK_NEAR((SparseMatrix(K.transpose()) - K).norm(), 0.0, 1e-13);
    CHECK_NEAR((K * Vec::Ones(V.numDofs())).norm(), 0.0, 1e-13);
    const Vec u = V.interpolate([](double x, double y) { return 1 + 2 * x - 3 * y; });
    CHECK_NEAR(u.dot(K * u), 13.0, 1e-12);           // |grad u|^2 = 4 + 9, area 1
}

// massa: simmetrica, somma di tutti gli elementi = area, e u^T M u = int u^2
void test_mass() {
    const auto m = Mesh2D::unitSquare(4);
    const FESpace V(m, makeElement(1));
    const SparseMatrix M = Assembler(V).mass();
    const Vec one = Vec::Ones(V.numDofs());
    CHECK_NEAR((SparseMatrix(M.transpose()) - M).norm(), 0.0, 1e-14);
    CHECK_NEAR(one.dot(M * one), 1.0, 1e-13);
    const Vec u = V.interpolate([](double x, double y) { return 1 + 2 * x - 3 * y; });
    CHECK_NEAR(u.dot(M * u), 4.0 / 3.0, 1e-13);      // int (1 + 2x - 3y)^2 sul quadrato unitario
}

// termine noto: la somma delle componenti e' l'integrale di f (le phi_i sommano a 1)
void test_load() {
    const auto m = Mesh2D::unitSquare(4);
    const FESpace V(m, makeElement(1));
    const Assembler A(V);
    CHECK_NEAR(A.load([](double, double) { return 1.0; }).sum(), 1.0, 1e-13);
    CHECK_NEAR(A.load([](double x, double) { return x; }).sum(), 0.5, 1e-13);
}

// Neumann sul lato sinistro (tag 1, x = 0, lunghezza 1): somma = integrale di h sul lato,
// e solo i dof con x = 0 ricevono un contributo
void test_neumann() {
    const auto m = Mesh2D::unitSquare(4);
    const FESpace V(m, makeElement(1));
    const Assembler A(V);
    const Vec n1 = A.neumann(1, [](double, double) { return 1.0; });
    CHECK_NEAR(n1.sum(), 1.0, 1e-13);
    for (int i = 0; i < V.numDofs(); ++i)
        if (V.dofPoint(i).x > 1e-12) CHECK_NEAR(n1[i], 0.0, 0.0);
    CHECK_NEAR(A.neumann(1, [](double, double y) { return y; }).sum(), 0.5, 1e-13);
    CHECK_NEAR(A.neumann(99, [](double, double) { return 1.0; }).norm(), 0.0, 0.0);  // tag inesistente
}

int main() {
    RUN(test_single_triangle);
    RUN(test_stiffness);
    RUN(test_mass);
    RUN(test_load);
    RUN(test_neumann);
    TEST_MAIN_END();
}
