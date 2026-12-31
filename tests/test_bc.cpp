// test_bc.cpp - condizioni di Dirichlet con i due metodi
#include <cmath>

#include "check.hpp"
#include "pacscfd/pacscfd.hpp"

using namespace pacscfd;

// funzione lineare: P1 la contiene, quindi con Dirichlet su tutto il bordo
// il laplaciano (f = 0) la deve riprodurre esattamente.
// I valori al bordo non sono nulli: senza la correzione del termine noto il test fallisce
static double lin(double x, double y) { return 1 + 2 * x - 3 * y; }

static Vec solveLaplace(const FESpace& V, const DirichletBC& bc, DirichletMethod method) {
    SparseMatrix A = Assembler(V).stiffness();
    Vec b = Vec::Zero(V.numDofs());
    bc.apply(A, b, method);
    Vec x;
    DirectLU(A).solve(b, x);
    return x;
}

static DirichletBC allBoundary(const FESpace& V) {
    DirichletBC bc(V);
    for (int tag : V.mesh().boundaryTags()) bc.add(tag, lin);
    return bc;
}

void test_elimination_exact() {
    const auto m = Mesh2D::unitSquare(4);
    const FESpace V(m, makeElement(1));
    const DirichletBC bc = allBoundary(V);
    CHECK(bc.size() == 16);                        // vertici di bordo di una griglia 4x4
    const Vec x = solveLaplace(V, bc, DirichletMethod::Elimination);
    CHECK_NEAR((x - V.interpolate(lin)).cwiseAbs().maxCoeff(), 0.0, 1e-12);
}

// dopo l'eliminazione la matrice e' simmetrica e definita positiva: funziona CG
void test_elimination_symmetric_cg() {
    const auto m = Mesh2D::unitSquare(6);
    const FESpace V(m, makeElement(1));
    SparseMatrix A = Assembler(V).stiffness();
    Vec b = Vec::Zero(V.numDofs());
    allBoundary(V).apply(A, b);
    CHECK_NEAR((SparseMatrix(A.transpose()) - A).norm(), 0.0, 1e-13);
    Vec x = Vec::Zero(V.numDofs());
    KrylovOptions o;
    o.rtol = 1e-12;
    const SolveStats st = cg(MatrixOperator(A), b, x, nullptr, o);
    CHECK(st.converged);
    CHECK_NEAR((x - V.interpolate(lin)).cwiseAbs().maxCoeff(), 0.0, 1e-9);
}

// penalita': stessa soluzione, a meno di un errore dell'ordine di eps
void test_penalty() {
    const auto m = Mesh2D::unitSquare(4);
    const FESpace V(m, makeElement(1));
    const Vec x = solveLaplace(V, allBoundary(V), DirichletMethod::Penalty);
    CHECK_NEAR((x - V.interpolate(lin)).cwiseAbs().maxCoeff(), 0.0, 1e-8);
}

// spigolo tra due bordi: vale l'ultima condizione aggiunta
void test_corner() {
    const auto m = Mesh2D::unitSquare(2);
    const FESpace V(m, makeElement(1));
    DirichletBC bc(V);
    bc.add(1, [](double, double) { return 0.0; })   // sinistra, x = 0
      .add(3, [](double, double) { return 1.0; });  // sotto, y = 0: lo spigolo (0,0) vale 1
    const Vec g = bc.values();
    for (int i : bc.dofs()) {
        const Point& p = V.dofPoint(i);
        if (p.y == 0.0) CHECK_NEAR(g[i], 1.0, 0.0);
        else CHECK_NEAR(g[i], 0.0, 0.0);
    }
    CHECK(bc.size() == 5);                          // 3 a sinistra + 3 sotto - lo spigolo comune
    CHECK_THROWS(bc.add(99, lin), InvalidInput);    // tag senza dof
}

int main() {
    RUN(test_elimination_exact);
    RUN(test_elimination_symmetric_cg);
    RUN(test_penalty);
    RUN(test_corner);
    TEST_MAIN_END();
}
