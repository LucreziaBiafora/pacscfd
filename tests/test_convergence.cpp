// test_convergence.cpp - test di convergenza sul quadrato unitario con una soluzione manufatta
//
// u = e^x cos(pi y),   -Delta u = f = (pi^2 - 1) e^x cos(pi y)
// u non si annulla sul bordo, quindi il test verifica anche il lifting del dato di Dirichlet.
// Tag del quadrato: 1 sinistra (x = 0), 2 destra (x = 1), 3 sotto (y = 0), 4 sopra (y = 1).
//
// Caso "Dirichlet": u imposta su tutti e quattro i lati.
// Caso "misto":     u imposta a sinistra; Neumann du/dn sugli altri tre lati.
// Ciascun caso con eliminazione e con penalita'. Con P1 ci si aspetta
// errore L2 ~ h^2 ed errore H1 ~ h.
#include <cmath>
#include <cstdio>
#include <vector>

#include "check.hpp"
#include "pacscfd/pacscfd.hpp"

using namespace pacscfd;

static const double PI = std::acos(-1.0);

static double uExact(double x, double y) { return std::exp(x) * std::cos(PI * y); }
static double ux(double x, double y) { return std::exp(x) * std::cos(PI * y); }
static double uy(double x, double y) { return -PI * std::exp(x) * std::sin(PI * y); }
static double f(double x, double y) { return (PI * PI - 1) * std::exp(x) * std::cos(PI * y); }

struct Result {
    double h, eL2, eH1;
};

// risolve -Delta u = f sulla mesh n x n e restituisce h e gli errori
static Result solve(int n, bool mixed, DirichletMethod method) {
    const auto m = Mesh2D::unitSquare(n);
    const FESpace V(m, makeElement(1));
    const Assembler A(V);
    SparseMatrix K = A.stiffness();
    Vec b = A.load(f);
    DirichletBC bc(V);
    if (mixed) {
        b += A.neumann(2, [](double x, double y) { return ux(x, y); });    // normale ( 1, 0)
        b += A.neumann(4, [](double x, double y) { return uy(x, y); });    // normale ( 0, 1)
        b += A.neumann(3, [](double x, double y) { return -uy(x, y); });   // normale ( 0,-1)
        bc.add(1, uExact);
    } else {
        for (int tag : {1, 2, 3, 4}) bc.add(tag, uExact);
    }
    bc.apply(K, b, method);
    Vec x;
    DirectLU(K).solve(b, x);
    return {m->maxEdgeLength(), errorL2(V, x, uExact),
            errorH1(V, x, [](double x, double y) { return Grad{ux(x, y), uy(x, y)}; })};
}

// tabella degli errori e controllo degli ordini sulle ultime due mesh
static void study(const char* name, bool mixed, DirichletMethod method) {
    const std::vector<int> ns{8, 16, 32, 64};
    std::vector<Result> r;
    for (int n : ns) r.push_back(solve(n, mixed, method));
    std::printf("\n  %s\n  %6s %12s %8s %12s %8s\n", name, "h", "errore L2", "ordine", "errore H1", "ordine");
    for (std::size_t k = 0; k < r.size(); ++k) {
        if (k == 0) {
            std::printf("  %6.4f %12.4e %8s %12.4e %8s\n", r[k].h, r[k].eL2, "-", r[k].eH1, "-");
        } else {
            const double pL2 = std::log(r[k - 1].eL2 / r[k].eL2) / std::log(r[k - 1].h / r[k].h);
            const double pH1 = std::log(r[k - 1].eH1 / r[k].eH1) / std::log(r[k - 1].h / r[k].h);
            std::printf("  %6.4f %12.4e %8.3f %12.4e %8.3f\n", r[k].h, r[k].eL2, pL2, r[k].eH1, pH1);
        }
    }
    const Result& a = r[r.size() - 2];
    const Result& c = r.back();
    const double pL2 = std::log(a.eL2 / c.eL2) / std::log(a.h / c.h);
    const double pH1 = std::log(a.eH1 / c.eH1) / std::log(a.h / c.h);
    CHECK(pL2 > 1.9 && pL2 < 2.1);
    CHECK(pH1 > 0.9 && pH1 < 1.1);
}

void test_dirichlet_elimination() { study("Dirichlet su tutto il bordo, eliminazione", false, DirichletMethod::Elimination); }
void test_dirichlet_penalty() { study("Dirichlet su tutto il bordo, penalita'", false, DirichletMethod::Penalty); }
void test_mixed_elimination() { study("Dirichlet a sinistra, Neumann sugli altri lati, eliminazione", true, DirichletMethod::Elimination); }
void test_mixed_penalty() { study("Dirichlet a sinistra, Neumann sugli altri lati, penalita'", true, DirichletMethod::Penalty); }

// controllo delle funzioni di errore: per una funzione lineare interpolata l'errore e' zero
void test_errors_exact() {
    const auto m = Mesh2D::unitSquare(4);
    const FESpace V(m, makeElement(1));
    auto lin = [](double x, double y) { return 1 + 2 * x - 3 * y; };
    const Vec u = V.interpolate(lin);
    CHECK_NEAR(errorL2(V, u, lin), 0.0, 1e-13);
    CHECK_NEAR(errorH1(V, u, [](double, double) { return Grad{2.0, -3.0}; }), 0.0, 1e-12);
    // e per u_h = 0 l'errore L2 e' la norma di u: int (1 + 2x - 3y)^2 = 4/3
    CHECK_NEAR(errorL2(V, Vec::Zero(V.numDofs()), lin), std::sqrt(4.0 / 3.0), 1e-13);
}

int main() {
    RUN(test_errors_exact);
    RUN(test_dirichlet_elimination);
    RUN(test_dirichlet_penalty);
    RUN(test_mixed_elimination);
    RUN(test_mixed_penalty);
    TEST_MAIN_END();
}
