// errors.cpp - errori in norma L2 e seminorma H1
#include "pacscfd/errors.hpp"

#include <cmath>

namespace pacscfd {

    double errorL2(const FESpace& V, const Vec& uh, const ScalarFunction& u, int quadDegree) {
        PACS_REQUIRE(uh.size() == V.numDofs(), "errorL2: il vettore deve avere numDofs() componenti");
        const Mesh2D& m = V.mesh();
        const FiniteElement& el = V.element();
        const int n = V.numLocalDofs();
        const auto rule = triangleRuleForDegree(quadDegree); // uno unique pointer qui e' sufficiente, non serve copiarlo, e' una variabile locale
        double sum = 0.0;
        for (int t = 0; t < m.numTriangles(); ++t) {
            const CellGeometry g = cellGeometry(m, t);
            const auto& dofs = V.cellDofs(t);
            for (int q = 0; q < rule->size(); ++q) {
                const BasisValues b = el.eval(rule->point(q), g);
                double uhq = 0.0; // u_h nel punto: somma dei valori nodali per le phi
                for (int i = 0; i < n; ++i) uhq += uh[dofs[i]] * b.phi[i];
                const Point p = g.map(rule->point(q)); // passo dal triangolo di riferimento a quello reale tramite map
                const double e = u(p.x, p.y) - uhq; // errore
                sum += rule->weight(q) * g.area * e * e; // formula di  quadratura sommata su tutti i triangoli
            }
        }
        return std::sqrt(sum);
    }

    double errorH1(const FESpace& V, const Vec& uh, const GradientFunction& gradU, int quadDegree) {
        PACS_REQUIRE(uh.size() == V.numDofs(), "errorH1: il vettore deve avere numDofs() componenti");
        const Mesh2D& m = V.mesh();
        const FiniteElement& el = V.element();
        const int n = V.numLocalDofs();
        const auto rule = triangleRuleForDegree(quadDegree);
        double sum = 0.0;
        for (int t = 0; t < m.numTriangles(); ++t) {
            const CellGeometry g = cellGeometry(m, t);
            const auto& dofs = V.cellDofs(t);
            for (int q = 0; q < rule->size(); ++q) {
                const BasisValues b = el.eval(rule->point(q), g);
                double gx = 0.0, gy = 0.0; // grad u_h nel punto
                for (int i = 0; i < n; ++i) {
                    gx += uh[dofs[i]] * b.dphi[i][0];
                    gy += uh[dofs[i]] * b.dphi[i][1];
                }
                const Point p = g.map(rule->point(q));
                const Grad gu = gradU(p.x, p.y); // gradiente esatto nel punto reale gu[0] componente x, gu[1] componente y
                const double ex = gu[0] - gx, ey = gu[1] - gy;
                sum += rule->weight(q) * g.area * (ex * ex + ey * ey);
            }
        }
        return std::sqrt(sum);
    }

}  // namespace pacscfd
