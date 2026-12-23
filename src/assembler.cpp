// assembler.cpp - matrici di rigidezza e di massa, termine noto, termine di Neumann
#include "pacscfd/assembler.hpp"

#include <algorithm>
#include <cmath>

namespace pacscfd {

    // V_ e' un riferimento, deve essere necessariamente inizializzato nella lista di inizializzazione,
    // non puo' essere inizializzato dopo nel corpo del costruttore
    Assembler::Assembler(const FESpace& V, int quadDegree)
            : V_(V),
              rule_(triangleRuleForDegree(quadDegree >= 0 ? quadDegree
                                                          : std::min(2 * V.element().degree() + 2, 5))),
              edgeRule_(3) {}

    SparseMatrix Assembler::stiffness() const {
        const Mesh2D& m = V_.mesh();
        const FiniteElement& el = V_.element();
        const int n = V_.numLocalDofs();
        TripletList trip;
        trip.reserve(static_cast<std::size_t>(m.numTriangles()) * n * n); // ogni triangolo aggiunge nxn triplette alla TripletList--> dimensione finale nota
        for (int t = 0; t < m.numTriangles(); ++t) {
            // uso la chiamata a cellGeometry con mesh e triangolo di indice t:
            // costruisce vertici, jacobiano, determinante, area e gradienti delle lambda
            const CellGeometry g = cellGeometry(m, t);
            double K[kMaxLocalDofs][kMaxLocalDofs] = {};    // matrice locale inizializzata a 0 per ogni ciclo del for (ogni triangolo)
            for (int q = 0; q < rule_->size(); ++q) {
                const BasisValues b = el.eval(rule_->point(q), g); // rule_->point(q) e' in coordinate baricentriche
                const double w = rule_->weight(q) * g.area;   // peso della quadratura sul triangolo reale
                for (int i = 0; i < n; ++i) // aggiungiamo il contributo del punto q a ogni coppia di funzioni di base
                    for (int j = 0; j < n; ++j)
                        K[i][j] += w * (b.dphi[j][0] * b.dphi[i][0] + b.dphi[j][1] * b.dphi[i][1]);
            }
            const auto& dofs = V_.cellDofs(t); // locale -> globale
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) trip.emplace_back(dofs[i], dofs[j], K[i][j]);
        }
        return fromTriplets(V_.numDofs(), V_.numDofs(), trip); // i contributi nella stessa posizione si sommano
    }

    SparseMatrix Assembler::mass() const { // come per Stiffness, cambio solo il valore dentro la matrice
        const Mesh2D& m = V_.mesh();
        const FiniteElement& el = V_.element();
        const int n = V_.numLocalDofs();
        TripletList trip;
        trip.reserve(static_cast<std::size_t>(m.numTriangles()) * n * n);
        for (int t = 0; t < m.numTriangles(); ++t) {
            const CellGeometry g = cellGeometry(m, t);
            double M[kMaxLocalDofs][kMaxLocalDofs] = {};
            for (int q = 0; q < rule_->size(); ++q) {
                const BasisValues b = el.eval(rule_->point(q), g);
                const double w = rule_->weight(q) * g.area;
                for (int i = 0; i < n; ++i)
                    for (int j = 0; j < n; ++j) M[i][j] += w * b.phi[j] * b.phi[i];
            }
            const auto& dofs = V_.cellDofs(t);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) trip.emplace_back(dofs[i], dofs[j], M[i][j]);
        }
        return fromTriplets(V_.numDofs(), V_.numDofs(), trip);
    }

    Vec Assembler::load(const ScalarFunction& f) const {
        const Mesh2D& m = V_.mesh();
        const FiniteElement& el = V_.element();
        const int n = V_.numLocalDofs();
        Vec rhs = Vec::Zero(V_.numDofs()); // non servono le triplette
        for (int t = 0; t < m.numTriangles(); ++t) {
            const CellGeometry g = cellGeometry(m, t);
            const auto& dofs = V_.cellDofs(t); // qui i dof si prendono prima del ciclo sui punti perche' servono dentro
            for (int q = 0; q < rule_->size(); ++q) {
                const BasisValues b = el.eval(rule_->point(q), g);
                const Point p = g.map(rule_->point(q));     // f si valuta nel punto reale: punto di quadratura portato da triangolo di riferimento a quello reale
                const double wf = rule_->weight(q) * g.area * f(p.x, p.y);
                for (int i = 0; i < n; ++i) rhs[dofs[i]] += wf * b.phi[i]; // sommo i contributi di ogni q e di ogni triangolo che condivide il vertice dofs[i]
            }
        }
        return rhs;
    }

    Vec Assembler::neumann(int tag, const ScalarFunction& h) const {
        const Mesh2D& m = V_.mesh();
        const FiniteElement& el = V_.element();
        const int n = V_.numLocalDofs();
        Vec rhs = Vec::Zero(V_.numDofs());
        for (const BoundaryEdge& e : m.boundaryEdges()) {
            if (e.tag != tag) continue; // considero solo i lati con il tag richiesto
            const CellGeometry g = cellGeometry(m, e.tri);   // il triangolo che contiene il lato: il lato di bordo appartiene a un solo triangolo
            const auto& dofs = V_.cellDofs(e.tri);
            const Point& a = m.vertex(e.v0);
            const Point& c = m.vertex(e.v1);
            const double len = std::hypot(c.x - a.x, c.y - a.y);
            // il lato e' quello opposto al vertice locale k: sul lato l_k = 0, e da v0 a v1
            // (vertici locali (k+1)%3 e (k+2)%3) le altre due coordinate valgono 1 - s e s
            const int k = e.localEdge;
            for (int q = 0; q < edgeRule_.size(); ++q) {
                const double s = edgeRule_.point(q);         // in [0, 1]
                Bary l{};
                l[(k + 1) % 3] = 1.0 - s;
                l[(k + 2) % 3] = s;
                const BasisValues b = el.eval(l, g);
                const Point p = g.map(l);
                const double wh = edgeRule_.weight(q) * len * h(p.x, p.y);
                for (int i = 0; i < n; ++i) rhs[dofs[i]] += wh * b.phi[i];
            }
        }
        return rhs;
    }

}  // namespace pacscfd
