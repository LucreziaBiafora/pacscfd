// fespace.hpp - spazio degli elementi finiti: numerazione globale dei gradi di liberta'
// La numerazione dipende dall'elemento solo attraverso dofsPerVertex() e dofsPerEdge():
// prima tutti i dof dei vertici, poi tutti quelli dei lati. Per P1 ci sono solo i primi,
// per P2 anche i secondi, senza cambiare questo file.
#pragma once

#include <array>
#include <functional>
#include <memory>
#include <vector>

#include "algebra.hpp"
#include "element.hpp"
#include "mesh.hpp"

namespace pacscfd {

    class FESpace {
    public:
        FESpace(std::shared_ptr<const Mesh2D> mesh, std::shared_ptr<const FiniteElement> element);
        // non definisco il costruttore di default poiche' uno spaziosenza mesh ed eleemnto  non avrebbe senso

        int numDofs() const { return ndofs_; } // numero totale di gradi di liberta' (dimensione del sistema)
        int numLocalDofs() const { return element_->numLocalDofs(); } // per triangolo: 3 per P1, 6 per P2

        // indici globali dei dof del triangolo t, nell'ordine locale dell'elemento
        // (prima i vertici, poi i lati); sono validi i primi numLocalDofs()
        const std::array<int, kMaxLocalDofs>& cellDofs(int t) const { return cellDofs_[t]; }

        // coordinate fisiche del dof i (vertice (P1) o punto medio (P2) di un lato)
        const Point& dofPoint(int i) const { return dofPoints_[i]; }

        // dof che stanno sui lati di bordo con il tag dato (ordinati, senza ripetizioni):
        // servono per imporre le condizioni di Dirichlet
        std::vector<int> boundaryDofs(int tag) const;

        // interpolazione: il vettore dei valori di f nei punti dei dof
        Vec interpolate(const std::function<double(double, double)>& f) const;

        const Mesh2D& mesh() const { return *mesh_; }
        const FiniteElement& element() const { return *element_; }

    private:
        std::shared_ptr<const Mesh2D> mesh_;
        std::shared_ptr<const FiniteElement> element_;
        int ndofs_ = 0;
        std::vector<std::array<int, kMaxLocalDofs>> cellDofs_; // per ogni triangolo, i suoi dof globali
        std::vector<Point> dofPoints_;                          // per ogni dof, la sua posizione fisica
    };

}  // namespace pacscfd
