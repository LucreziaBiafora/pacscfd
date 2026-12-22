// fespace.cpp - numerazione dei gradi di liberta'
#include "pacscfd/fespace.hpp"

#include <algorithm>

namespace pacscfd {

    FESpace::FESpace(std::shared_ptr<const Mesh2D> mesh, std::shared_ptr<const FiniteElement> element)
            : mesh_(std::move(mesh)), element_(std::move(element)) {
        PACS_REQUIRE(mesh_ && element_, "FESpace: mesh o elemento mancante");
        const int dv = element_->dofsPerVertex(), de = element_->dofsPerEdge();
        PACS_REQUIRE(dv <= 1 && de <= 1, "FESpace: al massimo un dof per vertice e uno per lato");

        const Mesh2D& m = *mesh_;
        const int nv = m.numVertices(), ne = m.numEdges(), nt = m.numTriangles();
        const int firstEdgeDof = dv * nv;     // i dof dei lati vengono dopo quelli dei vertici
        ndofs_ = dv * nv + de * ne;

        // posizione dei dof: i vertici, poi i punti medi dei lati
        dofPoints_.reserve(ndofs_); // riservo lo spazio  per inserire i dof
        if (dv == 1) dofPoints_ = m.vertices();
        if (de == 1) // solo per il caso P2
            for (int e = 0; e < ne; ++e) { // passiamo dagli indici dei  lati ai punti
                const Point& a = m.vertex(m.edgeVertices(e).first);
                const Point& b = m.vertex(m.edgeVertices(e).second);
                dofPoints_.push_back({0.5 * (a.x + b.x), 0.5 * (a.y + b.y)});
            }

        // dof di ogni triangolo, nell'ordine locale: vertici 0, 1, 2, poi lati 0, 1, 2
        // (il lato k e' quello opposto al vertice k, come in Mesh2D::triangleEdge)
        cellDofs_.assign(nt, std::array<int, kMaxLocalDofs>{}); // nt array, ognuno di kMaxLocalDofs int
        for (int t = 0; t < nt; ++t) {
            int k = 0;  // posizione locale. Riparto da 0 in ogni triangolo
            if (dv == 1)
                for (int i = 0; i < 3; ++i) cellDofs_[t][k++] = m.triangle(t)[i];
            if (de == 1) // per P2
                for (int i = 0; i < 3; ++i) cellDofs_[t][k++] = firstEdgeDof + m.triangleEdge(t, i);
        }
    }

    std::vector<int> FESpace::boundaryDofs(int tag) const {
        const int dv = element_->dofsPerVertex(), de = element_->dofsPerEdge();
        const int firstEdgeDof = dv * mesh_->numVertices(); // primo dof sul lato, solo per P2
        std::vector<int> dofs;
        for (const BoundaryEdge& e : mesh_->boundaryEdges()) {
            if (e.tag != tag) continue;
            if (dv == 1) {           // i due vertici estremi del lato
                dofs.push_back(e.v0);
                dofs.push_back(e.v1);
            }
            if (de == 1) dofs.push_back(firstEdgeDof + e.edge);  // il punto medio per P2
        }
        // un vertice e' in comune tra due lati vicini: tolgo i doppioni
        std::sort(dofs.begin(), dofs.end());
        dofs.erase(std::unique(dofs.begin(), dofs.end()), dofs.end());
        return dofs;
    }

    Vec FESpace::interpolate(const std::function<double(double, double)>& f) const {
        Vec v(ndofs_);
        for (int i = 0; i < ndofs_; ++i) v[i] = f(dofPoints_[i].x, dofPoints_[i].y);
        return v;
    }

}  // namespace pacscfd
