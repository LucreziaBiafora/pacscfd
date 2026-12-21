// element.hpp - geometria del triangolo ed elementi finiti di riferimento.
// Le funzioni di base sono scritte nelle coordinate baricentriche (l0, l1, l2),
// lo stesso formato dei punti di quadratura di TriangleRule: in questo modo P1 e P2
// si aggiungono come classi derivate di FiniteElement, senza toccare il resto.
#pragma once

#include <array>
#include <memory>

#include "common.hpp"
#include "mesh.hpp"

namespace pacscfd {

    using Bary = std::array<double, 3>; // coordinate baricentriche di un punto (l0 = distanza dal lato opposto a v0 divisa per l'altezza: 1 in v0, 0 su quel lato)
    using Grad = std::array<double, 2>; // gradiente (d/dx, d/dy)

    constexpr int kMaxLocalDofs = 6; // P2 ha 6 funzioni di base per triangolo: basta sia per P1 che per P2

    // -----------------------------------------------------------------------
    // Geometria di un triangolo della mesh: mappa affine dal triangolo di
    // riferimento (0,0), (1,0), (0,1) al triangolo reale di vertici v0, v1, v2:
    //   F(xi, eta) = v0 + J*(xi, eta),   J = [v1 - v0 | v2 - v0]
    // E' la stessa per tutti gli elementi (i lati sono sempre segmenti).
    // -----------------------------------------------------------------------
    struct CellGeometry {
        std::array<Point, 3> v;                // vertici del triangolo
        std::array<std::array<double, 2>, 2> J{}; // jacobiano della mappa
        double det = 0.0;                      // det J = 2 * area (> 0: triangoli antiorari)
        double area = 0.0;
        std::array<Grad, 3> gradLambda{};      // gradienti fisici di l0, l1, l2 (costanti)

        // punto reale corrispondente alle coordinate baricentriche l (F(xi,eta) == media pesata dei tre vertici: P = l0*v0 + l1*v1 + l2*v2)
        // non dipende dall'elemento va bene per P1 e P2
        Point map(const Bary& l) const {
            return {l[0] * v[0].x + l[1] * v[1].x + l[2] * v[2].x,
                    l[0] * v[0].y + l[1] * v[1].y + l[2] * v[2].y};
        }
    };

    // definisco la funzione dentro l'header -->inline per includere l'header in piu' file senza dare problemi al linker
    inline CellGeometry cellGeometry(const Point& a, const Point& b, const Point& c) {
        CellGeometry g;
        g.v = {a, b, c};
        g.J = {{{b.x - a.x, c.x - a.x}, {b.y - a.y, c.y - a.y}}}; // v0 = a, v1 = b, v2 = c. J = [v1 - v0 | v2 - v0]
        g.det = g.J[0][0] * g.J[1][1] - g.J[0][1] * g.J[1][0]; // det di una 2x2
        PACS_REQUIRE(g.det > 0, "cellGeometry: triangolo degenere o orientato in senso orario");
        g.area = 0.5 * g.det; // area triangolo di riferimento = 0.5 --> det J e' il fattore di ingrandimento
        // gradienti di riferimento di l1 = xi e l2 = eta: (1,0) e (0,1).
        // Regola della catena: grad = J^{-T} grad_ref
        // grad(l1), grad(l2) = righe di J^{-1} = colonne di J^{-T},
        // con J^{-1} = (1/det) [J11 -J01; -J10 J00], e J^{-T} = (1/det) [J11 -J10; -J01 J00]
        g.gradLambda[1] = {g.J[1][1] / g.det, -g.J[0][1] / g.det};
        g.gradLambda[2] = {-g.J[1][0] / g.det, g.J[0][0] / g.det};
        // l0 = 1 - l1 - l2  ->  grad l0 = -(grad l1 + grad l2)
        g.gradLambda[0] = {-g.gradLambda[1][0] - g.gradLambda[2][0],
                           -g.gradLambda[1][1] - g.gradLambda[2][1]};
        return g;
    }

    // overload: qui geometria del triangolo con indice t della mesh m
    inline CellGeometry cellGeometry(const Mesh2D& m, int t) {
        const std::array<int, 3>& T = m.triangle(t); // salvo gli indici dei vertici del triangolo t
        return cellGeometry(m.vertex(T[0]), m.vertex(T[1]), m.vertex(T[2])); // chiamo cellGeometry nella versione con i tre vertici in input
    }

    // valori e gradienti fisici delle funzioni di base di un triangolo in un punto
    struct BasisValues {
        int n = 0;                                 // numero di funzioni di base usate: 3 per P1, 6 per P2
        // conosco a priori la dimensione che e' fissa, quindi uso un array
        std::array<double, kMaxLocalDofs> phi{};   // valori delle funzioni di base
        std::array<Grad, kMaxLocalDofs> dphi{};    // gradienti delle funzioni di base rispetto a (x, y) ( P1: saranno popolate le prime 3 righe e 2 colonne, P2: saranno popolate le 6 righe e 2 colonne)
    };

    // -----------------------------------------------------------------------
    // Elemento finito di riferimento. Ordine locale dei gradi di liberta':
    //   prima i vertici (v0, v1, v2), poi i lati (m0, m1, m2), con il lato k
    //   opposto al vertice k: la stessa convenzione di Mesh2D::triangleEdge.
    // -----------------------------------------------------------------------
    class FiniteElement {
    public:
        virtual ~FiniteElement() = default; // destructor virtuale di default: permette di distruggere un P1Element attraverso un puntatore a FiniteElement chiamando il distruttore giusto
        virtual int degree() const = 0;
        // quanti dof l'elemento mette su ogni vertice e lato (P1: 1 e 0, P2: 1 e 1).
        // Servono a FESpace per numerare i dof globali
        virtual int dofsPerVertex() const = 0;
        virtual int dofsPerEdge() const = 0;
        // quante funzioni di base ha un triangolo. Non e' virtuale perche' dipende dai due sopra ed il calcolo e' uguale per P1 e P2
        int numLocalDofs() const { return 3 * dofsPerVertex() + 3 * dofsPerEdge(); }
        // valori e gradienti nel punto l (baricentrico) del triangolo di geometria g.
        // Serve la geometria perche' i gradienti fisici dipendono dalla forma del triangolo
        virtual BasisValues eval(const Bary& l, const CellGeometry& g) const = 0;
    };

    // P1: phi_i = l_i   (vale 1 nel vertice i e 0 negli altri), gradienti costanti
    class P1Element : public FiniteElement {
    public:
        int degree() const override { return 1; }
        int dofsPerVertex() const override { return 1; }
        int dofsPerEdge() const override { return 0; }
        BasisValues eval(const Bary& l, const CellGeometry& g) const override {
            BasisValues b;
            b.n = 3;
            for (int i = 0; i < 3; ++i) {
                b.phi[i] = l[i];
                b.dphi[i] = g.gradLambda[i];
            }
            return b;
        }
    };

    // crea l'elemento di grado dato (per ora solo 1; il 2 si aggiunge qui)
    inline std::shared_ptr<const FiniteElement> makeElement(int degree) {
        PACS_REQUIRE(degree == 1, "makeElement: grado " << degree << " non ancora disponibile");
        return std::make_shared<P1Element>();
    }

}  // namespace pacscfd
