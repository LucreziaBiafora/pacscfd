// assembler.hpp - assemblaggio delle matrici e dei vettori della formulazione debole
// Tutto passa per lo spazio V (mesh, elemento, dof) e per una formula di quadratura:
// lo stesso codice vale per P1 e per P2.
#pragma once

#include <functional>

#include "algebra.hpp"
#include "fespace.hpp"
#include "quadrature.hpp"

namespace pacscfd {
    // alias per funzione di due scalari che restituisce uno scalare: serve per il termine noto f, il dato di Neumann h e per Dirichlet g
    // stesso tipo che riceve FESpace::interpolate
    using ScalarFunction = std::function<double(double x, double y)>;

    class Assembler {
    public:
        // quadDegree: grado di esattezza della quadratura sul triangolo.
        // Con il valore predefinito (-1) si usa 2k + 2, con k il grado dell'elemento
        // (al massimo 5): esatto per la massa e con margine per il termine noto.
        // costruttore che può essere chiamato con un solo argomento, dichiarato explicit per evitare conversioni automatiche.
        explicit Assembler(const FESpace& V, int quadDegree = -1);

        SparseMatrix stiffness() const;              // K_ij = int grad(phi_j) . grad(phi_i)
        SparseMatrix mass() const;                   // M_ij = int phi_j phi_i
        Vec load(const ScalarFunction& f) const;     // b_i  = int f phi_i
        // termine di Neumann sui lati di bordo con il tag dato: n_i = int_{Gamma_tag} h phi_i ds
        Vec neumann(int tag, const ScalarFunction& h) const;

        // accesso allo spazio e alla formula di quadratura scelta
        const FESpace& space() const { return V_; }
        const TriangleRule& rule() const { return *rule_; }

    private:
        const FESpace& V_;              // lo spazio deve vivere piu' a lungo dell'assemblatore ( la classe n on si puo' riassegnare con "=" )
        ClonePtr<TriangleRule> rule_;   // formula sul triangolo
        GaussLegendre edgeRule_;        // formula sui lati di bordo (3 punti, esatta fino al grado 5)
    };

}  // namespace pacscfd
