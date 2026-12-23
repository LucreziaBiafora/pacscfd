// bc.hpp - condizioni di Dirichlet: si raccolgono per tag di bordo e si impongono
// sul sistema gia' assemblato A x = b (le condizioni di Neumann invece sono un
// integrale, e stanno in Assembler::neumann).
#pragma once

#include <map>
#include <vector>

#include "algebra.hpp"
#include "assembler.hpp"
#include "fespace.hpp"

namespace pacscfd {

    // Come imporre x_i = g_i sui dof di Dirichlet:
    //   Elimination: righe e colonne dell'identita', con correzione del termine noto
    //                (la matrice resta simmetrica: si puo' usare CG)
    //   Penalty:     A_ii += p, b_i += p * g_i, con p = max|A_jj| / eps:
    //                x_i = g_i solo approssimativamente, errore dell'ordine di eps
    enum class DirichletMethod { Elimination, Penalty };

    class DirichletBC {
    public:
        explicit DirichletBC(const FESpace& V) : V_(V) {} // costruttore con un argomento: explicit perche' voglio evitare di convertire uno spazio in una condizione al bordo

        // phi = g sui lati di bordo con il tag dato. Se un dof e' su due bordi
        // (uno spigolo), vale l'ultima condizione aggiunta.
        // Restituisce *this, cosi' si possono concatenare: bc.add(1, g).add(2, h)
        DirichletBC& add(int tag, const ScalarFunction& g);

        int size() const { return static_cast<int>(values_.size()); } // numero di dof vincolati
        std::vector<int> dofs() const;   // dof vincolati, in ordine crescente
        // vettore lungo numDofs(): g sui dof vincolati, 0 altrove.
        // Serve per correggere il termine noto con b-Ag, dove Ag contiene solo il contributo delle colonne vincolate
        Vec values() const;
        // mask[i] = 1 se il dof i e' vincolato. Serve per applyDirichletToMatrix.
        // Uso char invece di bool perche' vector<bool> non contiene veri bool,
        // salva ogni valore in un singolo bit, mentre con char abbiamo un normale byte che vale 0,1
        std::vector<char> mask() const;

        // impone le condizioni su A e b (entrambi modificati)
        void apply(SparseMatrix& A, Vec& b, DirichletMethod method = DirichletMethod::Elimination,
                   double eps = 1e-10) const;

    private:
        const FESpace& V_; // lo spazio deve vivere piu' a lungo dell'oggetto
        std::map<int, double> values_;   // dof -> valore imposto (ordinata per dof, senza ripetizioni)
    };

}  // namespace pacscfd
