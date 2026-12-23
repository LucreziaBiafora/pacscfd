// bc.cpp - imposizione delle condizioni di Dirichlet
#include "pacscfd/bc.hpp"

namespace pacscfd {

    // costruttore già definito nell'header

    DirichletBC& DirichletBC::add(int tag, const ScalarFunction& g) {
        const std::vector<int> dofs = V_.boundaryDofs(tag); // chiedo allo spazio i dof sui lati di bordo con il tag dato (P1: vertici, P2: vertici + punti medi)
        PACS_REQUIRE(!dofs.empty(), "DirichletBC: nessun dof sul bordo con tag " << tag);
        for (int i : dofs) { // Per ogni dof del bordo prendo la sua posizione e calcolo il valore imposto g(x, y).
            const Point& p = V_.dofPoint(i);
            values_[i] = g(p.x, p.y);  // se il dof c'era gia', il valore viene sostituito, altrimenti lo creo
        }
        return *this;
    }

    std::vector<int> DirichletBC::dofs() const { // copio le chiavi della mappa in un vettore
        std::vector<int> d;
        d.reserve(values_.size()); // la dimensione è nota
        for (const auto& kv : values_) d.push_back(kv.first); // già in ordine crescente
        return d;
    }

    Vec DirichletBC::values() const { // valori imposti solo nei dof vincolati, 0 altrove
        Vec g = Vec::Zero(V_.numDofs());
        for (const auto& kv : values_) g[kv.first] = kv.second;
        return g;
    }

    std::vector<char> DirichletBC::mask() const { // maschera che indica con 1 la posizione dei dof vincolati, 0 altrove
        std::vector<char> m(V_.numDofs(), 0);
        for (const auto& kv : values_) m[kv.first] = 1;
        return m;
    }

    void DirichletBC::apply(SparseMatrix& A, Vec& b, DirichletMethod method, double eps) const {
        PACS_REQUIRE(A.rows() == V_.numDofs() && A.cols() == V_.numDofs() && b.size() == V_.numDofs(),
                     "DirichletBC::apply: dimensioni di A o b diverse da numDofs()");
        if (method == DirichletMethod::Elimination) {
            // 1. correzione del termine noto, con la matrice ancora intatta:
            //    b <- b - A g, dove g vale il dato sui dof vincolati e 0 altrove.
            //    Sposta a destra il contributo dei valori imposti (le colonne che stiamo per azzerare)
            b -= A * values(); // prodotto matrice vettore di Eigen
            // 2. righe e colonne dei dof vincolati diventano quelle dell'identita'
            applyDirichletToMatrix(A, mask());
            // 3. la riga i ora dice x_i = b_i: metto il valore imposto
            for (const auto& kv : values_) b[kv.first] = kv.second;
        } else {
            PACS_REQUIRE(eps > 0, "DirichletBC::apply: eps deve essere positivo");
            // penalita' scalata con l'elemento diagonale piu' grande in valore assoluto, cosi' non dipende dall'unita' di misura
            const double scale = A.diagonal().cwiseAbs().maxCoeff();
            const double penalty = scale / eps;
            for (const auto& kv : values_) {
                A.coeffRef(kv.first, kv.first) += penalty;
                b[kv.first] += penalty * kv.second;
            }
        }
    }

}  // namespace pacscfd
