// linsolve.hpp - solutori lineari.
//
// Cosa fa Eigen per noi:   LU sparsa (SparseLU, riordino COLAMD), ILU (IncompleteLUT).
// Cosa resta qui:          CG e GMRES *flessibile* con proiezione sul nullspace e
//                          operatori "matrix-free" (il complemento di Schur non si assembla
//                          mai). Eigen ha CG e GMRES, ma con un precondizionatore fisso e
//                          senza GMRES flessibile: servono quando il precondizionatore
//                          contiene a sua volta solve iterativi.
#pragma once

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseLU>
#include <functional>
#include <memory>
#include <vector>

#include "algebra.hpp"
#include "common.hpp"

namespace pacscfd {

// Applicazione di un precondizionatore: z = P^{-1} r
using ApplyFn = std::function<void(const Vec& r, Vec& z)>;

// Interfaccia "y = A x": e' tutto cio' che CG e GMRES chiedono a una matrice.
class LinearOperator {
 public:
    virtual ~LinearOperator() = default; // destructor virtuale che permette di distruggere un oggetto di classe derivata attraverso un puntatore alla base
    virtual int rows() const = 0;
    virtual int cols() const = 0;
    virtual void apply(const Vec& x, Vec& y) const = 0;
};

// Wrapper di una SparseMatrix di Eigen: la presenta come LinearOperator (y = A x)
// cosi' puo' essere passata a cg e fgmres. Non copia la matrice, ne salva l'indirizzo:
// la matrice deve vivere piu' a lungo dell'operatore.
class MatrixOperator : public LinearOperator {
 public:
    explicit MatrixOperator(const SparseMatrix& A) : A_(&A) {} // explicit cosi' impediamo conversioni automatiche
    int rows() const override { return static_cast<int>(A_->rows()); }
    int cols() const override { return static_cast<int>(A_->cols()); }
    void apply(const Vec& x, Vec& y) const override { y.noalias() = *A_ * x; } // esplicitiamo che y non è uguale a x cosi' il calcolo scrive direttamente in y senza creare copie temporanee

 private:
    // salvo solo l'indirizzo (nessuna copia): la matrice deve sopravvivere
    // all'operatore. Per questo lo si crea dentro la chiamata, es. cg(MatrixOperator(A), ...)
    const SparseMatrix* A_;
};

// Solutore diretto: wrapper per Eigen::SparseLU
class DirectLU {
 public:
    DirectLU() = default; // costruttore di default: vuoto non ancora fattorizzato
    explicit DirectLU(const SparseMatrix& A) { factorize(A); } // creo l'oggetto e lo fattorizzo subito. explicit per evitare che una matrice venga convertita in DirectLU senza volerlo
    void factorize(const SparseMatrix& A);
    void solve(const Vec& b, Vec& x) const; // passo il Vec in cui voglio scrivere la soluzione. costanti perchè risolvere non modifica la fattorizzazione
    Vec solve(const Vec& b) const { // overload: il Vec è creato qui dentro e ritornato. uso la prima versione di solve
        Vec x;
        solve(b, x);
        return x;
    }
    int size() const { return n_; }
    bool factored() const { return n_ > 0; }

 private:
    using ColMatrix = Eigen::SparseMatrix<double, Eigen::ColMajor, int>; // matrice sparsa memorizzata per colonne (Eigen la vuole cosi')
    int n_ = 0;
    // la fattorizzazione A = LU calcolata da Eigen.
    // shared_ptr: SparseLU non si copia, cosi' DirectLU (e i
    // precondizionatori che lo contengono) restano copiabili;
    // le copie condividono la fattorizzazione, usata solo in lettura.
    std::shared_ptr<Eigen::SparseLU<ColMatrix>> lu_;
};

// ILU (Eigen::IncompleteLUT): al posto di A un'approssimazione facile da invertire
class ILU {
 public:
    ILU() = default; // costruttore di default: vuoto
    explicit ILU(const SparseMatrix& A, double dropTol = 1e-4, double fill = 10.0) { // costruttore che fattorizza subito
        factorize(A, dropTol, fill); // dropTol: tolleranza relativa per scartare gli elementi di una riga piccoli rispetto agli altri. fill: fattore di riempimento
    }
    void factorize(const SparseMatrix& A, double dropTol = 1e-4, double fill = 10.0);// dropTol: tolleranza relativa per scartare gli elementi di una riga piccoli rispetto agli altri. fill: fattore di riempimento
    void solve(const Vec& r, Vec& z) const; // z = P^-1 r

 private:
    // la ILU calcolata da Eigen (P = L~U~ ≈ A). shared_ptr: IncompleteLUT non si copia, cosi' ILU resta
    // copiabile e le copie condividono la stessa fattorizzazione.
    // Vuoto (nullptr) finche' non si chiama factorize.
    std::shared_ptr<Eigen::IncompleteLUT<double>> ilu_;
};

// Krylov

// Resoconto del solutore
struct SolveStats {
    bool converged = false; // tolleranza raggiunta prima del limite di iterazioni
    int iterations = 0; // numero di iterazioni effettuate
    double initialResidual = 0.0; // norma 2 assoluta del residuo iniziale (non precondizionato)
    double finalResidual = 0.0;   // norma 2 assoluta del residuo finale (non precondizionato)
    std::vector<double> history;  // residuo relativo per iterazione
};

struct KrylovOptions { // impostazioni per il solutore
    double rtol = 1e-10; // tolleranza relativa rtol*||b||
    double atol = 1e-14; // tolleranza assoluta
    int maxit = 1000;
    int restart = 80; // solo FGMRES: dopo 80 iterazioni si resetta la base
    std::function<void(Vec&)> project;  // proiezione sul complemento del nullspace: proietta sullo spazio dei vettori a media nulla, ortogonale alle costanti
};

// CG: usato quando la matrice A e' simmetrica definita positiva (es: rigidezza e massa)
SolveStats cg(const LinearOperator& A, const Vec& b, Vec& x, const ApplyFn& pc,
              const KrylovOptions& opt = {});
// Flexible GMRES: fuziona con tutte le matrici invertibili. Accetta precondizionatori che contengono altri solutori iterativi (non fissi come per GMRES)
SolveStats fgmres(const LinearOperator& A, const Vec& b, Vec& x, const ApplyFn& pc,
                  const KrylovOptions& opt = {});

}  // namespace pacscfd
