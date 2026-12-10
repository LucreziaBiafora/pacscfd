// algebra.hpp - algebra lineare: tutto il lavoro e' fatto da Eigen.
// creo degli alias per riutilizzarli nel resto della libreria
// e le funzioni che mi serviranno per costruire le matrici sparse,
// fare operazioni sulle righe e imporre le condizioni di Dirichlet

#pragma once

#include <Eigen/Dense>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <vector>

namespace pacscfd {

    using Vec = Eigen::VectorXd;

    using SparseMatrix = Eigen::SparseMatrix<double, Eigen::RowMajor, int>;
    using Triplet = Eigen::Triplet<double>;
    using TripletList = std::vector<Triplet>;

// Costruiamo la matrice dalle triple (i, j, v); i duplicati vengono sommati
// (e' esattamente cio' che serve all'assemblaggio degli elementi finiti).
    inline SparseMatrix fromTriplets(int rows, int cols, const TripletList& t) {
        SparseMatrix M(rows, cols);
        M.setFromTriplets(t.begin(), t.end());
        return M;
    }

// Matrice a blocchi [[A, 0], [0, A]]  (le due componenti della velocita')
    inline SparseMatrix blockDiag2(const SparseMatrix& A) {
        TripletList t;
        t.reserve(2 * static_cast<std::size_t>(A.nonZeros()));
        for (int i = 0; i < A.outerSize(); ++i)
            for (SparseMatrix::InnerIterator it(A, i); it; ++it) { // scorre gli elementi non nulli della riga i
                t.emplace_back(it.row(), it.col(), it.value());
                t.emplace_back(A.rows() + it.row(), A.cols() + it.col(), it.value());
            }
        return fromTriplets(2 * A.rows(), 2 * A.cols(), t); // costruisco la matrice diagonale a blocchi
    }

// Impone a una matrice un vincolo di Dirichlet "simmetrico": le righe e colonne
// dei dof con mask[i] != 0 diventano quelle dell'identita'.
    inline void applyDirichletToMatrix(SparseMatrix& A, const std::vector<char>& mask) {
        for (int i = 0; i < A.outerSize(); ++i)
            for (SparseMatrix::InnerIterator it(A, i); it; ++it)
                if (mask[it.row()] || mask[it.col()])
                    it.valueRef() = (it.row() == it.col() && mask[it.row()]) ? 1.0 : 0.0;
    }

// Somme delle righe (serve per la massa "lumped")
    inline Vec rowSums(const SparseMatrix& A) { return A * Vec::Ones(A.cols()); }

}  // namespace pacscfd
