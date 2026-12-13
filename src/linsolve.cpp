#include "pacscfd/linsolve.hpp"

#include <algorithm>
#include <cmath>

namespace pacscfd {


void DirectLU::factorize(const SparseMatrix& A) {
  PACS_REQUIRE(A.rows() == A.cols(), "DirectLU: matrice non quadrata"); // controllo che la matrice sia quadrata
  n_ = static_cast<int>(A.rows());
  ColMatrix Ac = A;  // SparseLU lavora per colonne mentre A e' stata memorizzata per righe
  lu_ = std::make_shared<Eigen::SparseLU<ColMatrix>>(); // creo un nuovo solutore SparseLU
  lu_->analyzePattern(Ac); // guardo DOVE sono gli elementi non nulli
  lu_->factorize(Ac); // calcola effettivamente L e U
  PACS_REQUIRE(lu_->info() == Eigen::Success, "DirectLU: fattorizzazione fallita (matrice singolare?)");
}

void DirectLU::solve(const Vec& b, Vec& x) const {
  PACS_REQUIRE(factored(), "DirectLU::solve: matrice non fattorizzata"); // ERRORE: se chiamo solve senza aver chiamato factorize
  PACS_REQUIRE(static_cast<int>(b.size()) == n_, "DirectLU::solve: b di dimensione errata"); // controllo che il termine noto abbia la dimensione giusta
  x = lu_->solve(b); // risolvo il sistema: sostituzione in avanti con  L e all'indietro con U
}

void ILU::factorize(const SparseMatrix& A, double dropTol, double fill) { // valori di default definiti nell'header
  // creo uno shared pointer a IncompleteLU di double di Eigen, vuoto
  // (se ilu_ puntava gia' a una fattorizzazione vecchia perche' factorize era gia' stata chiamata, il puntatore viene sostituito
  // e la fattorizzazione vecchia viene eliminata in automatico quando nessuno la usa piu')
  ilu_ = std::make_shared<Eigen::IncompleteLUT<double>>();
  ilu_->setDroptol(dropTol); // setto la soglia (utilizzata in relativo alla riga per U e in assoluto per L) per scartare gli elementi della riga
  ilu_->setFillfactor(static_cast<int>(fill)); // setFillfactor di Eigen vuole un int, decide quanti elementi tenere per riga
  ilu_->compute(A); // calcola la fattorizzazione
  PACS_REQUIRE(ilu_->info() == Eigen::Success, "ILU: fattorizzazione fallita"); // la fattorizzazione puo' fallire se trova una riga tutta nulla o se un pivot diventa 0
}

void ILU::solve(const Vec& r, Vec& z) const { // const perche' uso la fattorizzazione solo in lettura, non la modifico qui
  PACS_REQUIRE(ilu_ != nullptr, "ILU::solve: matrice non fattorizzata"); // controllo che sia gia' stata effettuata la fattorizzazione
  z = ilu_->solve(r); // prende il residuo r e restituisce il residuo precondizionato z: sostituzione in avanti con L^ e all'indietro con U^
}


  // gradiente coniugato: A, P SPD
  // trovo il minimo di f(x) = 1/2 xTAx - bTx, cioe' minimizzo l'errore in norma A: ||x - x*||_A
SolveStats cg(const LinearOperator& A, const Vec& b, Vec& x, const ApplyFn& pc,
              const KrylovOptions& opt) {
  const int n = A.rows();
  PACS_REQUIRE(static_cast<int>(b.size()) == n, "cg: b di dimensione errata"); // termine noto deve avere la stessa dimensione di A
  if (static_cast<int>(x.size()) != n) x = Vec::Zero(n); // se la soluzione ha gia' la dimensione giusta riparto da quella, altrimenti ne creo una nuova a 0
  SolveStats st;
  // creo i vettori per: r = residuo, z = residuo precondizionato, p = direzione di ricerca, Ap = il prodotto A*p
  Vec r = Vec::Zero(n), z = Vec::Zero(n), p = Vec::Zero(n), Ap = Vec::Zero(n);
  A.apply(x, Ap); // calcolo A*x e lo inserisco in Ap per non dover creare una quinta variabile, dato che Ax lo uso una volta sola
  r = b - Ap; // la sottrazione viene scritta direttamente in r senza vettori temporanei
  if (opt.project) opt.project(r); // se opt.project contiene una funzione la eseguo su r (tipicamente quando il problema ha le costanti nel nucleo: proietto sullo spazio dei vettori a media nulla per eliminare la parte costante, che A non vede e CG non potrebbe mai eliminare)
  const double nb = std::max(b.norm(), 1e-300); // serve per la tolleranza relativa e per salvare il residuo relativo nella history
  double nr = r.norm();
  st.initialResidual = nr; // salvo la norma del residuo iniziale (assoluto)
  const double tol = std::max(opt.atol, opt.rtol * nb); // criterio di stop quando il residuo e' minore della tolleranza ( se b e' minuscolo vince la tolleranza assoluta)
  if (nr <= tol) { // controllo se il punto di partenza e' gia' buono
    st.converged = true;
    st.finalResidual = nr;
    return st;
  }
  if (pc) pc(r, z); else z = r; // se la function pc non e' vuota la applico: z =  P^-1r
  if (opt.project) opt.project(z); // proietto anche z: il precondizionatore puo' reintrodurre una componente costante
  p = z; // la prima direzione e' semplicemente il residuo precondizionato
  double rz = r.dot(z); // con P SPD rz e' positivo per r diverso da 0
  for (int it = 1; it <= opt.maxit; ++it) { // comincio le iterazioni
    A.apply(p, Ap); // calcolo Ap (la parte costosa)
    const double pAp = p.dot(Ap);
    if (!(pAp > 0.0)) {  // perdita di definita positivita' (o NaN) se ad esempio ho usato CG su una matrice A non SPD
      st.iterations = it;
      st.finalResidual = nr;
      return st;
    }
    const double alpha = rz / pAp; // lunghezza del passo ( uso rTz che e' uguale a pTr)
    x += alpha * p; // mi sposto di alpha lungo la direzione p
    r -= alpha * Ap; // aggiorno il residuo
    if (opt.project) opt.project(r); //come prima, si toglie dal residuo l'eventuale componente costante
    nr = r.norm();
    st.history.push_back(nr / nb); // salvo nella  history il residuo relativo
    st.iterations = it;
    if (nr <= tol) { // controllo se sono andato a convergenza
      st.converged = true;
      break;
    }
    if (pc) pc(r, z); else z = r; // nuovo residuo precondizionato
    if (opt.project) opt.project(z); // come prima proietto anche z: il precondizionatore puo' reintrodurre una componente costante
    const double rz_new = r.dot(z);
    const double beta = rz_new / rz;
    rz = rz_new;
    p = z + beta * p; // aggiorno la direzione
  }
  st.finalResidual = nr;
  if (opt.project) opt.project(x); // proietto la soluzione scegliendo quella a media nulla
  return st;
}


// se non ho matrici SPD non posso usare CG, mi serve GMRES valido per ogni matrice invertibile: minimizzo il residuo
// (ES: sistema completo di Stokes simmetrico ma non definito positivo, Navier Stokes non e' nemmeno simmetrico per via del termine convettivo)
// implemento la versione Flessibile cosicche' il precondizionatore puo' contenere un metodo iterativo, quindi puo' cambiare a ogni passo
SolveStats fgmres(const LinearOperator& A, const Vec& b, Vec& x, const ApplyFn& pc,
                  const KrylovOptions& opt) {
  const int n = A.rows();
  PACS_REQUIRE(static_cast<int>(b.size()) == n, "fgmres: b di dimensione errata"); // controllo dimensione termine noto
  if (static_cast<int>(x.size()) != n) x = Vec::Zero(n); // se x non ha la dimensione giusta, parto da 0
  const int m = std::max(1, std::min(opt.restart, n));  // numero massimo di passi prima  del restart (dimensione massima della base)
  SolveStats st;
  const double nb = std::max(b.norm(), 1e-300); // norma del termine noto
  const double tol = std::max(opt.atol, opt.rtol * nb); // tolleranze assoluta e relativa (criterio di stop)

  std::vector<Vec> V(m + 1), Z(m); // V: base ortonormale di Krylov (dopo k passi ha k+1 vettori). Z: vettori della base precondizionati z_j = P^-1 v_j (servono per FGMRES)
  std::vector<std::vector<double>> H(m + 1, std::vector<double>(m, 0.0)); // matrice di Hessenberg (m+1) x m (vettore di righe): A*Z_k = V_{k+1}*H_k
  std::vector<double> cs(m), sn(m), g(m + 1); // coseni c e seni s per le rotazioni. g: termine noto beta*e1 del problema piccolo, ruotato insieme ad H
  Vec r = Vec::Zero(n), w = Vec::Zero(n); // residuo e w (nuovo vettore dello spazio di Krylov) vettore di supporto per ortogonalizzare e normalizzare quello che poi diventa v il vettore della base
  bool first = true; // per sapere se siamo al primo ciclo, prima di ogni restart serve per salvare il residuo iniziale vero
  int total = 0; // somma il numero totale di iterazioni in ogni restart
  while (total < opt.maxit) { // si parte da x, si costruisce una base di al massimo m vettori, si aggiorna x, e si butta la base
    A.apply(x, w); // calcolo Ax che memorizziamo in w che uso solo qui per il calcolo del residuo per non creare  un  vettore  nuovo (dopo viene usato per la  creazione della base)
    r = b - w; // residuo
    if (opt.project) opt.project(r); // ES: proietto il residuo sullo spazio dei vettori a media nulla
    double beta = r.norm(); //  norma del residuo, cambia ad ogni restart ( da non confondere con il beta di CG che era il fattore di correzione della direzione)
    if (first) { // memorizzo il residuo iniziale solo alla solo al primo ciclo, non ad ogni restart
      st.initialResidual = beta;
      first = false;
    }
    st.finalResidual = beta; // residuo finale aggiornato sempre
    if (beta <= tol) { // controllo se sono arrivato a convergenza
      st.converged = true;
      return st; //  return perchè ho finito perche' non c'e' niente da fare dopo, x e' gia' quella giusta
    }
    V[0] = r / beta; // primo residuo normalizzato (primo vettore della base ortonormale da cui si costruiscono tutti gli altri)
    std::fill(g.begin(), g.end(), 0.0); // rimetto a 0 tutti gli elementi  di g
    g[0] = beta; // termine noto beta e1
    int k = 0; // passi fatti nel corrente ciclo di restart (dichiarata qui perche' utilizzata anche dopo il for)
    for (; k < m && total < opt.maxit; ++k, ++total) {  // costruzione della base. itero fino alla fine delle iterazioni prima del restart e fino alla fine delle iterazioni totali
      if (pc) pc(V[k], Z[k]); else Z[k] = V[k]; // applico  il precondizionatore al vettore k della base e lo memorizzo in Z. il precondizionatore  puo' contenere  un solutore iterativo
      A.apply(Z[k], w); // w = AZ[k] nuovo vettore dello spazio di Krylov  (precondizionato)
      if (opt.project) opt.project(w); // ogni nuovo v nasce da w che deve essere a media nulla, percio' lo proietto
      for (int i = 0; i <= k; ++i) {  // Gram-Schmidt modificato: ogni coefficiente usa il w gia' aggiornato (piu' stabile del classico)
        H[i][k] = w.dot(V[i]);
        w -= H[i][k] * V[i]; // elimino da w la sua componente lungo ognuno dei vettori della base gia' costruiti (proiezione su v)
      }
      H[k + 1][k] = w.norm(); // elemento della sottodiagonale di H. w contiene solo la parte di A z_k perpendicolare a tutti i vettori della base. serve per la rotazione.
      if (H[k + 1][k] > 1e-300) V[k + 1] = w / H[k + 1][k]; else V[k + 1] = Vec::Zero(n);  // nuovo vettore della base con controllo della divisione per 0: la soluzione esatta si trova già nello spazio costruito
      for (int i = 0; i < k; ++i) {  // applico alla colonna nuova tutte le rotazioni precedenti
        const double t = cs[i] * H[i][k] + sn[i] * H[i + 1][k]; // rotazione della riga i, salvata in t: la riga i+1 (sotto) deve usare il valore VECCHIO di H[i][k]
        H[i + 1][k] = -sn[i] * H[i][k] + cs[i] * H[i + 1][k]; // rotazione della riga i+1
        H[i][k] = t; // ora posso salvare la rotazione della riga i
      }
      // ora calcolo la rotazione nuova che deve azzerare H[k+1][k]
      const double d = std::hypot(H[k][k], H[k + 1][k]); // d = sqrt(a^2 + b^2), lunghezza del vettore (a, b): la rotazione lo porta in (d, 0).
      cs[k] = d > 0 ? H[k][k] / d : 1.0; // se d = 0 non c'e' niente da ruotare --> identita'
      sn[k] = d > 0 ? H[k + 1][k] / d : 0.0;
      H[k][k] = d; // applico la rotazione
      H[k + 1][k] = 0.0; // la colonna k è triangolare
      g[k + 1] = -sn[k] * g[k]; // applico la rotazione agli elementi k e k+1 del termine noto
      g[k] = cs[k] * g[k];
      const double res = std::abs(g[k + 1]); // stima di ||b - Ax|| (non precondizionato) senza calcolare x: |s| * residuo precedente, quindi non cresce mai
      st.history.push_back(res / nb); // salvo il residuo relativo dell'iterazione
      st.finalResidual = res;
      if (res <= tol) { // check sul residuo  (condizione di convergenza)
        ++k;
        ++total;
        break; // break e non return perche' devo ancora calcolare x
      }
    }
    // risolvo il sistema triangolare H y = g
    std::vector<double> y(k, 0.0); // contiene i coefficienti della combinazione x = x0 + sum(y_j*z_j)
    for (int i = k - 1; i >= 0; --i) { // eseguo la sostituzione all'indietro
      double s = g[i]; // accumulatore locale, cosi' g non viene modificato
      for (int j = i + 1; j < k; ++j) s -= H[i][j] * y[j]; // elimino i contributi delle incognite gia' calcolate moltiplicate per i coefficienti della riga i
      y[i] = s / H[i][i];
    }
    // aggiorno x = x + Z y
    for (int i = 0; i < k; ++i) x += y[i] * Z[i]; // uso i vettori precondizionati aggiornati ad ogni passo poiche' P^-1 puo' cambiare in FGMRES
    st.iterations = total; // memorizzo le iterazioni

    // se la stima del residuo e' sotto tolleranza, verifico con il residuo vero
    // (stima perche' V non e' perfettamente ortonormale e ogni operazione puo' produrre piccoli errori di arrotondamento)
    if (st.finalResidual <= tol) {
      A.apply(x, w); // w = Ax
      r = b - w; // residuo vero
      if (opt.project) opt.project(r); // proietto r
      st.finalResidual = r.norm(); // aggiorno con la norma del residuo vero
      if (st.finalResidual <= tol) { // controllo di essere arrivato a convergenza
        st.converged = true;
        return st;
      }
    }
  }
  return st;
}

}  // namespace pacscfd
