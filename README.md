# pacscfd - libreria agli elementi finiti per Stokes e Navier-Stokes in C++

Libreria C++17 per problemi di fluidodinamica incomprimibile in 2D (Stokes, Oseen, Navier-Stokes)
con il metodo degli elementi finiti su triangoli. Il progetto e' costruito un pezzo alla volta:
questa e' la **versione base**, con le fondamenta su cui si appoggeranno elementi finiti,
problemi, precondizionatori e solutori.

**Questa libreria utilizza Eigen**: vettori, matrici sparse e fattorizzazioni (LU, ILU)
vengono da [Eigen](https://eigen.tuxfamily.org) (solo header, gia' incluso in `third_party/`, licenza MPL2).
Il codice resta concentrato sulla parte numerica che serve alla CFD.

## Compilare

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build
```

Non serve installare nulla oltre a un compilatore C++17 e CMake (3.14 o successivo).

OpenMP: su Linux e' automatico. Il clang di Apple non lo ha: il codice compila lo stesso, in versione seriale
(con CMake lo si vede nel messaggio "OpenMP non trovato").

## Contenuto della versione base

| File | Contenuto |
|---|---|
| `include/pacscfd/common.hpp` | gerarchia di eccezioni, `PACS_REQUIRE`, controllo delle eccezioni floating point |
| `algebra.hpp` | alias `Vec`, `SparseMatrix` (Eigen) e piccoli helper (triplette, blocchi, Dirichlet, somme di riga) |
| `linsolve.hpp` / `.cpp` | wrapper LU/ILU di Eigen, `LinearOperator`, CG e GMRES flessibile |
| `factory.hpp` | factory generica come singleton |
| `quadrature.hpp` / `.cpp` | gerarchia `TriangleRule`, `ClonePtr`, regole sul triangolo fino al grado 5, Gauss-Legendre |
| `mesh.hpp` / `.cpp` | mesh triangolare: lati, bordo con tag, rettangolo strutturato, lettore Gmsh (formati 4.1 e 2.2, ASCII) |
| `pacscfd.hpp` | header unico che include tutti gli altri |
| `tests/` | test senza dipendenze esterne (`check.hpp`) |
| `meshes/` | mesh Gmsh usate dai test |

## Test

| Test | Cosa verifica |
|---|---|
| `test_algebra` | costruzione da triplette, matrici a blocchi, Dirichlet, LU diretta, CG e FGMRES (anche con proiezione sul nullspace), factory |
| `test_fem` | formule di quadratura (pesi, coordinate baricentriche, Gauss-Legendre, copia con `ClonePtr`) e mesh del rettangolo |
| `test_gmsh` | lettura delle mesh Gmsh (gomiti e cilindro): tag, area, bordo chiuso; la stessa mesh nei formati 4.1 e 2.2 deve dare lo stesso risultato |

## Scelte progettuali

* I solutori diretti (LU, ILU) sono quelli di Eigen; CG e GMRES flessibile sono scritti nella libreria
  perche' lavorano su operatori "matrix-free" (basta saper calcolare y = A x, senza assemblare la matrice)
  e accettano precondizionatori che contengono a loro volta solutori iterativi.
* La mesh orienta tutti i triangoli in senso antiorario e numera i lati una volta sola nel costruttore:
  il resto della libreria puo' contare su area positiva e normali uscenti corrette.
* I prodotti predefiniti delle factory sono registrati dalla funzione `registerBuiltin`, chiamata alla prima
  richiesta dell'istanza.
* La regola di quadratura di grado massimo e' 5 (verificata per esattezza sui monomi).


## Prossimi passi

Elementi finiti P1/P2 e assemblaggio, condizioni al contorno, problemi di Stokes, Oseen e Navier-Stokes,
precondizionatori a blocchi, schemi in tempo, post-processing e binding Python.
