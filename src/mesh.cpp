#include "pacscfd/mesh.hpp"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <unordered_map>

namespace pacscfd {

    namespace { // namespace anonimo per rendere il contenuto visibile solo in questo file
        using EdgeKey = std::pair<int, int>; // i due vertici di un lato
        EdgeKey key(int a, int b) { return a < b ? EdgeKey{a, b} : EdgeKey{b, a}; } // restituisce una coppia ordinata con il il vertice piu' piccolo per primo
    }  // namespace

    // costruttore: prende i parametri per valore e poi usiamo  il costruttore per spostamento di std::vector
    // per l'inizializzazione in modo da non sprecare memoria (qui std::move funge da "cast" a rvalue)
    // segs viene usato solo nel costruttore
    Mesh2D::Mesh2D(std::vector<Point> vertices, std::vector<std::array<int, 3>> triangles,
                   const std::vector<std::array<int, 3>>& segs, std::map<std::string, int> tagNames)
            : vertices_(std::move(vertices)), tris_(std::move(triangles)), tagNames_(std::move(tagNames)) {
        const int nv = numVertices();
        PACS_REQUIRE(nv > 0 && !tris_.empty(), "mesh vuota"); // controllo che la mesh non sia vuota
        // orienta in senso antiorario ed da errore in caso di triangoli degeneri
        for (std::size_t t = 0; t < tris_.size(); ++t) {
            auto& T = tris_[t];
            for (int v : T) PACS_REQUIRE(v >= 0 && v < nv, "triangolo " << t << ": vertice fuori range"); // controllo che ogni indice di vertice sia tra 0 e nv-1
            const Point &a = vertices_[T[0]], &b = vertices_[T[1]], &c = vertices_[T[2]];
            const double det = (b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y); // se positivo a->b->c gira in senso antiorario
            if (det == 0.0) throw MeshError("triangolo degenere (area nulla): indice " + std::to_string(t)); // i tre vertici sono allineati o due di loro coincidono
            if (det < 0) std::swap(T[1], T[2]); // scambio secondo e terzo vertice per renderlo antiorario
        }
        // lati globali
        std::map<EdgeKey, int> edgeId; // mappa dei lati: associo ogni lato (coppia di vertici) al suo numero globale
        std::map<EdgeKey, std::vector<std::pair<int, int>>> edgeTris;  // associo ogni lato globale EdgeKey alla lista di triangoli che lo contengono
        triEdges_.resize(tris_.size());  // contiene gli indici globali  dei  tre  lati di ogni triangolo. Porto la dimensione al numero di triangoli e sotto lo riempio
        for (std::size_t t = 0; t < tris_.size(); ++t) // scorro i triangoli
            for (int k = 0; k < 3; ++k) { // scorro i tre lati locali (lato k e' quello opposto al vertice k)
                const EdgeKey ek = key(tris_[t][(k + 1) % 3], tris_[t][(k + 2) % 3]); // chiave ordinata della coppia di vertici (globali) del lato k
                auto it = edgeId.find(ek); // cerco  il lato ek
                if (it == edgeId.end()) { // il lato ek non e' gia' presente quindi lo aggiungo
                    // il numero del nuovo lato e' pari alla dimensione del vettore che li contiene tutti
                    it = edgeId.emplace(ek, static_cast<int>(edgeVerts_.size())).first; // emplace restituisce una coppia (iteratore, booleano) che indica se l'inserimento e' avvenuto
                    edgeVerts_.push_back(ek); // aggiungo il lato (coppia di vertici) alla lista dei vertici
                }
                triEdges_[t][k] = it->second; // inserisco il numero globale del lato
                edgeTris[ek].push_back({static_cast<int>(t), k}); // a quale triangolo appartiene ciascun lato (se a 1 solo --> bordo)
            }
        for (const auto& kv : edgeTris)
            if (kv.second.size() > 2) //kv.second corrisponde al vector che contiene la coppia (triangolo, lato locale)
                throw MeshError("lato condiviso da piu' di due triangoli: mesh non conforme");

        // lati di bordo con tag
        std::map<EdgeKey, int> given; // ad ogni elemento dichiarato associo il suo tag
        for (const auto& s : segs) given[key(s[0], s[1])] = s[2]; // segs contiene i segmenti di bordo con la loro etichetta
        for (const auto& kv : edgeTris) { // scorro tutti i lati
            if (kv.second.size() != 1) continue;  // lato interno
            const auto [t, k] = kv.second[0]; // se sono arrivato qui significa che kv.second.size()==1
            BoundaryEdge be;
            be.v0 = tris_[t][(k + 1) % 3];  // antiorario rispetto al triangolo (la normale uscente e' a dx)
            be.v1 = tris_[t][(k + 2) % 3];
            auto g = given.find(kv.first); // kv.first: indice lato globale
            be.tag = (g == given.end()) ? 0 : g->second;
            be.tri = t;
            be.localEdge = k;
            be.edge = edgeId.at(kv.first); // edgeId: coppia (vertici, lato globale)
            bedges_.push_back(be); // inserisci nel membro provato della classe
        }
        for (const auto& kv : given)  // segmenti dichiarati ma non sul bordo: li ignoriamo
            if (edgeTris.find(kv.first) == edgeTris.end() || edgeTris.at(kv.first).size() != 1) {
                // I segmenti di segs che non sono lati di bordo (es. linee interne scritte da Gmsh)
                // non vengono mai cercati nel ciclo sopra, quindi sono ignorati senza errore.
            }
    }

    int Mesh2D::tag(const std::string& name) const { // trasformo il nome di bordo nel suo numero (tag: 1 -->"left")
        auto it = tagNames_.find(name); // cerco name nella mappa dei tag accettabili
        if (it == tagNames_.end()) { // name non e' nella mappa; elengo quelli ammissibili
            std::ostringstream os;
            os << "nome di bordo sconosciuto '" << name << "'. Disponibili:";
            for (const auto& kv : tagNames_) os << " " << kv.first << "(" << kv.second << ")";
            throw InvalidInput(os.str());
        }
        return it->second; // first name second tag
    }

    std::vector<int> Mesh2D::boundaryTags() const { // restituisce l'elenco dei tag che appaiono sul bordo
        std::set<int> s; // uso set perche' e' un insieme ordinato e senza ripetizioni
        for (const auto& e : bedges_) s.insert(e.tag);
        return {s.begin(), s.end()};
        // se alcuni dati di bordo non hanno etichetta, il tag sara' 0
    }

    double Mesh2D::triangleArea(int t) const {
        const auto& T = tris_[t]; // i tre indici dei vertici del triangolo t
        const Point &a = vertices_[T[0]], &b = vertices_[T[1]], &c = vertices_[T[2]];
        return 0.5 * ((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y)); // i vertici sono in senso anti orario --> det >0
    }

    double Mesh2D::area() const {
        double s = 0;
        for (int t = 0; t < numTriangles(); ++t) s += triangleArea(t);
        return s;
    }

    double Mesh2D::minEdgeLength() const {
        double m = 1e300;
        for (const auto& e : edgeVerts_) // calcolo la lunghezza di un lato (ipotenusa) partendo dai suoi vertici globali sqrt(dx^2+dy^2)
            m = std::min(m, std::hypot(vertices_[e.first].x - vertices_[e.second].x,
                                       vertices_[e.first].y - vertices_[e.second].y));
        return m;
    }
    double Mesh2D::maxEdgeLength() const {
        double m = 0;
        for (const auto& e : edgeVerts_)
            m = std::max(m, std::hypot(vertices_[e.first].x - vertices_[e.second].x,
                                       vertices_[e.first].y - vertices_[e.second].y));
        return m;
    }

// ===========================================================================
// rectangle
// ===========================================================================
    std::shared_ptr<const Mesh2D> Mesh2D::rectangle(int nx, int ny, double x0, double x1, double y0,
                                                    double y1, bool crossed) { //static
        // numero di celle in x e y, gli estremi, e come dividere ogni cella
        PACS_REQUIRE(nx >= 1 && ny >= 1, "rectangle: nx, ny >= 1");
        PACS_REQUIRE(x1 > x0 && y1 > y0, "rectangle: estremi non validi");
        std::vector<Point> V;
        V.reserve((nx + 1) * (ny + 1)+ (crossed ? nx * ny : 0)); // se ho nx celle, avro' nx + 1 vertici. Se crossed = true devo aggiungere anche il vertice del centro cella
        for (int j = 0; j <= ny; ++j) // righe
            for (int i = 0; i <= nx; ++i) // colonne
                V.push_back({x0 + (x1 - x0) * i / nx, y0 + (y1 - y0) * j / ny}); // si parte da x0 e si avanza con passi uguali di lunghezza (x1-x0)/nx
        // creo una lambda che restituisce l'indice del vertice in V a partire dagli indici i,j
        // uso una lambda perche'  serve sono qui dentro e perche' dipende da nx catturata tramite [&] senza doverla copiare
        auto id = [&](int i, int j) { return j * (nx + 1) + i; };
        std::vector<std::array<int, 3>> T;
        if (crossed) {  // aggiunge il centro della cella: 4 triangoli per cella
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    const int c = static_cast<int>(V.size()); // indice del centro della cella
                    V.push_back({x0 + (x1 - x0) * (i + 0.5) / nx, y0 + (y1 - y0) * (j + 0.5) / ny}); // aggiungo l'indice del centro in coda a quelli gi presenti
                    T.push_back({id(i, j), id(i + 1, j), c});
                    T.push_back({id(i + 1, j), id(i + 1, j + 1), c});
                    T.push_back({id(i + 1, j + 1), id(i, j + 1), c});
                    T.push_back({id(i, j + 1), id(i, j), c});
                }
        } else { // 2 triangoli per cella
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    T.push_back({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
                    T.push_back({id(i, j), id(i + 1, j + 1), id(i, j + 1)});
                }
        }
        std::vector<std::array<int, 3>> S; // segmenti di bordo
        for (int j = 0; j < ny; ++j) {
            S.push_back({id(0, j), id(0, j + 1), 1});   // lato sinistro (i = 0) -> tag 1
            S.push_back({id(nx, j), id(nx, j + 1), 2}); // lato destro (i = nx)  -> tag 2
        }
        for (int i = 0; i < nx; ++i) {
            S.push_back({id(i, 0), id(i + 1, 0), 3});   // lato sotto (j = 0)  -> tag 3
            S.push_back({id(i, ny), id(i + 1, ny), 4}); // lato sopra (j = ny) -> tag 4
        }
        // non serve std::move(S) dato che S e' locale e serve solo al costruttore, posso passarla come lvalue
        return std::make_shared<const Mesh2D>(std::move(V), std::move(T), S,
                                              std::map<std::string, int>{{"left", 1}, {"right", 2},
                                                                         {"bottom", 3}, {"top", 4}});
    }

// ===========================================================================
// Lettore Gmsh (ASCII 4.1 e 2.2)
// ===========================================================================
    namespace { // visibile solo in questo file

        struct GmshData {
            std::unordered_map<long, int> nodeIndex; // traduciamo il tag che ci da gmsh (la lista parte da 1 e puo' avere buchi) nella posizione del nodo nel nostro vettore nodes
            // unordered map perche' cercare un tag costa meno e non ci interessa l'ordine
            std::vector<Point> nodes; // cordinate x,y  dei nodi nell'ordine dei nostri indici
            std::vector<std::array<int, 3>> tris; // triangoli identificati dai loro 3 indici di nodo
            std::vector<std::array<int, 3>> segs; // segmenti di bordo: v0,v1 e tag (ad esempio 1 = "inlet")
            std::map<std::string, int> names; // mappa nome->numero bordo (sezione $PhysicalNames)
        };

        std::string nextToken(std::istream& is, const std::string& what) { // accetta sia file std::ifstream che stringhe generiche std::istringstream
            std::string s;
            if (!(is >> s)) throw IOError("Gmsh: file troncato mentre si legge " + what); //  legge finche' non trova un nuovo spazio
            return s;
        }
        long readLong(std::istream& is, const std::string& what) {  // trasformiamo quello che leggiamo con next token da  una stringa a un int long
            return std::stol(nextToken(is, what));
        }
        double readDouble(std::istream& is, const std::string& what) { // trasformiamo quello che leggiamo con next token da  una stringa a un double
            return std::stod(nextToken(is, what));
        }
        void skipSection(std::istream& is, const std::string& name) { // avanza fino alla riga che chiude la sezione,  identificata  con $End...
            std::string line;
            const std::string end = "$End" + name.substr(1); // prendo la  stringa name dalla posizione 1 (elimino "$") e ci metto davanti $End
            while (std::getline(is, line)) { // leggo la linea intera fino all'a capo . Itero fino alla  fine del file
                // uso getline cosi' non registro l'a capo ma lo consumo posizionando lo stream all'inizio della prossima riga
                if (line.compare(0, end.size(), end) == 0) return; // faccio il compare dei primi end.size caratteria partire dalla posizione 0. se sono uguali a end ritorno 0
            }
            throw IOError("Gmsh: sezione " + name + " non terminata"); // se  non trovo la rica  uguale a end la sezione non e' terminata
        }

        void readV41(std::istream& is, GmshData& g) { // legge il file .msh in formato 4.1. is stream del file e gcontenitore da riempire
            // $Entities  : numPoints numCurves numSurfaces numVolumes
            std::map<std::pair<int, int>, int> physOfEntity;  // <(dimensione, indice elemento), tipo elemento> ES: <(1,2),3>: 1 = curva, 2 = seconda curva, 3 = di tipo "wall"
            std::string line;
            while (std::getline(is, line)) { // leggo ogni riga fino alla fine del file
                if (line.compare(0, 1, "$") != 0) continue; // se la linea non e' l'inizio di una sezione vado avanti
                // ora popolo tutte le sezioni
                if (line.compare(0, 14, "$PhysicalNames") == 0) { // se la sezione e' PhysicalNames
                    const long n = readLong(is, "PhysicalNames");  // leggo quanti gruppi seguono
                    for (long i = 0; i < n; ++i) {
                        const int dim = static_cast<int>(readLong(is, "dim")); // popolo dimensione
                        const int tag = static_cast<int>(readLong(is, "tag")); // popolo tag
                        std::string rest;
                        std::getline(is, rest); // leggo tutto il resto della riga che mi dice che tipo e'
                        auto a = rest.find('"'), b = rest.rfind('"'); // la stringa sta virgolette
                        if (a != std::string::npos && b > a && dim == 1) g.names[rest.substr(a + 1, b - a - 1)] = tag; // estraggo il testo tra le virgolette solo delle curve e associo il tag
                    }
                    skipSection(is, "$PhysicalNames"); // metto lo stream all'inizio della prossima sezione
                } else if (line.compare(0, 9, "$Entities") == 0) { // popolo la sezione Entities
                    long np = readLong(is, "numPoints"), nc = readLong(is, "numCurves"),
                            ns = readLong(is, "numSurfaces"), nvv = readLong(is, "numVolumes"); // la prima riga indica quanti punti, curve, superfici e volumi ci sono
                    for (long i = 0; i < np; ++i) { // non siamo interessati ai punti, quindi li scorro per sapere dopo quanto si arriva alle curve
                        readLong(is, "tag"); // tag del punto
                        for (int k = 0; k < 3; ++k) readDouble(is, "coord"); // le 3 coordinate x,y,z
                        const long nphys = readLong(is, "numPhysical"); // a quanti physical group appartiene e quindi quanti numeri devoc saltare
                        for (long k = 0; k < nphys; ++k) readLong(is, "phys"); //
                    }
                    auto ents = [&](long cnt, int dim) { // lamba per curve superfici e volumi  che hanno lo stesso formato
                        for (long i = 0; i < cnt; ++i) {
                            const int tag = static_cast<int>(readLong(is, "tag")); // numero entita'
                            for (int k = 0; k < 6; ++k) readDouble(is, "bbox"); // rettangolo che contiene l'entita' (non ci serve)
                            const long nphys = readLong(is, "numPhysical"); // in quanti physical group sta l'entita'
                            for (long k = 0; k < nphys; ++k) {
                                const int p = static_cast<int>(readLong(is, "phys"));
                                if (k == 0) physOfEntity[{dim, tag}] = p; // leggo solo il primo gruppo perche' ogni lato di bordo puo' avere  un solo tag. Costruisco qui la coppa (dimensione, tag) e associo il tipo di curva p (es 1= "inlet")
                                else if (dim == 1)
                                    throw MeshError("Gmsh: la curva " + std::to_string(tag) +
                                                    " appartiene a piu' physical group; pacscfd ne supporta uno solo per lato");
                            }
                            const long nb = readLong(is, "numBounding");
                            for (long k = 0; k < nb; ++k) readLong(is, "bounding"); // entita' di contorno: la curva delimitata dai due vertici, la superficie dalle sue curve. non ci serve, la leggiamo e basta.
                        }
                    };
                    // chiamo la lambda per curve, superfici e volumi
                    ents(nc, 1);
                    ents(ns, 2);
                    ents(nvv, 3);
                    skipSection(is, "$Entities");
                } else if (line.compare(0, 6, "$Nodes") == 0) { // popolo la sezione Nodes
                    //  ogni notìdo appartiene a una sola entita', quella di dimensione piu' piccola
                    const long nblocks = readLong(is, "numEntityBlocks"); // quanti blocchi
                    readLong(is, "numNodes"); // quanti nodi  in totale
                    readLong(is, "minNodeTag"); // il nodo piu' piccolo
                    readLong(is, "maxNodeTag"); // il nodo piu' grande
                    for (long b = 0; b < nblocks; ++b) { // per i nodi non ci interessa sapere su che intetita' stanno, ci interessano solo le coordinate
                        readLong(is, "entityDim");
                        readLong(is, "entityTag");
                        const long parametric = readLong(is, "parametric"); // per ogni nodo il terzo numero dice se ci sono anche le coordinate parametriche, qui non gestite: restituisco errore
                        PACS_REQUIRE(parametric == 0, "Gmsh: nodi parametrici non supportati");
                        const long cnt = readLong(is, "numNodesInBlock"); // il quarto numero dice quanti nodi ci sono nel blocco
                        std::vector<long> tags(cnt); //nel formato 4.1 nel blocco ci sono prima tutti i numeri dei nodi e poi le loro coordinate. Metto i numeri in un vettore temporaneo
                        for (long i = 0; i < cnt; ++i) tags[i] = readLong(is, "node tag");
                        for (long i = 0; i < cnt; ++i) {
                            Point p;
                            p.x = readDouble(is, "x");
                            p.y = readDouble(is, "y");
                            readDouble(is, "z"); // anche nel caso 2D viene sempre riportata anche la z che viene messa a 0
                            g.nodeIndex[tags[i]] = static_cast<int>(g.nodes.size()); // uso tags creato sopra e associo il nostro indice (base 0 e senza buchi)
                            g.nodes.push_back(p);
                        }
                    }
                    skipSection(is, "$Nodes");
                } else if (line.compare(0, 9, "$Elements") == 0) { // popolo la sezione Elements
                    // la prima riga (4 numeri) dice quanti blocchi, il numero di elementi, l'indice più piccolo e quello più grande
                    // dalla seconda riga si cominciano ad elencare i  blocchi
                    // ogni riga di inizio blocco ha 4 numeri: la dimensione dell'elemento (es 1 curva), l'indice dell'elemento, il tipo dell'elemento (es 1 segmento, 2  triangolo), quanti elementi di quel tipo ci sono nel blocco
                    // dalla terza riga comincia l'elenco degli elementi relativo a quel blocco: il suo indice seguito dei nodi (es: 1 1 7: elemento 1, tra i nodi 1 e 7 oppure )
                    const long nblocks = readLong(is, "numEntityBlocks"); // anche qui serve solo il numero di blocchi
                    readLong(is, "numElements"); // numero elementi
                    readLong(is, "minElementTag"); // numero elemento min
                    readLong(is, "maxElementTag"); // numero elemento max
                    for (long b = 0; b < nblocks; ++b) { // scorro i blocchi
                        const int dim = static_cast<int>(readLong(is, "entityDim")); // dimensione (1 curva, 2 superficie)
                        const int etag = static_cast<int>(readLong(is, "entityTag")); // indice dell'elemento
                        const int type = static_cast<int>(readLong(is, "elementType")); // tipo elemento (1 segmento , 2 triangolo)
                        const long cnt = readLong(is, "numElementsInBlock"); // quanti elementi nel blocco
                        const int nn = (type == 1) ? 2 : (type == 2) ? 3 : (type == 15) ? 1 : -1; //quanti nodi sono associati al tipo di elemento: 1  = segmento -> 2 nodi, 2 = triangolo -> 3 nodi, 15 = punto -> 1 nodo
                        for (long i = 0; i < cnt; ++i) { // scorro gli elementi nel blocco
                            readLong(is, "element tag"); // indice elemento , non ci serve
                            if (nn < 0) {  // tipo non gestito (quadrangoli, ecc.)
                                throw MeshError("Gmsh: tipo di elemento " + std::to_string(type) +
                                                " non supportato (solo segmenti e triangoli lineari)");
                            }
                            std::array<int, 3> n{0, 0, 0}; // i 3 nodi del triangolo
                            for (int k = 0; k < nn; ++k) { // scorro i nodi del triangolo e li traduco nei nostri indici (base 0 e senza buchi)
                                const long nodeTag = readLong(is, "node"); //
                                auto it = g.nodeIndex.find(nodeTag);
                                if (it == g.nodeIndex.end()) throw MeshError("Gmsh: nodo inesistente " + std::to_string(nodeTag)); // se l'elemento non sta in $nodes il file e' incoerente
                                n[k] = it->second;
                            }
                            if (type == 2) {
                                g.tris.push_back(n); // il verso orario o antiorario non viene controllato qui, ci pensa il costruttore Mesh2D
                            } else if (type == 1) {
                                auto p = physOfEntity.find({dim, etag}); // cerco il physical group della curva su cui sta il blocco
                                const int tag = (p == physOfEntity.end()) ? etag : p->second; // se il tag esiste il tag e' il suo gruppo, se  non c'e' il tag e' il numero della curva stessa
                                g.segs.push_back({n[0], n[1], tag}); // aggiungo il segmento a segs nel formato (nodo, nodo, tag)
                            }
                        }
                    }
                    skipSection(is, "$Elements");
                }
            }
        }

        void readV22(std::istream& is, GmshData& g) { // leggo il formato 2.2 piu' vecchio ma ancora usato
            std::string line;
            while (std::getline(is, line)) { // scorro le righe fino alla fine del file
                if (line.compare(0, 1, "$") != 0) continue; // mi fermo solo se incontro una sezione
                if (line.compare(0, 14, "$PhysicalNames") == 0) { // verifico di essere nella sezione PhysicalNames
                    const long n = readLong(is, "PhysicalNames"); // leggo l'indice dell'elemento
                    for (long i = 0; i < n; ++i) {
                        const int dim = static_cast<int>(readLong(is, "dim")); // leggo la dimensione
                        const int tag = static_cast<int>(readLong(is, "tag")); // leggo il tag dell'elemento
                        std::string rest; // leggo la parte restante della riga
                        std::getline(is, rest);
                        auto a = rest.find('"'), b = rest.rfind('"'); // trovo l'iteratore delle virgolette
                        if (a != std::string::npos && b > a && dim == 1) g.names[rest.substr(a + 1, b - a - 1)] = tag; // associo il tag leggendo la substringa tra le virgolette
                    }
                    skipSection(is, "$PhysicalNames"); // vado alla prossima sezione
                } else if (line.compare(0, 6, "$Nodes") == 0) { // leggo la sezione Nodes
                    const long n = readLong(is, "numNodes"); // leggo il numero di nodi
                    for (long i = 0; i < n; ++i) { // scorro tutti i nodi
                        const long tag = readLong(is, "node tag"); // leggo il tag
                        Point p;
                        p.x = readDouble(is, "x");
                        p.y = readDouble(is, "y");
                        readDouble(is, "z"); // leggo anche la z ma non la utilizzo
                        g.nodeIndex[tag] = static_cast<int>(g.nodes.size()); // inserisco l'indice del nuovo nodo con l'indice che parte da 0 e non ha buchi
                        g.nodes.push_back(p); // inserisco il nodo
                    }
                    skipSection(is, "$Nodes"); // vado alla prossima sezione
                } else if (line.compare(0, 9, "$Elements") == 0) { // leggo la sezione Elements
                    const long n = readLong(is, "numElements"); // numero di elementi
                    for (long i = 0; i < n; ++i) { // scorro gli elementi
                        readLong(is, "element tag"); // leggo il tag dell'elemento ma non lo utilizzo
                        const int type = static_cast<int>(readLong(is, "type")); // tipo : curva, triangolo, punto
                        const int ntags = static_cast<int>(readLong(is, "numTags")); // indice
                        std::vector<long> tags(ntags); // creo il vettore degli indici
                        for (int k = 0; k < ntags; ++k) tags[k] = readLong(is, "tag"); // popolo tags
                        const int nn = (type == 1) ? 2 : (type == 2) ? 3 : (type == 15) ? 1 : -1; // a seconda del tipo di elemento assegno il numero di nodi (2 segmento, 3 triangolo, 1 punto)
                        if (nn < 0) throw MeshError("Gmsh: tipo di elemento " + std::to_string(type) + " non supportato"); // non supporto altri tipi di elementi
                        std::array<int, 3> nd{0, 0, 0}; // creo l'array dei 3 nodi (numero max per i triangoli)
                        for (int k = 0; k < nn; ++k) { // scorro i nodi
                            const long nodeTag = readLong(is, "node"); // leggo l'indice del nodo
                            auto it = g.nodeIndex.find(nodeTag); // cerco l'indice nella lista nodeIndex
                            if (it == g.nodeIndex.end()) throw MeshError("Gmsh: nodo inesistente " + std::to_string(nodeTag)); // se non lo trovo c'e' una inconsistenza nel file
                            nd[k] = it->second; // popolo le coordinate
                        }
                        if (type == 2) g.tris.push_back(nd); // aggiungo il triangolo alla lista
                        else if (type == 1) g.segs.push_back({nd[0], nd[1], ntags > 0 ? static_cast<int>(tags[0]) : 0}); // segmento (nodo, nodo, tag): il tag e' tags[0], il primo della lista dei tag, cioe' il physical group; 0 se l'elemento non ha tag
                    }
                    skipSection(is, "$Elements");
                }
            }
        }

    }  // namespace

    std::shared_ptr<const Mesh2D> Mesh2D::fromGmsh(const std::string& path) {
        std::ifstream in(path); // apro il file al percorso path
        if (!in) throw IOError("impossibile aprire il file mesh '" + path + "'"); // apertura file fallita
        std::string line;
        double version = 0;
        int fileType = 0;
        while (std::getline(in, line)) { // leggo il file finche' non trovo la linea che inizia con "$MeshFormat"
            if (line.compare(0, 11, "$MeshFormat") == 0) {
                in >> version >> fileType; // scrivo versione (4.1 o 2.2) e tipo (0 ASCII, 1 binario)
                break;
            }
        }
        if (version == 0) throw IOError("'" + path + "' non sembra un file Gmsh (manca $MeshFormat)");
        if (fileType != 0) throw IOError("sono supportati solo file Gmsh ASCII (salvali in formato ASCII)");
        skipSection(in, "$MeshFormat");
        GmshData g;
        if (version == 4.1) readV41(in, g);
        else if (version == 2.2) readV22(in, g);
        else throw IOError("formato Gmsh " + std::to_string(version) + " non supportato (solo 4.1 e 2.2, ASCII)");
        // rinumera i nodi tenendo solo i vertici dei triangoli: un file Gmsh puo' contenere
        // nodi esterni al dominio (es. il centro usato per definire un arco), che darebbero
        // incognite senza equazioni
        std::vector<int> used(g.nodes.size(), -1); // un elemento per ogni nodo letto: se pari a -1 il nodo non è usato
        for (const auto& t : g.tris) // scorro i triangoli
            for (int v : t) used[v] = 0; // tutti i nodi nei triangoli sono usati --> aggiorno used
        std::vector<Point> V; // vettore dei soli nodi utilizzati
        for (std::size_t i = 0; i < g.nodes.size(); ++i) // scorro tutti i nodi
            if (used[i] == 0) { // se il nodo è stato utilizzato associo l'indice aggiornando used e lo aggiungo al vettore dei nodi V
                used[i] = static_cast<int>(V.size());
                V.push_back(g.nodes[i]);
            }
        for (auto& t : g.tris) // scorro i triangoli
            for (int& v : t) v = used[v]; // ogni vertice di ogni triangolo passa dal vecchio al nuovo indice memorizzato in used (tutti i vertici dei triangoli sono stati segnato come used)
        std::vector<std::array<int, 3>> S; // utilizzo un vettore di appoggio perchè alcuni elementi in g.segs vengono eliminati se non usati
        for (const auto& s : g.segs) { // scorro tutti i segmenti
            if (used[s[0]] < 0 || used[s[1]] < 0) continue; // se un nodo non è stato usato salto
            S.push_back({used[s[0]], used[s[1]], s[2]}); // inserisco il segmento se usato
        }
        if (g.tris.empty()) throw MeshError("'" + path + "': nessun triangolo (mesh 2D con elementi triangolari lineari)"); // caso in cui non c'è nemmeno un triangolo
        return std::make_shared<const Mesh2D>(std::move(V), std::move(g.tris), S,
                                              std::move(g.names)); // il costruttore orienta i triangoli, numera i lati, controlla la conformità e assegna i tag ai lati di bordo
    }

}  // namespace pacscfd
