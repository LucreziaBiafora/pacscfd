// mesh.hpp - mesh triangolare 2D con tag di bordo, generatori e lettore Gmsh
#pragma once

#include <array>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "common.hpp"

namespace pacscfd {

    struct Point {
        double x = 0.0, y = 0.0;
    };

    struct BoundaryEdge { // segmento sul bordo del dominio
        int v0, v1;   // indici dei due vertici estremi
        int tag;      // identificatore del bordo
        int tri;      // indice del triangolo che contiene il lato
        int localEdge;  // indice locale del lato nel triangolo (opposto al vertice localEdge)
        int edge;     // indice globale del lato
    };

    class Mesh2D {
    public:
        // Convenzione dei tag di rectangle()/unitSquare():
        //   1: x = x0 (sinistra)   2: x = x1 (destra)   3: y = y0 (sotto)   4: y = y1 (sopra)

        // static perche' posso chiamarla senza un oggetto perche' e' lei che crea l'oggetto
        static std::shared_ptr<const Mesh2D> rectangle(int nx, int ny, double x0 = 0, double x1 = 1,
                                                       double y0 = 0, double y1 = 1,
                                                       bool crossed = false);  // se true divido in 4 triangoli la cella altrimenti in 2
        static std::shared_ptr<const Mesh2D> unitSquare(int n) { return rectangle(n, n); } // tutti gli altri argomenti assumono i valori predefiniti
        // I tag di bordo sono i physical group
        // delle linee. Se il file non ha physical group si usa il tag dell'entita' geometrica.
        static std::shared_ptr<const Mesh2D> fromGmsh(const std::string& path); // prende il percorso del file

        // Costruzione generica. Orienta i triangoli,
        // costruisce i lati e controlla la consistenza.
        Mesh2D(std::vector<Point> vertices, std::vector<std::array<int, 3>> triangles,
               const std::vector<std::array<int, 3>>& boundarySegments /* v0, v1, tag */,
               std::map<std::string, int> tagNames = {});

        int numVertices() const { return static_cast<int>(vertices_.size()); } // conta il numero di vertici
        int numTriangles() const { return static_cast<int>(tris_.size()); } // conta il numero di triangoli
        int numEdges() const { return static_cast<int>(edgeVerts_.size()); } // conta tutti i lati interni e di bordo 1 volta sola
        const Point& vertex(int i) const { return vertices_[i]; } // restituisce il vertice i
        const std::vector<Point>& vertices() const { return vertices_; } // ritorna tutta la lista di vertici
        const std::array<int, 3>& triangle(int t) const { return tris_[t]; } // restituisce il triangolo t
        const std::vector<std::array<int, 3>>& triangles() const { return tris_; }// restituisce tutta la lista dei triangoli
        // lato k del triangolo t: opposto al vertice locale k, estremi (k+1)%3, (k+2)%3
        int triangleEdge(int t, int k) const { return triEdges_[t][k]; } // restituisce l'indice globale del lato k nel triangolo t
        const std::pair<int, int>& edgeVertices(int e) const { return edgeVerts_[e]; } // restituisce i due estremi del lato e
        const std::vector<BoundaryEdge>& boundaryEdges() const { return bedges_; } // restituisce la lista di tutti i lati di bordo
        const std::map<std::string, int>& tagNames() const { return tagNames_; } // restituisce la mappa nome e tag
        int tag(const std::string& name) const; // restituisce il tag a partire dal nome
        std::vector<int> boundaryTags() const;  // restituisce tutti i tag presenti sul bordo
        double area() const; // area totale del dominio
        double minEdgeLength() const; // lato più corto
        double maxEdgeLength() const; // h: il lato più lungo usato nelle stime dell'errore
        double triangleArea(int t) const; // area del triangolo t (positiva)

    private:
        std::vector<Point> vertices_; // le coordinate dei vertici
        std::vector<std::array<int, 3>> tris_; // per ogni triangolo, i tre vertici
        std::vector<std::array<int, 3>> triEdges_; // per ogni triangolo i tre lati (indici globali)
        std::vector<std::pair<int, int>> edgeVerts_; // per ogni lato globale, i due vertici estremi
        std::vector<BoundaryEdge> bedges_; // i lati di bordo
        std::map<std::string, int> tagNames_; // i nomi dei tag
    };

}  // namespace pacscfd
