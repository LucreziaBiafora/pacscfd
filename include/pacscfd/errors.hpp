// errors.hpp - errori tra la soluzione discreta e una soluzione esatta nota del problema ellittico
// (norma L2 e seminorma H1), calcolati triangolo per triangolo con la quadratura.
// Servono per i test di convergenza con una soluzione manufatta.
#pragma once

#include <functional>

#include "algebra.hpp"
#include "assembler.hpp"
#include "fespace.hpp"

namespace pacscfd {

    // gradiente esatto: (x, y) -> (du/dx, du/dy)
    // Grad alias per std::array<double,2> di element.hpp
    using GradientFunction = std::function<Grad(double x, double y)>;

    // || u - u_h ||_L2 = ( int (u - u_h)^2 )^(1/2)
    // uh: i valori nei dof (il vettore soluzione del sistema)
    double errorL2(const FESpace& V, const Vec& uh, const ScalarFunction& u, int quadDegree = 5);

    // | u - u_h |_H1 = ( int |grad u - grad u_h|^2 )^(1/2)   (errore sul gradiente = velocita')
    double errorH1(const FESpace& V, const Vec& uh, const GradientFunction& gradU, int quadDegree = 5);

}  // namespace pacscfd
