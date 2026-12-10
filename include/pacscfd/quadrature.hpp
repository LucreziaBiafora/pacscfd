// quadrature.hpp - formule di quadratura su triangolo e su segmento
// (interfaccia astratta senza stato, clone(),
// wrapper copiabile ClonePtr, factory per identificatore, classi concrete che
// riempiono solo nodi e pesi)
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "factory.hpp"

namespace pacscfd {

// Wrapper con proprieta' unica e deep copy tramite clone()
template <class T>
class ClonePtr {
 public:
  ClonePtr() = default;
  explicit ClonePtr(std::unique_ptr<T> p) : p_(std::move(p)) {}
  ClonePtr(const ClonePtr& o) : p_(o.p_ ? o.p_->clone() : nullptr) {}
  ClonePtr(ClonePtr&&) noexcept = default;
  ClonePtr& operator=(const ClonePtr& o) {
    if (this != &o) p_ = o.p_ ? o.p_->clone() : nullptr;
    return *this;
  }
  ClonePtr& operator=(ClonePtr&&) noexcept = default;
  const T* operator->() const { return p_.get(); }
  const T& operator*() const { return *p_; }
  explicit operator bool() const { return static_cast<bool>(p_); }

 private:
  std::unique_ptr<T> p_;
};

// ---------------------------------------------------------------------------
// Triangolo di riferimento: punti in coordinate baricentriche (l0,l1,l2),
// pesi con somma 1 (da moltiplicare per l'area dell'elemento).
// ---------------------------------------------------------------------------
class TriangleRule {
 public:
  virtual ~TriangleRule() = default;
  virtual int size() const = 0;
  virtual int degree() const = 0;  // grado massimo di esattezza
  virtual const std::array<double, 3>& point(int q) const = 0;
  virtual double weight(int q) const = 0;
  virtual std::unique_ptr<TriangleRule> clone() const = 0;
};

// Classe base per le formule "tabulate": le derivate riempiono solo la tabella
class TabulatedTriangleRule : public TriangleRule {
 public:
  int size() const override { return static_cast<int>(w_.size()); }
  int degree() const override { return degree_; }
  const std::array<double, 3>& point(int q) const override { return pts_[q]; }
  double weight(int q) const override { return w_[q]; }

 protected:
  TabulatedTriangleRule(int degree) : degree_(degree) {}
  // aggiunge un orbita simmetrica con parametro a: (a,a,1-2a) e permutazioni
  void addOrbit3(double a, double w);
  void addCentroid(double w);
  void addOrbit6(double a, double b, double w);  // (a,b,1-a-b) e permutazioni
  int degree_;
  std::vector<std::array<double, 3>> pts_;
  std::vector<double> w_;
};

template <class Derived>
class CloneableTriangleRule : public TabulatedTriangleRule {
 public:
  std::unique_ptr<TriangleRule> clone() const override {
    return std::make_unique<Derived>(static_cast<const Derived&>(*this));
  }

 protected:
  using TabulatedTriangleRule::TabulatedTriangleRule;
};

struct TriCentroid : CloneableTriangleRule<TriCentroid> {  // grado 1
  TriCentroid();
};
struct TriDegree2 : CloneableTriangleRule<TriDegree2> {  // 3 punti, grado 2
  TriDegree2();
};
struct TriDegree4 : CloneableTriangleRule<TriDegree4> {  // 6 punti, grado 4
  TriDegree4();
};
struct TriDegree5 : CloneableTriangleRule<TriDegree5> {  // 7 punti, grado 5
  TriDegree5();
};

// ---------------------------------------------------------------------------
// Segmento [0,1] (per gli integrali di bordo): Gauss-Legendre
// ---------------------------------------------------------------------------
class SegmentRule {
 public:
  virtual ~SegmentRule() = default;
  virtual int size() const = 0;
  virtual int degree() const = 0;
  virtual double point(int q) const = 0;   // in [0,1]
  virtual double weight(int q) const = 0;  // somma 1
  virtual std::unique_ptr<SegmentRule> clone() const = 0;
};

class GaussLegendre : public SegmentRule {
 public:
  explicit GaussLegendre(int npoints);  // 1..5
  int size() const override { return static_cast<int>(x_.size()); }
  int degree() const override { return 2 * size() - 1; }
  double point(int q) const override { return x_[q]; }
  double weight(int q) const override { return w_[q]; }
  std::unique_ptr<SegmentRule> clone() const override {
    return std::make_unique<GaussLegendre>(*this);
  }

 private:
  std::vector<double> x_, w_;
};

// Factory per identificatore: "centroid", "deg2", "deg4", "deg5"
using TriangleRuleFactory = Factory<TriangleRule, std::string>;
void registerBuiltin(TriangleRuleFactory&);

// Sceglie la formula piu' economica con grado di esattezza >= degree
std::unique_ptr<TriangleRule> triangleRuleForDegree(int degree);

}  // namespace pacscfd
