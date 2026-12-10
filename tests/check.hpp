// check.hpp - mini framework di test (nessuna dipendenza esterna)
#pragma once

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>

namespace check {
inline int& failures() {
  static int f = 0;
  return f;
}
inline int& checks() {
  static int c = 0;
  return c;
}
}  // namespace check

#define CHECK(cond)                                                                   \
  do {                                                                                \
    ++check::checks();                                                                \
    if (!(cond)) {                                                                    \
      ++check::failures();                                                            \
      std::cerr << "  FALLITO " << __FILE__ << ':' << __LINE__ << "  " #cond << '\n'; \
    }                                                                                 \
  } while (0)

#define CHECK_NEAR(a, b, tol)                                                          \
  do {                                                                                 \
    ++check::checks();                                                                 \
    const double a_ = (a), b_ = (b), t_ = (tol);                                       \
    if (!(std::abs(a_ - b_) <= t_)) {                                                  \
      ++check::failures();                                                             \
      std::cerr << "  FALLITO " << __FILE__ << ':' << __LINE__ << "  " #a " = " << a_  \
                << " ,  " #b " = " << b_ << " ,  tol = " << t_ << '\n';                \
    }                                                                                  \
  } while (0)

#define CHECK_THROWS(expr, ExcType)                                                    \
  do {                                                                                 \
    ++check::checks();                                                                 \
    bool ok_ = false;                                                                  \
    try {                                                                              \
      expr;                                                                            \
    } catch (const ExcType&) {                                                         \
      ok_ = true;                                                                      \
    } catch (...) {                                                                    \
    }                                                                                  \
    if (!ok_) {                                                                        \
      ++check::failures();                                                             \
      std::cerr << "  FALLITO " << __FILE__ << ':' << __LINE__ << "  atteso " #ExcType \
                << " da: " #expr << '\n';                                              \
    }                                                                                  \
  } while (0)

#define RUN(test)                                                      \
  do {                                                                 \
    const int before_ = check::failures();                             \
    try {                                                              \
      test();                                                          \
    } catch (const std::exception& e_) {                               \
      ++check::failures();                                             \
      std::cerr << "  ECCEZIONE in " #test ": " << e_.what() << '\n';  \
    }                                                                  \
    std::cout << (check::failures() == before_ ? "[ok]   " : "[FAIL] ") << #test << std::endl; \
  } while (0)

#define TEST_MAIN_END()                                                                   \
  std::cout << check::checks() << " controlli, " << check::failures() << " falliti\n"; \
  return check::failures() == 0 ? 0 : 1;
