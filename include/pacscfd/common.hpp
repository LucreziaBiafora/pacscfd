// common.hpp - tipi base, eccezioni, controlli
#pragma once

#include <cfenv>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <string>

namespace pacscfd {

// ---------------------------------------------------------------------------
// Eccezioni: derivano da std::exception tramite std::runtime_error,
// cosi' un solo `catch (const std::exception&)` le prende tutte, e pybind11 le
// traduce automaticamente in eccezioni Python (RuntimeError / ValueError ...).
// ---------------------------------------------------------------------------
    struct Error : std::runtime_error { // eredito da runtime_error
        using std::runtime_error::runtime_error; // Eredito i costruttori dalla classe madre
    };
    struct InvalidInput : Error {  // violazione di una precondizione dell'utente
        using Error::Error;
    };
    struct MeshError : Error {
        using Error::Error;
    };
    struct IOError : Error {
        using Error::Error;
    };
    struct ConvergenceError : Error {  // metodo iterativo che non converge
        using Error::Error;
    };

    namespace detail {
        inline std::string where(const char* file, int line) {
            std::ostringstream os;
            os << " [" << file << ':' << line << ']';
            return os.str();
        }
    }  // namespace detail

}  // namespace pacscfd

// Precondizioni sui dati dell'utente: SEMPRE attive, lanciano un'eccezione.
// (Non e' un assert: un errore dell'utente non e' un bug del codice)
#define PACS_REQUIRE(cond, msg)                                              \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::ostringstream pacs_os_;                                           \
      pacs_os_ << msg;                                                       \
      throw ::pacscfd::InvalidInput(pacs_os_.str() +                         \
                                    ::pacscfd::detail::where(__FILE__, __LINE__)); \
    }                                                                        \
  } while (0)

// Invarianti interne: sono bug del codice, quindi assert (spenti con -DNDEBUG).
#include <cassert>
#define PACS_ASSERT(cond) assert(cond) // stampa un messaggio con il file, la riga e la condizione violata. Infine termina il programma

namespace pacscfd {

// ---------------------------------------------------------------------------
// Floating point environment.
// ---------------------------------------------------------------------------
    inline void clear_fpe() { std::feclearexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW); }
    inline bool fpe_raised() {
        return std::fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW) != 0;
    }

}  // namespace pacscfd
