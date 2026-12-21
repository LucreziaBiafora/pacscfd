// factory.hpp - object factory generica come Singleton
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "common.hpp"

namespace pacscfd {

    // Template class:
    // AbstractProduct: la classe base della famiglia, il tipo di oggetti che la fabbrica produce
    // Identifier: il tipo dei nomi utilizzati come chiavi (string di default)
    template <class AbstractProduct, class Identifier = std::string, class... BuildArgs>
    class Factory {
    public:
        using Builder = std::function<std::unique_ptr<AbstractProduct>(BuildArgs...)>;

        //Singleton: deve esistere un solo registro per famiglia-->
        // --> vietati il costruttore copia e l'assegnamento
        Factory(const Factory&) = delete;
        Factory& operator=(const Factory&) = delete;

        // Il registro e' creato la prima volta che serve (Meyers). Le funzioni
        // `registerBuiltin` sono chiamate una sola volta da qui: cosi' i prodotti
        // predefiniti sono sempre registrati.
        static Factory& instance() {
            static Factory f; // Con static la factory viene creata UNA SOLA VOLTA quando si passa da qui
            // Ogni famiglia di prodotti fornisce l'overload  void registerBuiltin(Factory<...>&)
            // (dichiarato nel suo header, definito in un .cpp della libreria).
            static const bool once = (registerBuiltin(f), true); // eseguo registerBuiltin una volta sola
            (void)once; // evito l'avviso "unused variable"
            return f;
        }

        void add(const Identifier& id, Builder b) { storage_[id] = std::move(b); }
        bool has(const Identifier& id) const { return storage_.count(id) > 0; }

        std::unique_ptr<AbstractProduct> create(const Identifier& id, BuildArgs... args) const {
            auto it = storage_.find(id);
            if (it == storage_.end()) {
                std::ostringstream os;
                os << "identificatore sconosciuto '" << id << "'. Disponibili:";
                for (const auto& kv : storage_) os << " '" << kv.first << "'";
                throw InvalidInput(os.str());
            }
            return it->second(args...); // restituisco la funzione costruttrice
        }

        std::vector<Identifier> ids() const {
            std::vector<Identifier> v;
            for (const auto& kv : storage_) v.push_back(kv.first);
            return v;
        }

    private:
        Factory() = default;
        std::map<Identifier, Builder> storage_; // le chiavi sono uniche
    };

}  // namespace pacscfd
