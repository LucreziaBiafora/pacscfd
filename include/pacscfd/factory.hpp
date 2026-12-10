// factory.hpp - object factory generica come Singleton
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "common.hpp"

namespace pacscfd {

    template <class AbstractProduct, class Identifier = std::string, class... BuildArgs>
    class Factory {
    public:
        using Builder = std::function<std::unique_ptr<AbstractProduct>(BuildArgs...)>;

        Factory(const Factory&) = delete;
        Factory& operator=(const Factory&) = delete;

        // Il registro e' creato la prima volta che serve (Meyers). Le funzioni
        // `registerBuiltin` sono chiamate una sola volta da qui: cosi' i prodotti
        // predefiniti sono sempre registrati.
        static Factory& instance() {
            static Factory f;
            // Ogni famiglia di prodotti fornisce l'overload  void registerBuiltin(Factory<...>&)
            // (dichiarato nel suo header, definito in un .cpp della libreria).
            static const bool once = (registerBuiltin(f), true);
            (void)once;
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
            return it->second(args...);
        }

        std::vector<Identifier> ids() const {
            std::vector<Identifier> v;
            for (const auto& kv : storage_) v.push_back(kv.first);
            return v;
        }

    private:
        Factory() = default;
        std::map<Identifier, Builder> storage_;
    };

}  // namespace pacscfd
