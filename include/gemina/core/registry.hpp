/**
 * @file registry.hpp
 * @brief Name-to-factory registries that replace DIMSWE's if/elif model assembly.
 */
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "gemina/core/errors.hpp"

namespace gemina {

/**
 * @brief A registry of factories for one component kind, keyed by the YAML `type` string.
 *
 * Registration is explicit (register_builtin_components()), not through static
 * initializers, so that nothing is dropped when GEMINA-DEC is linked as a
 * static library.
 *
 * @tparam Base The component interface.
 * @tparam Args Arguments every factory of this kind receives.
 */
template <class Base, class... Args>
class Registry {
public:
    /// @brief A factory: builds a component from its arguments.
    using Factory = std::function<std::unique_ptr<Base>(Args...)>;

    /// @brief One registered component: its factory and a one-line description.
    struct Entry {
        Factory factory;         ///< Builds the component.
        std::string description; ///< Shown by `gemina-run --list-components`.
    };

    /// @brief The process-wide registry of this kind.
    static Registry& instance()
    {
        static Registry registry;
        return registry;
    }

    /// @brief Register @p factory under @p name, replacing any previous entry.
    void add(const std::string& name, Factory factory, std::string description)
    {
        entries_[name] = Entry{std::move(factory), std::move(description)};
    }

    /// @brief True if @p name is registered.
    [[nodiscard]] bool contains(const std::string& name) const { return entries_.count(name) != 0; }

    /**
     * @brief Build the component registered as @p name.
     * @param name Registered name (the value of the `type` key).
     * @param path Dotted config path of the `type` key, for the error message.
     * @param args Arguments forwarded to the factory.
     * @throws ConfigError if @p name is unknown; the message lists the known names.
     */
    [[nodiscard]] std::unique_ptr<Base> create(const std::string& name, const std::string& path, Args... args) const
    {
        auto it = entries_.find(name);
        if (it == entries_.end()) {
            std::string known;
            for (const auto& [k, e] : entries_) known += (known.empty() ? "" : ", ") + k;
            throw ConfigError(path, "unknown type '" + name + "' (known: " + known + ")");
        }
        return it->second.factory(std::forward<Args>(args)...);
    }

    /// @brief All registered names with their descriptions, sorted by name.
    [[nodiscard]] const std::map<std::string, Entry>& entries() const noexcept { return entries_; }

private:
    std::map<std::string, Entry> entries_;
};

} // namespace gemina
