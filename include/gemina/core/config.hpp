/**
 * @file config.hpp
 * @brief Typed, path-aware access to a YAML configuration.
 */
#pragma once

#include <initializer_list>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <yaml-cpp/yaml.h>

#include "gemina/core/errors.hpp"

namespace gemina {

/**
 * @brief A node of the run configuration, with its dotted path for error messages.
 *
 * Components receive only their own block (for example the `mesh` section or
 * one entry of `model.poisson_brackets`), never the whole file. Every getter
 * throws ConfigError naming the full path when a key is missing or a value has
 * the wrong type, and expect_keys() rejects keys a component does not know, so
 * a typo fails at startup instead of being ignored.
 *
 * Config copies share the underlying YAML tree.
 */
class Config {
public:
    /// @brief An empty (null) node at the root.
    Config();
    /// @brief Wrap @p node, reachable at dotted @p path.
    Config(YAML::Node node, std::string path);

    /// @brief Parse the file at @p path.
    /// @throws ConfigError if the file cannot be read or is not valid YAML.
    [[nodiscard]] static Config load_file(const std::string& path);
    /// @brief Parse YAML text.
    /// @throws ConfigError if @p text is not valid YAML.
    [[nodiscard]] static Config load_string(const std::string& text);

    /// @brief Dotted path of this node ("" for the root).
    [[nodiscard]] const std::string& path() const noexcept { return path_; }
    /// @brief The wrapped YAML node.
    [[nodiscard]] const YAML::Node& node() const noexcept { return node_; }

    /// @brief True if this node is a map that has @p key.
    [[nodiscard]] bool has(const std::string& key) const;
    /// @brief True if this node is null or undefined.
    [[nodiscard]] bool is_null() const;
    /// @brief True if this node is a sequence.
    [[nodiscard]] bool is_sequence() const;
    /// @brief True if this node is a map.
    [[nodiscard]] bool is_map() const;
    /// @brief Number of entries of a sequence or map.
    [[nodiscard]] std::size_t size() const;

    /// @brief The child @p key of a map. @throws ConfigError if it is missing.
    [[nodiscard]] Config child(const std::string& key) const;
    /// @brief The child @p key, or a null node at that path if it is missing.
    [[nodiscard]] Config child_or_empty(const std::string& key) const;
    /// @brief Entry @p i of a sequence. @throws ConfigError if this is not a sequence or @p i is out of range.
    [[nodiscard]] Config at(std::size_t i) const;
    /// @brief The keys of a map, in file order. @throws ConfigError if this is not a map.
    [[nodiscard]] std::vector<std::string> keys() const;

    /// @brief This node converted to @p T. @throws ConfigError on a type mismatch.
    template <class T>
    [[nodiscard]] T as() const
    {
        try {
            return node_.as<T>();
        } catch (const YAML::Exception&) {
            throw ConfigError(path_, "cannot read the value '" + scalar_text() + "' as " + type_name<T>());
        }
    }

    /// @brief The value of @p key as @p T. @throws ConfigError if missing or of the wrong type.
    template <class T>
    [[nodiscard]] T get(const std::string& key) const
    {
        return child(key).as<T>();
    }

    /**
     * @brief The value of @p key as @p T, or @p fallback if the key is missing or null.
     *
     * A fallback that is used is recorded with note_default(), so the run's
     * metadata lists every default the run relied on.
     */
    template <class T>
    [[nodiscard]] T get(const std::string& key, const T& fallback) const
    {
        if (!has(key) || child(key).is_null()) {
            note_default(key, fallback);
            return fallback;
        }
        return child(key).as<T>();
    }

    /**
     * @brief Record that @p key (relative to this node) was not given and @p value was used.
     *
     * get() with a fallback calls this; components that pick a default some other way
     * call it themselves. The record is process-wide (see defaults_used()).
     */
    template <class T>
    void note_default(const std::string& key, const T& value) const
    {
        record_default(child_path(key), YAML::Node(value));
    }

    /// @brief Every default recorded by note_default() in this process: (dotted path, value), first use first.
    [[nodiscard]] static std::vector<std::pair<std::string, YAML::Node>> defaults_used();
    /// @brief Forget the recorded defaults (for tests and for a driver that builds several runs).
    static void clear_defaults_used();

    /// @brief The value of @p key, if present and not null.
    template <class T>
    [[nodiscard]] std::optional<T> get_optional(const std::string& key) const
    {
        if (!has(key) || child(key).is_null()) return std::nullopt;
        return child(key).as<T>();
    }

    /**
     * @brief Throw ConfigError if this map has a key not in @p allowed.
     *
     * A null node passes (nothing was given). The message lists the allowed keys.
     */
    void expect_keys(std::initializer_list<std::string> allowed) const;
    /// @brief As expect_keys(), with the allowed keys in a vector.
    void expect_keys(const std::vector<std::string>& allowed) const;

    /**
     * @brief Set the value at dotted @p dotted_key (relative to this node) from YAML text @p value.
     *
     * Intermediate maps are created as needed. Used for `gemina-run --set a.b=c`.
     */
    void set(const std::string& dotted_key, const std::string& value);

    /// @brief This node as YAML text.
    [[nodiscard]] std::string dump() const;

    /// @brief A deep copy that no longer shares the YAML tree.
    [[nodiscard]] Config clone() const;

private:
    template <class T>
    static std::string type_name();
    [[nodiscard]] std::string scalar_text() const;
    [[nodiscard]] std::string child_path(const std::string& key) const;
    static void record_default(const std::string& path, const YAML::Node& value);

    YAML::Node node_;
    std::string path_;
};

template <class T>
std::string Config::type_name()
{
    if constexpr (std::is_same_v<T, bool>) return "a boolean";
    else if constexpr (std::is_integral_v<T>) return "an integer";
    else if constexpr (std::is_floating_point_v<T>) return "a number";
    else if constexpr (std::is_same_v<T, std::string>) return "a string";
    else return "the expected type";
}

} // namespace gemina
