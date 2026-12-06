/**
 * @file errors.hpp
 * @brief Exceptions thrown by GEMINA-DEC.
 */
#pragma once

#include <stdexcept>
#include <string>

namespace gemina {

/// @brief Base class of every GEMINA-DEC error.
class Error : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

/**
 * @brief A configuration problem: a missing or unknown key, a bad value, or an
 *        incompatible combination of components.
 *
 * The message starts with the dotted path of the offending entry, for example
 * `timestepping.dt: must be positive`.
 */
class ConfigError : public Error {
public:
    /// @brief Error at @p path with explanation @p what.
    ConfigError(const std::string& path, const std::string& what)
        : Error(path.empty() ? what : path + ": " + what), path_(path)
    {
    }
    /// @brief Dotted path of the offending entry (empty for the whole file).
    [[nodiscard]] const std::string& path() const noexcept { return path_; }

private:
    std::string path_;
};

} // namespace gemina
