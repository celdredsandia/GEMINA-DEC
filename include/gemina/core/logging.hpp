/**
 * @file logging.hpp
 * @brief Rank-0 logging with levels.
 */
#pragma once

#include <string>

#include <mpi.h>

namespace gemina {

/// @brief Log levels, from most to least verbose.
enum class LogLevel { Debug, Info, Warning, Error, Quiet };

/// @brief Parse "debug", "info", "warning", "error" or "quiet". @throws ConfigError otherwise.
LogLevel parse_log_level(const std::string& name);

/// @brief Set the process-wide log level (default Info).
void set_log_level(LogLevel level);

/// @brief The current log level.
LogLevel log_level();

/// @brief Print @p message on rank 0 of @p comm if @p level is at or above the current level.
void log(MPI_Comm comm, LogLevel level, const std::string& message);

} // namespace gemina
