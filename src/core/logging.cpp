#include "gemina/core/logging.hpp"

#include <petscsys.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {
LogLevel g_level = LogLevel::Info;
}

LogLevel parse_log_level(const std::string& name)
{
    if (name == "debug") return LogLevel::Debug;
    if (name == "info") return LogLevel::Info;
    if (name == "warning") return LogLevel::Warning;
    if (name == "error") return LogLevel::Error;
    if (name == "quiet") return LogLevel::Quiet;
    throw ConfigError("output.log_level", "unknown level '" + name + "' (known: debug, info, warning, error, quiet)");
}

void set_log_level(LogLevel level) { g_level = level; }

LogLevel log_level() { return g_level; }

void log(MPI_Comm comm, LogLevel level, const std::string& message)
{
    if (level < g_level || level == LogLevel::Quiet) return;
    const char* prefix = level == LogLevel::Warning ? "warning: " : level == LogLevel::Error ? "error: " : "";
    PetscPrintf(comm, "%s%s\n", prefix, message.c_str());
}

} // namespace gemina
