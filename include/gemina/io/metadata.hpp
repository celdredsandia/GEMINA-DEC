/**
 * @file metadata.hpp
 * @brief Provenance written next to every run.
 */
#pragma once

#include <string>

#include <mpi.h>

#include "gemina/core/config.hpp"

namespace gemina {

/// @brief What run-metadata.yaml records.
struct RunMetadata {
    std::string config_path;   ///< The file gemina-run was given.
    std::string started_at;    ///< UTC, ISO 8601.
    std::string finished_at;   ///< UTC, ISO 8601.
    double wall_seconds = 0;   ///< Wall time of the time loop.
    long steps = 0;            ///< Steps taken.
    double final_time = 0;     ///< Model time at the end.
    std::string status;        ///< "completed", "failed: ..." or "validated".
};

/// @brief The current UTC time as ISO 8601.
[[nodiscard]] std::string utc_now();

/**
 * @brief Write `run.yaml` (the resolved configuration) and `run-metadata.yaml` into @p directory on rank 0.
 *
 * The metadata records the GEMINA-DEC version and git hash, the DecLib++
 * version, the host, the number of MPI ranks, the fields of @p meta, and under
 * `defaults` every option the configuration left out with the value used
 * (Config::defaults_used(), dotted paths such as `model.poisson_brackets[0].transport.velocity_order`).
 */
void write_run_files(MPI_Comm comm, const std::string& directory, const Config& resolved, const RunMetadata& meta);

} // namespace gemina
