/**
 * @file statistics.hpp
 * @brief Per-step diagnostics and their CSV writer.
 */
#pragma once

#include <fstream>
#include <string>
#include <utility>
#include <vector>

#include <mpi.h>

#include "gemina/core/types.hpp"

namespace gemina {

/// @brief One row of statistics: ordered (name, value) pairs.
class StatsRow {
public:
    /// @brief Append @p value under @p name.
    void add(const std::string& name, double value) { entries_.emplace_back(name, value); }
    /// @brief The entries in order.
    [[nodiscard]] const std::vector<std::pair<std::string, double>>& entries() const noexcept { return entries_; }
    /// @brief The value named @p name. @throws Error if absent.
    [[nodiscard]] double get(const std::string& name) const;
    /// @brief True if an entry is named @p name.
    [[nodiscard]] bool contains(const std::string& name) const;

private:
    std::vector<std::pair<std::string, double>> entries_;
};

/**
 * @brief Writes statistics rows to a CSV file on rank 0.
 *
 * The header is taken from the first row; later rows must have the same
 * names in the same order. Values are written with 17 significant digits so
 * that round-off level conservation can be checked from the file.
 */
class StatisticsWriter {
public:
    /// @brief Open @p path for writing (rank 0 only). An empty path writes nothing.
    StatisticsWriter(MPI_Comm comm, const std::string& path);
    /// @brief Write @p row. @throws Error if its names differ from the header.
    void write(const StatsRow& row);
    /// @brief Flush the file.
    void flush();

private:
    MPI_Comm comm_;
    int rank_ = 0;
    std::ofstream out_;
    std::vector<std::string> header_;
};

} // namespace gemina
