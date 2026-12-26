/**
 * @file statistics.hpp
 * @brief Per-step diagnostics and their HDF5 writer.
 */
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <mpi.h>

#include "gemina/core/scales.hpp"
#include "gemina/core/types.hpp"

namespace gemina {

/// @brief One row of statistics: ordered (name, value) pairs, each with its unit.
class StatsRow {
public:
    /// @brief Append @p value under @p name. A run with scales needs the @p unit to write the value in
    ///        physical units (OutputFrame), and refuses a value without one.
    void add(const std::string& name, double value, Unit unit = {})
    {
        entries_.emplace_back(name, value);
        units_.push_back(std::move(unit));
    }
    /// @brief The entries in order.
    [[nodiscard]] const std::vector<std::pair<std::string, double>>& entries() const noexcept { return entries_; }
    /// @brief The unit of entry @p i.
    [[nodiscard]] const Unit& unit(std::size_t i) const { return units_.at(i); }
    /// @brief The value named @p name. @throws Error if absent.
    [[nodiscard]] double get(const std::string& name) const;
    /// @brief True if an entry is named @p name.
    [[nodiscard]] bool contains(const std::string& name) const;

private:
    std::vector<std::pair<std::string, double>> entries_;
    std::vector<Unit> units_;
};

/**
 * @brief Writes statistics rows to an HDF5 file (`statistics.h5`) on rank 0.
 *
 * Layout: a group `/statistics` with one extendable double-precision dataset per
 * column, one entry per row, and an attribute `columns` that lists the column
 * names in the order of the first row. Later rows must have the same names in
 * the same order.
 *
 * The file is flushed after every row, so a run that fails or is killed leaves
 * the rows written so far readable. A row cut short by a kill leaves some columns
 * one entry longer than others; readers keep the rows that every column has
 * (read_statistics() does). The file is not locked, so it can be read while the
 * run goes on.
 */
class StatisticsWriter {
public:
    /// @brief Create @p path (rank 0 only). An empty path writes nothing. @throws Error if it cannot be created.
    StatisticsWriter(MPI_Comm comm, const std::string& path);
    ~StatisticsWriter();
    StatisticsWriter(const StatisticsWriter&) = delete;
    StatisticsWriter& operator=(const StatisticsWriter&) = delete;

    /// @brief Write @p row and flush the file. @throws Error if its names differ from the first row's.
    void write(const StatsRow& row);
    /// @brief Flush the file (every row is flushed already).
    void flush();
    /// @brief Close the file; later writes are an error.
    void close();
    /**
     * @brief Write @p table as the group `/<group>` (one dataset per column, of any
     *        length, and the `columns` attribute), as an eigen run writes `/spectrum`.
     * @throws Error for a group or column name that cannot name an HDF5 object, or a repeated column.
     */
    void write_table(const std::string& group, const std::vector<std::pair<std::string, std::vector<double>>>& table);

private:
    struct File;
    MPI_Comm comm_;
    int rank_ = 0;
    std::vector<std::string> header_;
    std::unique_ptr<File> file_;
};

/// @brief The columns of a statistics file, in order, with their values.
using StatisticsTable = std::vector<std::pair<std::string, std::vector<double>>>;

/**
 * @brief Read a file written by StatisticsWriter, on the calling rank: the rows of
 *        `/statistics`, or another group such as `/spectrum`.
 *
 * Every column is cut to the number of rows that all columns have.
 * @throws Error if the file cannot be read.
 */
[[nodiscard]] StatisticsTable read_statistics(const std::string& path, const std::string& group = "statistics");

} // namespace gemina
