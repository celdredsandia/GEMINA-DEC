/**
 * @file field_writer.hpp
 * @brief Time series of the state in a DecLib++ checkpoint file, with XDMF for ParaView and VisIt.
 */
#pragma once

#include <memory>
#include <string>

#include "gemina/core/types.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

/**
 * @brief Writes every variable of the state to `fields.h5` (or another basename) and describes it in `fields.xmf`.
 *
 * Uses declib::CheckpointFile, so files do not depend on the number of ranks
 * and declib.post reads them without PETSc. When DecLib++ is built without
 * HDF5, enabled() is false and write() does nothing.
 */
class FieldWriter {
public:
    /// @brief Open `<directory>/<basename>.h5` and save the mesh. Writes nothing if @p directory is empty.
    FieldWriter(const VariableSet& vars, const std::string& directory, const std::string& basename = "fields");
    ~FieldWriter();
    FieldWriter(const FieldWriter&) = delete;
    FieldWriter& operator=(const FieldWriter&) = delete;

    /// @brief True if fields are being written.
    [[nodiscard]] bool enabled() const noexcept { return file_ != nullptr; }
    /// @brief Append @p x at time @p t.
    void write(const State& x, Real t);
    /// @brief Write the XDMF description and close the file.
    void close();

private:
    const VariableSet& vars_;
    std::string directory_;
    std::string basename_;
    std::shared_ptr<declib::CheckpointFile> file_;
};

} // namespace gemina
