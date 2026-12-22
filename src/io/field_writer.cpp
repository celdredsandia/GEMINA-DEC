#include "gemina/io/field_writer.hpp"

#include "gemina/core/errors.hpp"

namespace gemina {

FieldWriter::FieldWriter(const VariableSet& vars, const std::string& directory, const std::string& basename)
    : vars_(vars), directory_(directory), basename_(basename)
{
    if (directory.empty()) return;
    if (!declib::CheckpointFile::available())
        throw Error("field output needs DecLib++ built with HDF5 (-DDECLIB_ENABLE_HDF5=ON)");
    file_ = declib::CheckpointFile::open(vars.context().comm(), directory + "/" + basename + ".h5", declib::FileMode::Write);
    file_->save(vars.context().manifold(), "mesh");
}

FieldWriter::~FieldWriter()
{
    try {
        close();
    } catch (...) {
    }
}

void FieldWriter::write(const State& x, Real t)
{
    if (!file_) return;
    for (std::size_t i = 0; i < vars_.size(); ++i) file_->save(x[i], vars_[i].name, t);
}

void FieldWriter::write_form(const declib::Form& f, const std::string& name)
{
    if (file_) file_->save(f, name);
}

void FieldWriter::write_form(const declib::Form& f, const std::string& name, Real t)
{
    if (file_) file_->save(f, name, t);
}

void FieldWriter::close()
{
    if (!file_) return;
    file_->write_xdmf(directory_ + "/" + basename_ + ".xmf");
    file_->close();
    file_.reset();
}

} // namespace gemina
