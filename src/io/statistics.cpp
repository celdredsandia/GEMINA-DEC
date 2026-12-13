#include "gemina/io/statistics.hpp"

#include <algorithm>
#include <filesystem>
#include <limits>

#include <hdf5.h>

#include "gemina/core/errors.hpp"

namespace gemina {

double StatsRow::get(const std::string& name) const
{
    for (const auto& [k, v] : entries_)
        if (k == name) return v;
    throw Error("no statistic named '" + name + "'");
}

bool StatsRow::contains(const std::string& name) const
{
    for (const auto& [k, v] : entries_)
        if (k == name) return true;
    return false;
}

namespace {

constexpr const char* kGroup = "statistics";
constexpr const char* kColumns = "columns";
constexpr hsize_t kChunk = 256;

/// @brief Throw if an HDF5 call failed.
hid_t check(hid_t id, const char* what, const std::string& path)
{
    if (id < 0) throw Error(std::string("HDF5: cannot ") + what + " in statistics file '" + path + "'");
    return id;
}

/// @brief Closes an HDF5 handle with the given close function when it goes out of scope.
struct Handle {
    hid_t id = H5I_INVALID_HID;
    herr_t (*close)(hid_t) = nullptr;
    Handle(hid_t i, herr_t (*c)(hid_t)) : id(i), close(c) {}
    Handle(const Handle&) = delete;
    Handle& operator=(const Handle&) = delete;
    ~Handle()
    {
        if (id >= 0 && close) close(id);
    }
};

/// @brief A file access property list without file locking (readers may open the file during the run) and
/// with the oldest file format that holds the data, which every HDF5 1.8 or later (and h5py) reads.
hid_t file_access(const std::string& path)
{
    const hid_t fapl = check(H5Pcreate(H5P_FILE_ACCESS), "create a property list", path);
    if (H5Pset_file_locking(fapl, false, true) < 0 || H5Pset_libver_bounds(fapl, H5F_LIBVER_EARLIEST, H5F_LIBVER_V18) < 0) {
        H5Pclose(fapl);
        throw Error("HDF5: cannot set the file access properties of '" + path + "'");
    }
    return fapl;
}

} // namespace

struct StatisticsWriter::File {
    std::string path;
    hid_t file = H5I_INVALID_HID;
    hid_t group = H5I_INVALID_HID;
    std::vector<hid_t> datasets;
    hsize_t rows = 0;

    explicit File(const std::string& p) : path(p)
    {
        Handle fapl(file_access(path), H5Pclose);
        file = check(H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, fapl.id), "create the file", path);
        group = H5Gcreate2(file, kGroup, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (group < 0) {
            H5Fclose(file);
            throw Error("HDF5: cannot create the group /statistics in '" + path + "'");
        }
    }

    ~File() { close(); }

    void close()
    {
        for (hid_t d : datasets) H5Dclose(d);
        datasets.clear();
        if (group >= 0) H5Gclose(group);
        if (file >= 0) H5Fclose(file);
        group = file = H5I_INVALID_HID;
    }

    /// @brief One extendable dataset per column, and the attribute that keeps their order.
    void create_columns(const std::vector<std::string>& names)
    {
        Handle dcpl(check(H5Pcreate(H5P_DATASET_CREATE), "create a property list", path), H5Pclose);
        const hsize_t chunk = kChunk;
        check(H5Pset_chunk(dcpl.id, 1, &chunk), "set the chunk size", path);
        const hsize_t dims = 0, maxdims = H5S_UNLIMITED;
        Handle space(check(H5Screate_simple(1, &dims, &maxdims), "create a dataspace", path), H5Sclose);
        for (const auto& name : names)
            datasets.push_back(check(H5Dcreate2(group, name.c_str(), H5T_IEEE_F64LE, space.id, H5P_DEFAULT, dcpl.id,
                                                H5P_DEFAULT),
                                     ("create the dataset '" + name + "'").c_str(), path));

        write_columns(group, names);
    }

    /// @brief The attribute `columns` of @p g: the dataset names in order.
    void write_columns(hid_t g, const std::vector<std::string>& names) const
    {
        std::vector<const char*> cstr;
        for (const auto& n : names) cstr.push_back(n.c_str());
        Handle type(check(H5Tcopy(H5T_C_S1), "copy a string type", path), H5Tclose);
        check(H5Tset_size(type.id, H5T_VARIABLE), "make a string type", path);
        check(H5Tset_cset(type.id, H5T_CSET_UTF8), "make a string type", path);
        const hsize_t n = names.size();
        Handle aspace(check(H5Screate_simple(1, &n, nullptr), "create a dataspace", path), H5Sclose);
        Handle attr(check(H5Acreate2(g, kColumns, type.id, aspace.id, H5P_DEFAULT, H5P_DEFAULT),
                          "create the attribute 'columns'", path),
                    H5Aclose);
        check(H5Awrite(attr.id, type.id, cstr.data()), "write the attribute 'columns'", path);
    }

    /// @brief A group of fixed-length datasets, one per column, with its `columns` attribute.
    void write_table(const std::string& name, const StatisticsTable& table)
    {
        Handle g(check(H5Gcreate2(file, name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
                       ("create the group /" + name).c_str(), path),
                 H5Gclose);
        std::vector<std::string> names;
        for (const auto& [column, values] : table) {
            const hsize_t n = values.size();
            Handle space(check(H5Screate_simple(1, &n, nullptr), "create a dataspace", path), H5Sclose);
            Handle d(check(H5Dcreate2(g.id, column.c_str(), H5T_IEEE_F64LE, space.id, H5P_DEFAULT, H5P_DEFAULT,
                                      H5P_DEFAULT),
                           ("create the dataset '" + column + "'").c_str(), path),
                     H5Dclose);
            if (n > 0)
                check(H5Dwrite(d.id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()),
                      "write a dataset", path);
            names.push_back(column);
        }
        write_columns(g.id, names);
        flush();
    }

    void append(const StatsRow& row)
    {
        const hsize_t start = rows, one = 1, size = rows + 1;
        Handle mspace(check(H5Screate_simple(1, &one, nullptr), "create a dataspace", path), H5Sclose);
        for (std::size_t i = 0; i < datasets.size(); ++i) {
            const double v = row.entries()[i].second;
            check(H5Dset_extent(datasets[i], &size), "extend a dataset", path);
            Handle fspace(check(H5Dget_space(datasets[i]), "get a dataspace", path), H5Sclose);
            check(H5Sselect_hyperslab(fspace.id, H5S_SELECT_SET, &start, nullptr, &one, nullptr), "select a row", path);
            check(H5Dwrite(datasets[i], H5T_NATIVE_DOUBLE, mspace.id, fspace.id, H5P_DEFAULT, &v), "write a row", path);
        }
        ++rows;
        flush();
    }

    void flush() const
    {
        if (file >= 0) check(H5Fflush(file, H5F_SCOPE_LOCAL), "flush", path);
    }
};

StatisticsWriter::StatisticsWriter(MPI_Comm comm, const std::string& path) : comm_(comm)
{
    MPI_Comm_rank(comm_, &rank_);
    if (rank_ == 0 && !path.empty()) file_ = std::make_unique<File>(path);
}

StatisticsWriter::~StatisticsWriter() = default;

void StatisticsWriter::write(const StatsRow& row)
{
    if (header_.empty()) {
        for (const auto& [k, v] : row.entries()) {
            if (k.empty() || k == "." || k.find('/') != std::string::npos)
                throw Error("statistic name '" + k + "' cannot name an HDF5 dataset");
            if (std::find(header_.begin(), header_.end(), k) != header_.end())
                throw Error("statistic '" + k + "' appears twice in a row");
            header_.push_back(k);
        }
        if (file_) file_->create_columns(header_);
    } else {
        bool same = row.entries().size() == header_.size();
        for (std::size_t i = 0; same && i < header_.size(); ++i) same = row.entries()[i].first == header_[i];
        if (!same) throw Error("statistics row does not match the header");
    }
    if (file_) {
        if (file_->file < 0) throw Error("statistics file '" + file_->path + "' is closed");
        file_->append(row);
    }
}

void StatisticsWriter::write_table(const std::string& group, const StatisticsTable& table)
{
    if (group.empty() || group == kGroup || group.find('/') != std::string::npos)
        throw Error("statistics table name '" + group + "' cannot name its own HDF5 group");
    std::vector<std::string> seen;
    for (const auto& [k, v] : table) {
        if (k.empty() || k == "." || k.find('/') != std::string::npos)
            throw Error("column name '" + k + "' cannot name an HDF5 dataset");
        if (std::find(seen.begin(), seen.end(), k) != seen.end()) throw Error("column '" + k + "' appears twice");
        seen.push_back(k);
    }
    if (file_) {
        if (file_->file < 0) throw Error("statistics file '" + file_->path + "' is closed");
        file_->write_table(group, table);
    }
}

void StatisticsWriter::flush()
{
    if (file_) file_->flush();
}

void StatisticsWriter::close()
{
    if (file_) file_->close();
}

StatisticsTable read_statistics(const std::string& path, const std::string& group_name)
{
    const std::string where = "open the group /" + group_name;
    if (!std::filesystem::is_regular_file(path)) throw Error("no statistics file '" + path + "'");
    Handle fapl(file_access(path), H5Pclose);
    Handle file(check(H5Fopen(path.c_str(), H5F_ACC_RDONLY, fapl.id), "open the file", path), H5Fclose);
    Handle group(check(H5Gopen2(file.id, group_name.c_str(), H5P_DEFAULT), where.c_str(), path), H5Gclose);
    Handle attr(check(H5Aopen(group.id, kColumns, H5P_DEFAULT), "open the attribute 'columns'", path), H5Aclose);
    Handle aspace(check(H5Aget_space(attr.id), "get a dataspace", path), H5Sclose);
    const hssize_t n = H5Sget_simple_extent_npoints(aspace.id);
    Handle type(check(H5Tcopy(H5T_C_S1), "copy a string type", path), H5Tclose);
    check(H5Tset_size(type.id, H5T_VARIABLE), "make a string type", path);
    check(H5Tset_cset(type.id, H5T_CSET_UTF8), "make a string type", path);
    std::vector<char*> raw(static_cast<std::size_t>(std::max<hssize_t>(n, 0)), nullptr);
    check(H5Aread(attr.id, type.id, raw.data()), "read the attribute 'columns'", path);
    std::vector<std::string> names(raw.begin(), raw.end());
    H5Dvlen_reclaim(type.id, aspace.id, H5P_DEFAULT, raw.data());

    StatisticsTable table;
    std::size_t rows = std::numeric_limits<std::size_t>::max();
    for (const auto& name : names) {
        Handle d(check(H5Dopen2(group.id, name.c_str(), H5P_DEFAULT), ("open the dataset '" + name + "'").c_str(), path),
                 H5Dclose);
        Handle space(check(H5Dget_space(d.id), "get a dataspace", path), H5Sclose);
        std::vector<double> v(static_cast<std::size_t>(H5Sget_simple_extent_npoints(space.id)));
        if (!v.empty()) check(H5Dread(d.id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, v.data()), "read a dataset", path);
        rows = std::min(rows, v.size());
        table.emplace_back(name, std::move(v));
    }
    for (auto& [name, v] : table) v.resize(rows);
    return table;
}

} // namespace gemina
