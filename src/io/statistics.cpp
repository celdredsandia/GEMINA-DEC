#include "gemina/io/statistics.hpp"

#include <iomanip>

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

StatisticsWriter::StatisticsWriter(MPI_Comm comm, const std::string& path) : comm_(comm)
{
    MPI_Comm_rank(comm_, &rank_);
    if (rank_ == 0 && !path.empty()) {
        out_.open(path);
        if (!out_) throw Error("cannot open statistics file '" + path + "'");
        out_ << std::setprecision(17);
    }
}

void StatisticsWriter::write(const StatsRow& row)
{
    if (header_.empty()) {
        for (const auto& [k, v] : row.entries()) header_.push_back(k);
        if (out_.is_open()) {
            for (std::size_t i = 0; i < header_.size(); ++i) out_ << (i ? "," : "") << header_[i];
            out_ << "\n";
        }
    } else {
        bool same = row.entries().size() == header_.size();
        for (std::size_t i = 0; same && i < header_.size(); ++i) same = row.entries()[i].first == header_[i];
        if (!same) throw Error("statistics row does not match the header");
    }
    if (out_.is_open()) {
        for (std::size_t i = 0; i < row.entries().size(); ++i) out_ << (i ? "," : "") << row.entries()[i].second;
        out_ << "\n";
    }
}

void StatisticsWriter::flush()
{
    if (out_.is_open()) out_.flush();
}

} // namespace gemina
