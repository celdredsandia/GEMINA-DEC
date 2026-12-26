#include "gemina/io/metadata.hpp"

#include <chrono>
#include <ctime>
#include <fstream>

#include <unistd.h>

#include "gemina/core/version.hpp"

namespace gemina {

std::string utc_now()
{
    const std::time_t now = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    std::tm tm{};
    gmtime_r(&now, &tm);
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%SZ", &tm);
    return buf;
}

void write_run_files(MPI_Comm comm, const std::string& directory, const Config& resolved, const RunMetadata& meta)
{
    int rank = 0, size = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    if (rank != 0 || directory.empty()) return;
    {
        std::ofstream out(directory + "/run.yaml");
        out << "# Resolved configuration used for this run (overrides applied).\n" << resolved.dump() << "\n";
    }
    char host[256] = "unknown";
    gethostname(host, sizeof host - 1);
    YAML::Emitter e;
    e << YAML::BeginMap;
    e << YAML::Key << "gemina_dec" << YAML::Value << YAML::BeginMap << YAML::Key << "version" << YAML::Value << version
      << YAML::Key << "git_hash" << YAML::Value << git_hash << YAML::EndMap;
    e << YAML::Key << "declib_version" << YAML::Value << declib_version;
    e << YAML::Key << "declib_git_hash" << YAML::Value << declib_git_hash;
    e << YAML::Key << "host" << YAML::Value << host;
    e << YAML::Key << "mpi_ranks" << YAML::Value << size;
    e << YAML::Key << "config" << YAML::Value << meta.config_path;
    e << YAML::Key << "started_at" << YAML::Value << meta.started_at;
    e << YAML::Key << "finished_at" << YAML::Value << meta.finished_at;
    e << YAML::Key << "wall_seconds" << YAML::Value << meta.wall_seconds;
    e << YAML::Key << "steps" << YAML::Value << meta.steps;
    e << YAML::Key << "final_time" << YAML::Value << meta.final_time;
    e << YAML::Key << "status" << YAML::Value << meta.status;
    if (!meta.scales.empty()) {
        // In the configuration's units; froude and rossby have none.
        e << YAML::Key << "scales" << YAML::Value << YAML::BeginMap;
        for (const auto& [name, value] : meta.scales) e << YAML::Key << name << YAML::Value << value;
        e << YAML::EndMap;
        e << YAML::Key << "output_units" << YAML::Value << meta.output_units;
    }
    // Every option the configuration left out, with the value the run used.
    e << YAML::Key << "defaults" << YAML::Value << YAML::BeginMap;
    for (const auto& [path, value] : Config::defaults_used()) e << YAML::Key << path << YAML::Value << YAML::Flow << value;
    e << YAML::EndMap;
    e << YAML::EndMap;
    std::ofstream out(directory + "/run-metadata.yaml");
    out << e.c_str() << "\n";
}

} // namespace gemina
