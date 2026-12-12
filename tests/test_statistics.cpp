#include <gtest/gtest.h>

#include <csignal>
#include <filesystem>
#include <string>

#include <hdf5.h>
#include <mpi.h>
#include <petscsys.h>
#include <sys/wait.h>
#include <unistd.h>

#include "gemina/core/errors.hpp"
#include "gemina/io/statistics.hpp"

using gemina::Error;
using gemina::read_statistics;
using gemina::StatisticsWriter;
using gemina::StatsRow;

namespace {

/// A file name of this test and communicator size, so runs on 1, 2 and 4 ranks do not collide.
std::filesystem::path temp_file(const std::string& stem)
{
    int size = 1;
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    return std::filesystem::temp_directory_path() /
           (stem + "-np" + std::to_string(size) + "-" + std::to_string(getpid()) + ".h5");
}

int rank()
{
    int r = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &r);
    return r;
}

StatsRow row(double step, double mass, double energy)
{
    StatsRow r;
    r.add("step", step);
    r.add("mass_q", mass);
    r.add("energy", energy);
    return r;
}

/// Broadcast a path chosen on rank 0 (getpid differs between ranks).
std::filesystem::path shared(const std::filesystem::path& p)
{
    std::string s = p.string();
    unsigned long n = s.size();
    MPI_Bcast(&n, 1, MPI_UNSIGNED_LONG, 0, PETSC_COMM_WORLD);
    s.resize(n);
    MPI_Bcast(s.data(), static_cast<int>(n), MPI_CHAR, 0, PETSC_COMM_WORLD);
    return s;
}

} // namespace

TEST(Statistics, WritesEveryColumnInOrderToFullPrecision)
{
    const auto path = shared(temp_file("gemina-stats"));
    const double third = 1.0 / 3.0, tiny = 1e-300;
    {
        StatisticsWriter w(PETSC_COMM_WORLD, path.string());
        w.write(row(0, 1.0 + 1e-16, third));
        w.write(row(1, 1.0, tiny));
        w.write(row(2, -0.0, 7.0));
    }
    if (rank() == 0) {
        const auto t = read_statistics(path.string());
        ASSERT_EQ(t.size(), 3u);
        EXPECT_EQ(t[0].first, "step");
        EXPECT_EQ(t[1].first, "mass_q");
        EXPECT_EQ(t[2].first, "energy");
        ASSERT_EQ(t[1].second.size(), 3u);
        // Bit for bit: round-off conservation is checked from the file.
        EXPECT_EQ(t[1].second[0], 1.0 + 1e-16);
        EXPECT_EQ(t[2].second[0], third);
        EXPECT_EQ(t[2].second[1], tiny);
        EXPECT_EQ(t[0].second[2], 2.0);
        std::filesystem::remove(path);
    }
    MPI_Barrier(PETSC_COMM_WORLD);
}

TEST(Statistics, RowsMustMatchTheFirstAndNameDatasets)
{
    StatisticsWriter w(PETSC_COMM_WORLD, "");  // checks the rows without a file
    w.write(row(0, 1, 2));
    StatsRow other;
    other.add("step", 1);
    other.add("energy", 2);
    other.add("mass_q", 1);
    EXPECT_THROW(w.write(other), Error);

    for (const std::string bad : {"a/b", "", "."}) {
        StatisticsWriter v(PETSC_COMM_WORLD, "");
        StatsRow r;
        r.add(bad, 1);
        EXPECT_THROW(v.write(r), Error) << "'" << bad << "'";
    }
    StatisticsWriter v(PETSC_COMM_WORLD, "");
    StatsRow twice;
    twice.add("mass", 1);
    twice.add("mass", 2);
    EXPECT_THROW(v.write(twice), Error);
}

TEST(Statistics, AKilledRunLeavesItsRowsReadable)
{
    if (rank() != 0) return;  // one process forks; the others have nothing to do
    const auto path = temp_file("gemina-stats-killed");
    const pid_t pid = fork();
    ASSERT_GE(pid, 0);
    if (pid == 0) {
        // The child writes three rows and is killed with the file open: no destructor, no H5Fclose.
        StatisticsWriter w(MPI_COMM_SELF, path.string());
        for (int i = 0; i < 3; ++i) w.write(row(i, 1.0, 0.5 * i));
        raise(SIGKILL);
        _exit(1);
    }
    int status = 0;
    ASSERT_EQ(waitpid(pid, &status, 0), pid);
    ASSERT_TRUE(WIFSIGNALED(status) && WTERMSIG(status) == SIGKILL);
    const auto t = read_statistics(path.string());
    ASSERT_EQ(t.size(), 3u);
    ASSERT_EQ(t[2].second.size(), 3u);
    EXPECT_EQ(t[2].second[2], 1.0);
    std::filesystem::remove(path);
}

TEST(Statistics, ARowCutShortIsDropped)
{
    if (rank() != 0) return;
    const auto path = temp_file("gemina-stats-torn");
    {
        StatisticsWriter w(MPI_COMM_SELF, path.string());
        w.write(row(0, 1, 2));
        w.write(row(1, 1, 3));
    }
    {
        // A kill between two columns of a row leaves the first column one entry longer.
        const hid_t f = H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
        ASSERT_GE(f, 0);
        const hid_t d = H5Dopen2(f, "statistics/step", H5P_DEFAULT);
        const hsize_t three = 3;
        ASSERT_GE(H5Dset_extent(d, &three), 0);
        H5Dclose(d);
        H5Fclose(f);
    }
    const auto t = read_statistics(path.string());
    for (const auto& [name, v] : t) EXPECT_EQ(v.size(), 2u) << name;
    std::filesystem::remove(path);
}

TEST(Statistics, AMissingFileIsAnError)
{
    if (rank() != 0) return;
    EXPECT_THROW((void)read_statistics("/nonexistent/statistics.h5"), Error);
}
