// gemina-run: run (or validate) one GEMINA-DEC configuration.
//
//   gemina-run CONFIG.yaml [--set key.path=value ...] [--output-dir DIR] [--validate]
//   gemina-run --list-components
//
// Other arguments starting with '-' are PETSc options, and override the
// `petsc.options` section of the file.
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include <petscsys.h>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/core/version.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/run.hpp"

namespace {

void usage(MPI_Comm comm)
{
    PetscPrintf(comm,
                "usage: gemina-run CONFIG.yaml [--set key.path=value ...] [--output-dir DIR] [--validate]\n"
                "       gemina-run --list-components | --version\n"
                "Other '-option value' arguments are passed to PETSc.\n");
}

} // namespace

int main(int argc, char** argv)
{
    // Pull out our own arguments before PETSc sees them.
    std::string config_path, output_dir;
    std::vector<std::string> sets;
    bool validate = false, list = false, show_version = false, help = false;
    std::vector<char*> petsc_args{argv[0]};
    std::string bad;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--set" && i + 1 < argc) sets.emplace_back(argv[++i]);
        else if (a.rfind("--set=", 0) == 0) sets.emplace_back(a.substr(6));
        else if (a == "--output-dir" && i + 1 < argc) output_dir = argv[++i];
        else if (a == "--validate") validate = true;
        else if (a == "--list-components") list = true;
        else if (a == "--version") show_version = true;
        else if (a == "--help" || a == "-h") help = true;
        else if (a.rfind("--", 0) == 0) bad = a;
        else if (a[0] != '-' && config_path.empty() && (petsc_args.size() == 1 || petsc_args.back()[0] != '-'))
            config_path = a;
        else petsc_args.push_back(argv[i]);
    }
    int pargc = static_cast<int>(petsc_args.size());
    petsc_args.push_back(nullptr);   // MPI reads up to the null pointer that ends argv
    char** pargv = petsc_args.data();
    if (PetscInitialize(&pargc, &pargv, nullptr, nullptr)) return 1;
    int status = 0;
    {
        MPI_Comm comm = PETSC_COMM_WORLD;
        try {
            if (!bad.empty()) throw gemina::ConfigError("", "unknown argument " + bad);
            if (help) {
                usage(comm);
            } else if (show_version) {
                PetscPrintf(comm, "gemina-run %s (git %s), DecLib++ %s\n", gemina::version, gemina::git_hash,
                            gemina::declib_version);
            } else if (list) {
                gemina::register_builtin_components();
                PetscPrintf(comm, "%s", gemina::describe_components().c_str());
            } else {
                if (config_path.empty()) {
                    usage(comm);
                    throw gemina::ConfigError("", "no configuration file given");
                }
                gemina::Config cfg = gemina::Config::load_file(config_path);
                for (const auto& s : sets) {
                    const auto eq = s.find('=');
                    if (eq == std::string::npos) throw gemina::ConfigError("", "--set needs key=value, got '" + s + "'");
                    cfg.set(s.substr(0, eq), s.substr(eq + 1));
                }
                if (!output_dir.empty()) cfg.set("output.directory", output_dir);
                const auto run = gemina::make_run(comm, cfg, config_path);
                if (validate) PetscPrintf(comm, "%s: valid\n", config_path.c_str());
                else {
                    run->set_abort_on_local_error(true);
                    run->run();
                }
            }
        } catch (const gemina::ConfigError& e) {
            PetscPrintf(comm, "configuration error: %s\n", e.what());
            status = 2;
        } catch (const std::exception& e) {
            PetscPrintf(comm, "error: %s\n", e.what());
            status = 1;
        }
    }
    PetscFinalize();
    return status;
}
