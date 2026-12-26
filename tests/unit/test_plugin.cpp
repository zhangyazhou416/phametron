// Runtime analysis-plugin tests: built-ins, C ABI shared-library discovery,
// ABI rejection and error paths. The helper modules plugin_test_module.cpp /
// plugin_bad_abi.cpp are built as CMake MODULE targets.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/plugin/plugin_manager.hpp"

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#ifndef _WIN32
#include <unistd.h>
#endif

namespace {

std::string read_file(const std::string& path)
{
    std::ifstream in(path);
    std::ostringstream out;
    out << in.rdbuf();
    return out.str();
}

phametron::PluginDataset sample_dataset()
{
    phametron::PluginDataset dataset;
    dataset.pulsar_name = "J0000+0000";
    dataset.sat_mjd = { 55264.5, 55266.5, 55268.5 };
    dataset.bat_mjd = { 55264.5001, 55266.5002, 55268.5003 };
    dataset.residual_seconds = { -1.0e-6, 3.0e-6, 5.0e-6 };
    dataset.error_seconds = { 2.0e-6, 2.0e-6, 2.0e-6 };
    dataset.freq_mhz = { 1400.0, 1400.0, 1400.0 };
    dataset.deleted = { 0, 0, 1 };
    dataset.sites = { "coe", "coe", "coe" };
    return dataset;
}

std::string temp_dir(const char* tag)
{
#ifndef _WIN32
    char tmpl[256];
    std::snprintf(tmpl, sizeof(tmpl), "/tmp/pham_plugin_%s_XXXXXX", tag);
    const char* dir = mkdtemp(tmpl);
    return dir != nullptr ? std::string(dir) : std::string("/tmp");
#else
    return std::string(".");
#endif
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("plugin manager lists built-in plugins");
    {
        PluginManager manager;
        const std::vector<PluginInfo> plugins = manager.list();
        bool has_csv = false;
        bool has_stats = false;
        for (const PluginInfo& info : plugins) {
            if (info.name == "residuals_csv" && info.builtin) {
                has_csv = true;
            }
            if (info.name == "residual_stats" && info.builtin) {
                has_stats = true;
            }
        }
        CHECK(has_csv);
        CHECK(has_stats);
        CHECK(manager.has("residuals_csv"));
        CHECK(!manager.has("no_such_plugin"));
    }

    testkit::section("built-in residuals_csv and residual_stats");
    {
        const std::string dir = temp_dir("builtin");
        PluginManager manager;
        const PluginDataset dataset = sample_dataset();
        manager.run("residuals_csv", dataset, dir);
        const std::string csv = read_file(dir + "/residuals.csv");
        CHECK(csv.find("sat_mjd,bat_mjd,residual_seconds,error_seconds,freq_mhz,"
                       "deleted,site\n")
              != std::string::npos);
        CHECK(csv.find("55264.5,55264.5001,-1e-06,2e-06,1400,0,coe\n")
              != std::string::npos);
        CHECK(csv.find("55268.5,55268.5003,5e-06,2e-06,1400,1,coe\n")
              != std::string::npos);

        manager.run("residual_stats", dataset, dir);
        const std::string stats = read_file(dir + "/residual_stats.json");
        CHECK(stats.find("\"pulsar\": \"J0000+0000\"") != std::string::npos);
        CHECK(stats.find("\"n_toas\": 3") != std::string::npos);
        CHECK(stats.find("\"n_used\": 2") != std::string::npos);
        CHECK(stats.find("\"mean_us\": 1") != std::string::npos);
        CHECK(stats.find("\"rms_us\": 2") != std::string::npos);
    }

    testkit::section("runtime plugin discovery via PHAM_PLUGIN_PATH");
    {
        const std::filesystem::path plugin_path(PHAM_TEST_PLUGIN_PATH);
        const std::string plugin_dir = plugin_path.parent_path().string();
#ifndef _WIN32
        setenv("PHAM_PLUGIN_PATH", plugin_dir.c_str(), 1);
#endif
        PluginManager manager;
        manager.discover();
        const std::vector<PluginInfo> plugins = manager.list();
        bool found = false;
        bool bad_rejected = true;
        for (const PluginInfo& info : plugins) {
            if (info.name == "test_runtime_plugin") {
                found = true;
                CHECK(!info.builtin);
                CHECK(info.version == "0.1.0");
                CHECK(!info.path.empty());
            }
            if (info.name == "bad_abi_plugin") {
                bad_rejected = false;
            }
        }
        CHECK(found);
        CHECK(bad_rejected); // ABI-mismatched plugin is skipped

        const std::string dir = temp_dir("runtime");
        manager.run("test_runtime_plugin", sample_dataset(), dir);
        const std::string dump = read_file(dir + "/test_plugin_output.txt");
        CHECK(dump.find("plugin=test_runtime_plugin\n") != std::string::npos);
        CHECK(dump.find("pulsar=J0000+0000\nn=3\n") != std::string::npos);
        CHECK(dump.find("55264.500000 55264.500100 -1e-06 2e-06 1400.000000 0 coe\n")
              != std::string::npos);
        CHECK(dump.find("55268.500000 55268.500300 5e-06 2e-06 1400.000000 1 coe\n")
              != std::string::npos);
    }

    testkit::section("runtime plugin explicit path + error handling");
    {
        const std::string plugin_path = PHAM_TEST_PLUGIN_PATH;
        const std::string bad_path = PHAM_TEST_BAD_PLUGIN_PATH;
        PluginManager manager;
        const std::string dir = temp_dir("explicit");
        manager.run(plugin_path, sample_dataset(), dir);
        CHECK(read_file(dir + "/test_plugin_output.txt").find("n=3\n")
              != std::string::npos);

        bool missing_threw = false;
        try {
            manager.run("definitely_not_a_plugin", sample_dataset(), dir);
        } catch (const Error& error) {
            missing_threw = error.code() == ErrorCode::FileNotFound;
        }
        CHECK(missing_threw);

        bool bad_threw = false;
        try {
            manager.run(bad_path, sample_dataset(), dir);
        } catch (const Error& error) {
            bad_threw = error.code() == ErrorCode::InvalidState;
        }
        CHECK(bad_threw);
    }

    const int status = testkit::report("test_plugin");
    return status;
}
