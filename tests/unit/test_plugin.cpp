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
    dataset.args = { "--alpha", "beta" };
    dataset.get_parameter = [](const std::string& name, phametron::PluginParameter& out) {
        if (name == "F0") {
            out.value = 205.93089372975930L;
            out.uncertainty = 1.0e-9;
            out.is_set = true;
            out.fit_flag = 1;
            return true;
        }
        if (name == "PEPOCH") {
            out.value = 55264.0L;
            out.is_set = true;
            return true;
        }
        return false;
    };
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
        bool has_general2 = false;
        bool has_exportres = false;
        bool has_matrix = false;
        bool has_add_pn = false;
        bool has_store_tndm = false;
        bool has_flag_outliers = false;
        bool has_auto_dm = false;
        bool has_average_data = false;
        bool has_angle = false;
        bool has_fix_data = false;
        bool has_stridefit2 = false;
        bool has_dm = false;
        bool has_simul_dm = false;
        bool has_plot_many = false;
        bool has_plk = false;
        bool has_splk = false;
        for (const PluginInfo& info : plugins) {
            if (info.name == "residuals_csv" && info.builtin) {
                has_csv = true;
            }
            if (info.name == "residual_stats" && info.builtin) {
                has_stats = true;
            }
            if (info.name == "general2" && info.builtin) {
                has_general2 = true;
            }
            if (info.name == "exportres" && info.builtin) {
                has_exportres = true;
            }
            if (info.name == "matrix" && info.builtin) {
                has_matrix = true;
            }
            if (info.name == "add_pulseNumber" && info.builtin) {
                has_add_pn = true;
            }
            if (info.name == "storeTNDM" && info.builtin) {
                has_store_tndm = true;
            }
            if (info.name == "flagOutliers" && info.builtin) {
                has_flag_outliers = true;
            }
            if (info.name == "autoDM" && info.builtin) {
                has_auto_dm = true;
            }
            if (info.name == "averageData" && info.builtin) {
                has_average_data = true;
            }
            if (info.name == "angle" && info.builtin) {
                has_angle = true;
            }
            if (info.name == "fixData" && info.builtin) {
                has_fix_data = true;
            }
            if (info.name == "stridefit2" && info.builtin) {
                has_stridefit2 = true;
            }
            if (info.name == "dm" && info.builtin) {
                has_dm = true;
            }
            if (info.name == "simulDM" && info.builtin) {
                has_simul_dm = true;
            }
            if (info.name == "plotMany" && info.builtin) {
                has_plot_many = true;
            }
            if (info.name == "plk" && info.builtin) {
                has_plk = true;
            }
            if (info.name == "splk" && info.builtin) {
                has_splk = true;
            }
        }
        CHECK(has_csv);
        CHECK(has_stats);
        CHECK(has_general2);
        CHECK(has_exportres);
        CHECK(has_matrix);
        CHECK(has_add_pn);
        CHECK(has_store_tndm);
        CHECK(has_flag_outliers);
        CHECK(has_auto_dm);
        CHECK(has_average_data);
        CHECK(has_angle);
        CHECK(has_fix_data);
        CHECK(has_stridefit2);
        CHECK(has_dm);
        CHECK(has_simul_dm);
        CHECK(has_plot_many);
        CHECK(has_plk);
        CHECK(has_splk);
        CHECK(manager.has("residuals_csv"));
        CHECK(manager.has("general2"));
        CHECK(manager.has("exportres"));
        CHECK(manager.has("matrix"));
        CHECK(manager.has("add_pulseNumber"));
        CHECK(manager.has("storeTNDM"));
        CHECK(manager.has("flagOutliers"));
        CHECK(manager.has("autoDM"));
        CHECK(manager.has("averageData"));
        CHECK(manager.has("angle"));
        CHECK(manager.has("fixData"));
        CHECK(manager.has("stridefit2"));
        CHECK(manager.has("dm"));
        CHECK(manager.has("simulDM"));
        CHECK(manager.has("plotMany"));
        CHECK(manager.has("plk"));
        CHECK(manager.has("quickplot"));
        CHECK(manager.has("splk"));
        CHECK(manager.has("grTemplate"));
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
        CHECK(dump.find("argc=2\n") != std::string::npos);
        CHECK(dump.find("argv=--alpha\nargv=beta\n") != std::string::npos);
        CHECK(dump.find("F0=205.93089373 is_set=1\n") != std::string::npos);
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

    testkit::section("host multi-flag TIM edit and batch fields");
    {
        PluginDataset dataset = sample_dataset();
        dataset.batch_index = 1;
        dataset.batch_count = 3;
        std::string edited_path;
        std::vector<int32_t> edited_deleted;
        std::vector<PluginTimFlagEdit> edited_flags;
        std::vector<std::string> edited_removed;
        dataset.write_tim_edited =
            [&](const std::string& path,
                const std::vector<int32_t>& deleted_override,
                const std::vector<PluginTimFlagEdit>& edits,
                const std::vector<std::string>& remove_flags) -> bool {
            edited_path = path;
            edited_deleted = deleted_override;
            edited_flags = edits;
            edited_removed = remove_flags;
            std::ofstream marker(path);
            marker << "edited\n";
            return true;
        };
        const std::string dir = temp_dir("timatedit");
        PluginManager manager;
        manager.discover();
        manager.run("test_runtime_plugin", dataset, dir);
        const std::string dump = read_file(dir + "/test_plugin_output.txt");
        CHECK(dump.find("batch=1/3\n") != std::string::npos);
        CHECK(dump.find("edit_ret=1\n") != std::string::npos);
        CHECK(edited_path == dir + "/edit_test.tim");
        CHECK(read_file(edited_path) == "edited\n");
        CHECK(edited_deleted.size() == 3 && edited_deleted[0] == 0
              && edited_deleted[1] == 1 && edited_deleted[2] == 0);
        CHECK(edited_flags.size() == 1);
        CHECK(edited_flags[0].flag_name == "-distrust");
        CHECK(edited_flags[0].remove_existing);
        CHECK(edited_flags[0].values.size() == 3);
        CHECK(edited_flags[0].values[0].has_value()
              && *edited_flags[0].values[0] == "outlier");
        CHECK(!edited_flags[0].values[1].has_value());
        CHECK(edited_flags[0].values[2].has_value()
              && edited_flags[0].values[2]->empty());
        CHECK(edited_removed.size() == 1 && edited_removed[0] == "-old");
    }

    testkit::section("built-in general2 template output and extended fields");
    {
        PluginDataset dataset = sample_dataset();
        dataset.args = { "-s",
                         "{FORMAT%.6Lg}{sat} {post} {pre} {err} {file} {flags} "
                         "{pulseN0}\n" };
        const std::size_t n = dataset.sat_mjd.size();
        dataset.sat_mjd_ld = { 55264.5L, 55266.5L, 55268.5L };
        dataset.bat_mjd_ld = { 55264.5001L, 55266.5002L, 55268.5003L };
        dataset.bbat_mjd_ld = dataset.bat_mjd_ld;
        dataset.residual_seconds_ld = { -1.0e-6L, 3.0e-6L, 5.0e-6L };
        dataset.prefit_residual_seconds_ld = { -2.0e-6L, 1.0e-6L, 4.0e-6L };
        dataset.error_us = { 2.0, 2.0, 2.0 };
        dataset.archive = { "a.rf", "b.rf", "c.rf" };
        dataset.pulse_number = { 100, 130, 170 };
        dataset.flag_offsets = { 0, 1, 2, 2 };
        dataset.flag_names = { "-f", "-fe" };
        dataset.flag_values = { "1400", "L-wide" };
        dataset.clock_step_offsets.assign(n + 1, 0);
        const std::string dir = temp_dir("general2");
        PluginManager manager;
        // -outfile writes into output_dir.
        dataset.args = { "-s",
                         "{FORMAT%.6Lg}{sat} {post} {pre} {err} {file} {flags} "
                         "{pulseN0}\n",
                         "-outfile",
                         "g2.txt" };
        manager.run("general2", dataset, dir);
        const std::string g2 = read_file(dir + "/g2.txt");
        CHECK(g2.find("55264.5 -1e-06 -2e-06 2 a.rf -f 1400  0\n") != std::string::npos);
        CHECK(g2.find("55266.5 3e-06 1e-06 2 b.rf -fe L-wide  30\n")
              != std::string::npos);
        CHECK(g2.find("55268.5") == std::string::npos); // deleted TOA skipped
    }

    testkit::section("built-in exportres output");
    {
        PluginDataset dataset = sample_dataset();
        const std::size_t n = dataset.sat_mjd.size();
        dataset.sat_mjd_ld = { 55264.5L, 55266.5L, 55268.5L };
        dataset.bat_mjd_ld = { 55264.5001L, 55266.5002L, 55268.5003L };
        dataset.bbat_mjd_ld = dataset.bat_mjd_ld;
        dataset.residual_seconds_ld = { -1.0e-6L, 3.0e-6L, 5.0e-6L };
        dataset.error_us = { 2.0, 2.0, 2.0 };
        dataset.archive = { "a.rf", "b.rf", "c.rf" };
        dataset.pulse_number = { 100, 130, 170 };
        dataset.freq_ssb_hz = { 1400.0e6, 1400.0e6, 1400.0e6 };
        dataset.clock_step_offsets.assign(n + 1, 0);
        dataset.clock_correction_seconds = { 0.0, 0.0, 0.0 };
        const std::string dir = temp_dir("exportres");
        PluginManager manager;
        manager.run("exportres", dataset, dir);
        const std::string res = read_file(dir + "/out.res");
        CHECK(res.find("55264.500000000000000 -0.000206 0.000412 0 a.rf")
              != std::string::npos);
        CHECK(res.find("55266.500000000000000 0.000618 0.000412 30 b.rf")
              != std::string::npos);
        CHECK(res.find("55268.5") == std::string::npos);
    }

    const int status = testkit::report("test_plugin");
    return status;
}
