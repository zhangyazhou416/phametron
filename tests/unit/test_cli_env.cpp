// CLI/environment compatibility helpers: TEMPO2_CLOCK_DIR extra clock search
// path and TEMPO2_ALIAS observatory alias file selection.

#include "check.hpp"

#include "phametron/clock/clock_chain.hpp"
#include "phametron/core/runtime_data.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>

#ifndef _WIN32
#include <unistd.h>
#endif

namespace {

std::string temp_dir(const char* tag)
{
#ifndef _WIN32
    char tmpl[256];
    std::snprintf(tmpl, sizeof(tmpl), "/tmp/pham_env_%s_XXXXXX", tag);
    const char* dir = mkdtemp(tmpl);
    return dir != nullptr ? std::string(dir) : std::string();
#else
    return std::string();
#endif
}

void write_file(const std::string& path, const std::string& content)
{
    std::filesystem::create_directories(std::filesystem::path(path).parent_path());
    std::ofstream out(path);
    out << content;
}

} // namespace

int main()
{
    using namespace phametron;
#ifndef _WIN32
    setenv("PHAMETRON", PHAMETRON_SOURCE_CONFIG, 1);
#endif

    testkit::section("TEMPO2_CLOCK_DIR extra clock search path");
    {
        const std::string dir = temp_dir("clkdir");
        CHECK(!dir.empty());
        write_file(dir + "/custom.clk",
                   "# UTC(TEST) UTC 0\n"
                   "55000.0 0.0\n"
                   "56000.0 10.0\n");
#ifndef _WIN32
        unsetenv("TEMPO2_CLOCK_DIR");
        setenv("TEMPO2_CLOCK_DIR", dir.c_str(), 1);
#endif
        const ClockCorrectionResult result =
            compute_clock_corrections("UTC(TEST)", "UTC", MJD(55500.0));
        CHECK(result.steps.size() == 1);
        CHECK(std::fabs(result.total_seconds - 5.0) < 1e-12);
#ifndef _WIN32
        unsetenv("TEMPO2_CLOCK_DIR");
#endif
    }

    testkit::section("TEMPO2_ALIAS selects the observatory aliases file");
    {
        const std::string root = temp_dir("alias");
        CHECK(!root.empty());
        write_file(root + "/observatory/aliases", "gbt 1 gb\npks 7\n");
        write_file(root + "/observatory/tempo.aliases", "gbt 1 GB\npks 7 PK\n");
#ifndef _WIN32
        setenv("PHAMETRON", root.c_str(), 1);
        unsetenv("TEMPO2_ALIAS");
#endif
        CHECK(resolve_observatory_alias("1") == "gbt");
        CHECK(resolve_observatory_alias("PK") == "PK"); // absent from default
#ifndef _WIN32
        setenv("TEMPO2_ALIAS", "tempo", 1);
#endif
        CHECK(resolve_observatory_alias("PK") == "pks");
        CHECK(resolve_observatory_alias("GB") == "gbt");
#ifndef _WIN32
        unsetenv("TEMPO2_ALIAS");
        setenv("PHAMETRON", PHAMETRON_SOURCE_CONFIG, 1);
#endif
    }

    const int status = testkit::report("test_cli_env");
    return status;
}
