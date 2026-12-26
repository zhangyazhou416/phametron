// Runtime data tree resolution — see runtime_data.hpp.

#include "phametron/core/runtime_data.hpp"

#include <unordered_map>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace phametron {

std::string runtime_data_root()
{
    const char* value = std::getenv("PHAMETRON");
    if (value != nullptr && value[0] != '\0') {
        return std::string(value);
    }
    return {};
}

std::string resolve_observatory_alias(const std::string& site_code)
{
    static std::unordered_map<std::string, std::unordered_map<std::string, std::string>>
        alias_cache;
    const std::string root = runtime_data_root();
    if (root.empty()) {
        return site_code;
    }
    // TEMPO2_ALIAS selects `<root>/observatory/<stem>.aliases`; without it
    // the default `aliases` file is used (observatory.C:230-237).
    const char* alias_env = std::getenv("TEMPO2_ALIAS");
    const std::string file =
        (alias_env != nullptr && alias_env[0] != '\0')
            ? root + "/observatory/" + std::string(alias_env) + ".aliases"
            : root + "/observatory/aliases";
    auto cached = alias_cache.find(file);
    if (cached == alias_cache.end()) {
        std::unordered_map<std::string, std::string> map;
        std::ifstream in(file);
        if (in) {
            std::string line;
            while (std::getline(in, line)) {
                std::istringstream stream(line);
                std::string code;
                if (!(stream >> code)) {
                    continue;
                }
                if (code[0] == '#') {
                    continue;
                }
                std::string alias;
                while (stream >> alias) {
                    if (!alias.empty() && alias[0] == '#') {
                        break;
                    }
                    std::string key = alias;
                    for (char& c : key) {
                        c = static_cast<char>(
                            std::toupper(static_cast<unsigned char>(c)));
                    }
                    map[key] = code;
                }
            }
        }
        cached = alias_cache.emplace(file, std::move(map)).first;
    }
    const auto& alias_map = cached->second;
    std::string key = site_code;
    for (char& c : key) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    const auto it = alias_map.find(key);
    return it != alias_map.end() ? it->second : site_code;
}

} // namespace phametron
