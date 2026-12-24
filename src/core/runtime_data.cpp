// Runtime data tree resolution — see runtime_data.hpp.

#include "phametron/core/runtime_data.hpp"

#include <cstdlib>

namespace phametron {

std::string runtime_data_root()
{
    const char* value = std::getenv("PHAMETRON");
    if (value != nullptr && value[0] != '\0') {
        return std::string(value);
    }
    return {};
}

} // namespace phametron
