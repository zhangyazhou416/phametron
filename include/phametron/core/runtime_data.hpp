#pragma once

// Runtime data tree resolution.
//
// The data tree (clock/, ephemeris/, earth/, observatory/, atmosphere/, ...)
// is the installed config/ directory, located through the PHAMETRON
// environment variable (written into the shell startup file by the CMake
// install step; see cmake/InstallShellEnv.cmake).
//
// Returns an empty string when PHAMETRON is not set; callers raise their own
// error message naming the missing file.

#include <string>

namespace phametron {

std::string runtime_data_root();

/// Resolve a site code through `$PHAMETRON/observatory/aliases` (TEMPO2
/// lookup_observatory_alias): each file line is `<canonical> <alias> ...`;
/// a matching alias (case-insensitive) maps to the canonical code. Returns
/// the input unchanged when no alias matches or the file is unreadable.
std::string resolve_observatory_alias(const std::string& site_code);

} // namespace phametron
