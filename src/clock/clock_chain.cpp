// Clock chain implementation — faithful port of TEMPO2 clkcorr.C
// (graph-search clock correction) and the TabulatedFunction helper it uses.
//
// Every numerical detail is TEMPO2-exact:
//   - TabulatedFunction: parse `x y` pairs (first two columns only), binary
//     search for the bracketing interval, linear interpolation;
//   - chain steps evaluate at `(double)sat + accumulated/86400`;
//   - the Dijkstra search blocks edges whose file does not cover the MJD and
//     retries until a fully-covering path is found;
//   - the final total is a plain double sum (getCorrectionTT).

#include "phametron/clock/clock_chain.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/runtime_data.hpp"

#include <dirent.h>
#include <unordered_map>
#include <algorithm>
#include <cctype>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>

namespace phametron {

namespace {

std::string trim_copy(const std::string& s)
{
    const std::string whitespace = " \t\r\n";
    const std::size_t first = s.find_first_not_of(whitespace);
    if (first == std::string::npos) {
        return std::string();
    }
    const std::size_t last = s.find_last_not_of(whitespace);
    return s.substr(first, last - first + 1);
}

std::string normalize_clock_name(const std::string& name)
{
    std::string out = trim_copy(name);
    std::transform(out.begin(), out.end(), out.begin(), [](unsigned char c) {
        return static_cast<char>(std::toupper(c));
    });
    return out;
}

std::string basename_from_path(const std::string& path)
{
    const std::size_t pos = path.find_last_of('/');
    return (pos == std::string::npos) ? path : path.substr(pos + 1);
}

// ---------------------------------------------------------------------------
// TabulatedFunction port — TEMPO2 tabulatedfunction.C
// ---------------------------------------------------------------------------

/// A clock file's tabulated correction: linear interpolation of `x y` pairs.
/// TEMPO2 ignores columns beyond the first two when loading.
struct TabulatedFunction {
    std::vector<std::pair<double, double>> samples; ///< (mjd, seconds)
    std::string file_name;

    void load(const std::string& path)
    {
        std::FILE* f = std::fopen(path.c_str(), "r");
        if (f == nullptr) {
            PHAMETRON_THROW(IoError,
                            "cannot open clock file '{}' (errno {})",
                            path,
                            errno);
        }
        char line[1024];
        if (std::fgets(line, sizeof(line), f) == nullptr || line[0] != '#') {
            std::fclose(f);
            PHAMETRON_THROW(
                ClockFileError,
                "clock file '{}' first line must begin with '# from to [badness]'",
                path);
        }
        samples.clear();
        while (std::fgets(line, sizeof(line), f) != nullptr) {
            if (line[0] == '#') {
                continue;
            }
            double x = 0, y = 0;
            if (std::sscanf(line, "%lf %lf", &x, &y) == 2) {
                samples.emplace_back(x, y);
            }
        }
        std::fclose(f);
        file_name = basename_from_path(path);
        if (samples.empty()) {
            PHAMETRON_THROW(ClockFileError,
                            "clock file '{}' contains no tabulated samples",
                            path);
        }
    }

    /// TEMPO2 TabulatedFunction_getValue: linear interpolation; out-of-range
    /// requests clamp to the nearest endpoint (with a warning logged).
    double get_value(double x) const
    {
        if (samples.front().first > x) {
            PHAMETRON_LOG_WARN("clock",
                               "requested value before available data! ({} @{})",
                               file_name,
                               x);
            return samples.front().second;
        }
        if (samples.back().first < x) {
            PHAMETRON_LOG_WARN("clock",
                               "requested value after available data! ({} @{})",
                               file_name,
                               x);
            return samples.back().second;
        }
        // "The Price Is Right" binary search: first sample NOT above x.
        int imin = 0, imax = static_cast<int>(samples.size()) - 1;
        int imid = 0;
        do {
            imid = (imin + imax) / 2;
            if (samples[static_cast<std::size_t>(imid)].first > x) {
                imax = imid;
            } else {
                imin = imid;
            }
        } while (imax > imin + 1);
        const std::size_t isamp = static_cast<std::size_t>(imax);
        const double x0 = samples[isamp - 1].first;
        const double x1 = samples[isamp].first;
        return (x - x0) / (x1 - x0) * (samples[isamp].second - samples[isamp - 1].second)
               + samples[isamp - 1].second;
    }
};

// ---------------------------------------------------------------------------
// Clock file index — TEMPO2 ClockCorrectionFunction / sequence machinery
// ---------------------------------------------------------------------------

struct ClockFile {
    TabulatedFunction table;
    std::string full_path;
    std::string file_name;
    std::string clock_from;
    std::string clock_to;
    float badness = 1.0f;
    double start_mjd = 0;
    double end_mjd = 0;
};

struct ClockSequence {
    std::vector<std::size_t> file_indices;
    std::string clock_from;
    std::string clock_to;
    std::string clock_from_key;
    std::string clock_to_key;
    double start_mjd = 0.0;
    double end_mjd = 1.0e6;
};

struct ChainIndex {
    std::vector<std::unique_ptr<ClockFile>> files;
    std::vector<std::string> pending_extra_paths;
    std::vector<std::vector<std::string>> pending_custom_chains;
    std::vector<ClockSequence> sequences;
    bool initialized = false;
};

ChainIndex& chain_index()
{
    static ChainIndex index;
    return index;
}

void add_clock_file(const std::string& path, int badness_offset)
{
    auto file = std::make_unique<ClockFile>();
    file->full_path = path;
    file->table.load(path);
    file->file_name = basename_from_path(path);

    // Header line "# clock_from clock_to [badness]".
    std::FILE* f = std::fopen(path.c_str(), "r");
    char header[1024];
    std::fgets(header, sizeof(header), f);
    std::fclose(f);
    char from[64] = { 0 }, to[64] = { 0 };
    float badness = 1.0f;
    const int narg = std::sscanf(header + 1, "%63s %63s %f", from, to, &badness);
    if (narg < 2) {
        PHAMETRON_THROW(ClockFileError,
                        "clock file '{}' header must be '# from to [badness]'",
                        path);
    }
    file->clock_from = from;
    file->clock_to = to;
    file->badness = badness + static_cast<float>(badness_offset);
    file->start_mjd = file->table.samples.front().first;
    file->end_mjd = file->table.samples.back().first;

    PHAMETRON_LOG_DEBUG("clock",
                        "indexed clock file {}: {} -> {} badness {:.3g}",
                        file->file_name,
                        file->clock_from,
                        file->clock_to,
                        file->badness);
    chain_index().files.push_back(std::move(file));
}

void resolve_custom_chains();

void ensure_index_initialized()
{
    ChainIndex& index = chain_index();
    if (index.initialized) {
        return;
    }
    // Keep initialized false while loading so add_clock_file/resolve helpers
    // cannot re-enter unexpectedly; set true at the end.

    auto list_clk_files = [](const std::string& dir) {
        std::vector<std::string> paths;
        if (DIR* dirp = opendir(dir.c_str())) {
            while (dirent* entry = readdir(dirp)) {
                const std::string name = entry->d_name;
                if (name.size() > 4 && name.substr(name.size() - 4) == ".clk") {
                    paths.push_back(dir + "/" + name);
                }
            }
            closedir(dirp);
        } else {
            PHAMETRON_THROW(ClockFileError, "cannot read clock directory '{}'", dir);
        }
        std::sort(paths.begin(), paths.end());
        return paths;
    };

    // tempo2.C:292-293: TEMPO2_CLOCK_DIR supplies the extra clock path when
    // none was given on the command line (-clkdir overwrites it in TEMPO2).
    if (index.pending_extra_paths.empty()) {
        const char* env_dir = std::getenv("TEMPO2_CLOCK_DIR");
        if (env_dir != nullptr && env_dir[0] != '\0') {
            index.pending_extra_paths.emplace_back(env_dir);
        }
    }
    // TEMPO2 ensureClockCorrectionsInitialized: extra search paths load
    // FIRST (badness offset 0); when extras exist, default-dir files get
    // badness +1 so the extras win ties.
    int default_badness_offset = 0;
    for (const std::string& dir : index.pending_extra_paths) {
        for (const std::string& path : list_clk_files(dir)) {
            add_clock_file(path, 0);
        }
        if (!index.pending_extra_paths.empty()) {
            default_badness_offset = 1;
        }
    }

    const std::string data_root = runtime_data_root();
    if (data_root.empty()) {
        PHAMETRON_THROW(ClockFileError,
                        "PHAMETRON environment path is not set "
                        "(needed for clock files)");
    }
    const std::string clock_dir = data_root + "/clock";
    for (const std::string& path : list_clk_files(clock_dir)) {
        add_clock_file(path, default_badness_offset);
    }
    PHAMETRON_LOG_DEBUG("clock",
                        "indexed {} clock files ({} extras) from {} + extras",
                        index.files.size(),
                        index.pending_extra_paths.size(),
                        clock_dir);
    index.initialized = true;
    resolve_custom_chains();
}

void resolve_custom_chains()
{
    ChainIndex& index = chain_index();
    if (index.pending_custom_chains.empty()) {
        return;
    }
    auto pending = std::move(index.pending_custom_chains);
    index.pending_custom_chains.clear();
    for (const std::vector<std::string>& tokens : pending) {
        std::vector<std::size_t> indices;
        indices.reserve(tokens.size());
        for (const std::string& token : tokens) {
            const std::string token_base = basename_from_path(token);
            std::size_t found = index.files.size();
            for (std::size_t i = 0; i < index.files.size(); ++i) {
                if (index.files[i]->file_name == token
                    || index.files[i]->file_name == token_base) {
                    found = i;
                    break;
                }
            }
            if (found == index.files.size()) {
                PHAMETRON_THROW(ClockFileError,
                                "Requested clock correction file {} not found!",
                                token);
            }
            indices.push_back(found);
        }
        if (indices.empty()) {
            PHAMETRON_THROW(ClockFileError, "Empty CLK_CORR_CHAIN definition");
        }
        for (std::size_t i = 1; i < indices.size(); ++i) {
            const ClockFile& prev = *index.files[indices[i - 1]];
            const ClockFile& next = *index.files[indices[i]];
            if (normalize_clock_name(prev.clock_to)
                != normalize_clock_name(next.clock_from)) {
                PHAMETRON_THROW(ClockFileError,
                                "Invalid directed clock correction chain: {} ({} -> {}) "
                                "cannot precede {} ({} -> {})",
                                prev.file_name,
                                prev.clock_from,
                                prev.clock_to,
                                next.file_name,
                                next.clock_from,
                                next.clock_to);
            }
        }
        ClockSequence seq;
        seq.file_indices = indices;
        seq.clock_from = index.files[indices.front()]->clock_from;
        seq.clock_to = index.files[indices.back()]->clock_to;
        seq.clock_from_key = normalize_clock_name(seq.clock_from);
        seq.clock_to_key = normalize_clock_name(seq.clock_to);
        double start = 0.0;
        double end = 1.0e6;
        for (std::size_t idx : indices) {
            const ClockFile& file = *index.files[idx];
            if (file.start_mjd > start) {
                start = file.start_mjd;
            }
            if (file.end_mjd < end) {
                end = file.end_mjd;
            }
        }
        seq.start_mjd = start;
        seq.end_mjd = end;
        index.sequences.push_back(std::move(seq));
    }
}

// Dijkstra over clock realizations — port of clkcorr.C buildDirectedPath,
// including the blocked-edge retry loop for MJD coverage.
struct PathResult {
    std::vector<std::size_t> file_indices;
    bool source_present = false;
    bool target_present = false;
    bool reverse_hint = false;
};

PathResult build_directed_path(const std::string& clock_from,
                               const std::string& clock_to,
                               double mjd)
{
    ChainIndex& index = chain_index();
    PathResult result;

    struct Edge {
        int from;
        int to;
        std::size_t file_index;
        float weight;
    };

    std::vector<std::string> node_keys;
    std::unordered_map<std::string, int> node_index;
    std::vector<Edge> edges;

    auto get_node = [&](const std::string& name) {
        const std::string key = normalize_clock_name(name);
        auto it = node_index.find(key);
        if (it != node_index.end()) {
            return it->second;
        }
        const int idx = static_cast<int>(node_keys.size());
        node_keys.push_back(key);
        node_index[key] = idx;
        return idx;
    };

    for (std::size_t i = 0; i < index.files.size(); ++i) {
        const ClockFile& file = *index.files[i];
        Edge edge;
        edge.from = get_node(file.clock_from);
        edge.to = get_node(file.clock_to);
        edge.file_index = i;
        edge.weight = file.badness;
        edges.push_back(edge);
    }

    const std::string from_key = normalize_clock_name(clock_from);
    const std::string to_key = normalize_clock_name(clock_to);
    const auto from_it = node_index.find(from_key);
    const auto to_it = node_index.find(to_key);
    result.source_present = from_it != node_index.end();
    result.target_present = to_it != node_index.end();
    if (!result.source_present || !result.target_present) {
        return result;
    }
    const int source = from_it->second;
    const int target = to_it->second;

    std::vector<std::vector<int>> adjacency(node_keys.size());
    std::vector<std::vector<int>> reverse_adjacency(node_keys.size());
    for (std::size_t i = 0; i < edges.size(); ++i) {
        adjacency[static_cast<std::size_t>(edges[i].from)].push_back(static_cast<int>(i));
        reverse_adjacency[static_cast<std::size_t>(edges[i].to)].push_back(edges[i].from);
    }

    std::vector<char> edge_blocked(edges.size(), 0);
    while (true) {
        std::vector<float> dist(node_keys.size(), FLT_MAX);
        std::vector<char> visited(node_keys.size(), 0);
        std::vector<int> prev_edge(node_keys.size(), -1);
        std::vector<int> prev_node(node_keys.size(), -1);
        dist[static_cast<std::size_t>(source)] = 0.0f;

        while (true) {
            int best_node = -1;
            float best = FLT_MAX;
            for (std::size_t i = 0; i < dist.size(); ++i) {
                if (!visited[i] && dist[i] < best) {
                    best = dist[i];
                    best_node = static_cast<int>(i);
                }
            }
            if (best_node < 0) {
                break;
            }
            visited[static_cast<std::size_t>(best_node)] = 1;
            if (best_node == target) {
                break;
            }
            for (int edge_idx : adjacency[static_cast<std::size_t>(best_node)]) {
                if (edge_blocked[static_cast<std::size_t>(edge_idx)]) {
                    continue;
                }
                const Edge& edge = edges[static_cast<std::size_t>(edge_idx)];
                const float new_dist =
                    dist[static_cast<std::size_t>(best_node)] + edge.weight;
                if (new_dist < dist[static_cast<std::size_t>(edge.to)]) {
                    dist[static_cast<std::size_t>(edge.to)] = new_dist;
                    prev_edge[static_cast<std::size_t>(edge.to)] = edge_idx;
                    prev_node[static_cast<std::size_t>(edge.to)] = best_node;
                }
            }
        }

        if (!visited[static_cast<std::size_t>(target)]) {
            // Reverse-path hint (TEMPO2 logs it; reverse traversal is disabled).
            std::vector<int> stack;
            std::vector<char> seen(node_keys.size(), 0);
            stack.push_back(source);
            seen[static_cast<std::size_t>(source)] = 1;
            while (!stack.empty()) {
                const int v = stack.back();
                stack.pop_back();
                if (v == target) {
                    result.reverse_hint = true;
                    break;
                }
                for (int next : reverse_adjacency[static_cast<std::size_t>(v)]) {
                    if (!seen[static_cast<std::size_t>(next)]) {
                        seen[static_cast<std::size_t>(next)] = 1;
                        stack.push_back(next);
                    }
                }
            }
            return result;
        }

        std::vector<int> candidate_edges;
        for (int v = target; v != source; v = prev_node[static_cast<std::size_t>(v)]) {
            if (v < 0 || prev_edge[static_cast<std::size_t>(v)] < 0) {
                candidate_edges.clear();
                break;
            }
            candidate_edges.push_back(prev_edge[static_cast<std::size_t>(v)]);
        }
        std::reverse(candidate_edges.begin(), candidate_edges.end());
        if (candidate_edges.empty()) {
            return result;
        }

        bool all_cover = true;
        for (int edge_idx : candidate_edges) {
            const ClockFile& file =
                *chain_index()
                     .files[edges[static_cast<std::size_t>(edge_idx)].file_index];
            if (file.start_mjd > mjd || file.end_mjd < mjd) {
                edge_blocked[static_cast<std::size_t>(edge_idx)] = 1;
                all_cover = false;
            }
        }
        if (all_cover) {
            for (int edge_idx : candidate_edges) {
                result.file_indices.push_back(
                    edges[static_cast<std::size_t>(edge_idx)].file_index);
            }
            return result;
        }
    }
}

const ClockSequence* find_custom_sequence(const std::string& clock_from,
                                          const std::string& clock_to,
                                          double mjd)
{
    const ChainIndex& index = chain_index();
    const std::string from_key = normalize_clock_name(clock_from);
    const std::string to_key = normalize_clock_name(clock_to);
    for (const ClockSequence& seq : index.sequences) {
        if (seq.clock_from_key == from_key && seq.clock_to_key == to_key
            && seq.start_mjd <= mjd && seq.end_mjd >= mjd) {
            return &seq;
        }
    }
    return nullptr;
}

} // namespace

ClockCorrectionResult compute_clock_corrections(const std::string& clock_from,
                                                const std::string& clock_to,
                                                MJD sat_days,
                                                bool site_fallback_utc)
{
    ensure_index_initialized();
    ChainIndex& index = chain_index();

    std::string from_clock = clock_from;
    std::string target_clock = clock_to;
    if (from_clock.empty()) {
        PHAMETRON_THROW(ClockFileError, "site clock name is empty");
    }
    if (normalize_clock_name(from_clock) == normalize_clock_name(target_clock)) {
        return ClockCorrectionResult{}; // site clock already the target
    }

    const double mjd = static_cast<double>(sat_days.days);
    PathResult path;
    if (const ClockSequence* custom =
            find_custom_sequence(from_clock, target_clock, mjd)) {
        path.file_indices = custom->file_indices;
        path.source_present = true;
        path.target_present = true;
    } else {
        path = build_directed_path(from_clock, target_clock, mjd);
    }
    if (path.file_indices.empty() && site_fallback_utc) {
        // TEMPO2 CLK4: fall back to assuming the site clock is plain UTC.
        PHAMETRON_LOG_WARN("clock",
                           "no chain from '{}'; trying assuming UTC = '{}'",
                           from_clock,
                           from_clock);
        from_clock = "UTC";
        if (normalize_clock_name(from_clock) == normalize_clock_name(target_clock)) {
            return ClockCorrectionResult{};
        }
        if (const ClockSequence* custom =
                find_custom_sequence(from_clock, target_clock, mjd)) {
            path.file_indices = custom->file_indices;
            path.source_present = true;
            path.target_present = true;
        } else {
            path = build_directed_path(from_clock, target_clock, mjd);
        }
    }
    if (path.file_indices.empty()) {
        PHAMETRON_THROW(ClockFileError,
                        "no directed clock corrections from '{}' to '{}' for MJD {}{}",
                        from_clock,
                        target_clock,
                        mjd,
                        path.reverse_hint ? " (reverse path exists but reverse traversal "
                                            "is disabled)"
                                          : "");
    }

    // Walk the chain (TEMPO2 fillCorrectionsFromSequence): each step reads
    // its file at sat + accumulated/86400 — the accumulated correction feeds
    // back into the next file's argument.
    ClockCorrectionResult out;
    std::string current_clock = from_clock;
    for (std::size_t idx : path.file_indices) {
        const ClockFile& file = *index.files[idx];
        if (normalize_clock_name(current_clock)
            != normalize_clock_name(file.clock_from)) {
            PHAMETRON_THROW(
                ClockFileError,
                "broken clock chain: expected '{}' but file '{}' starts from '{}'",
                current_clock,
                file.file_name,
                file.clock_from);
        }
        const double step = file.table.get_value(static_cast<double>(sat_days.days)
                                                 + out.total_seconds / 86400.0);
        out.steps.push_back({ step, file.clock_to });
        out.total_seconds += step;
        current_clock = file.clock_to;
    }
    if (normalize_clock_name(current_clock) != normalize_clock_name(target_clock)) {
        PHAMETRON_THROW(ClockFileError,
                        "clock chain ended at '{}' instead of '{}'",
                        current_clock,
                        target_clock);
    }
    PHAMETRON_LOG_DEBUG("clock",
                        "chain {} -> {}: {} steps, {} s total",
                        clock_from,
                        clock_to,
                        out.steps.size(),
                        out.total_seconds);
    return out;
}

void define_clock_correction_sequence(const std::vector<std::string>& tokens)
{
    ChainIndex& index = chain_index();
    if (index.initialized) {
        index.pending_custom_chains.push_back(tokens);
        resolve_custom_chains();
    } else {
        index.pending_custom_chains.push_back(tokens);
    }
}

void define_clock_correction_sequence(const std::string& file_list)
{
    std::vector<std::string> tokens;
    std::string current;
    for (char c : file_list) {
        if (std::isspace(static_cast<unsigned char>(c)) != 0) {
            if (!current.empty()) {
                tokens.push_back(current);
                current.clear();
            }
        } else {
            current.push_back(c);
        }
    }
    if (!current.empty()) {
        tokens.push_back(current);
    }
    if (tokens.empty()) {
        PHAMETRON_THROW(ClockFileError, "Empty CLK_CORR_CHAIN definition");
    }
    define_clock_correction_sequence(tokens);
}

void add_clock_search_path(const std::string& directory)
{
    if (directory.empty()) {
        return;
    }
    ChainIndex& index = chain_index();
    if (std::find(index.pending_extra_paths.begin(),
                  index.pending_extra_paths.end(),
                  directory)
        == index.pending_extra_paths.end()) {
        index.pending_extra_paths.push_back(directory);
    }
}

} // namespace phametron
