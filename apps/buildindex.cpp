#include "construction.h"

#include <chrono>
#include <cstddef>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>

#if defined(_WIN32)
#include <psapi.h>
#include <windows.h>
#else
#include <sys/resource.h>
#endif

namespace {

unsigned CurrentTimeSeed() {
    return static_cast<unsigned>(
        std::chrono::high_resolution_clock::now().time_since_epoch().count());
}

struct Options {
    std::string data_path;
    std::string index_file;
    int M = 0;
    int ef_construction = 0;
    int threads = 0;
    float alpha = 0.1f;
    int M_min = 8;
    int ways = 2;
    bool use_base_layer = false;
    unsigned seed = CurrentTimeSeed();
};

void PrintUsage(const char *program) {
    std::cout
        << "Usage: " << program << " [options]\n\n"
        << "Required:\n"
        << "  --data_path PATH          Input vectors in UPRG .bin format\n"
        << "  --index_file PATH         Output index file\n"
        << "  --M INT                   Maximum graph degree\n"
        << "  --ef_construction INT     Construction candidate-list size\n"
        << "  --threads INT             Construction worker count\n\n"
        << "Optional:\n"
        << "  --M_min INT               Minimum dynamic degree (default: 8)\n"
        << "  --alpha FLOAT             Dynamic degree coefficient (default: 0.1)\n"
        << "  --ways INT                Segment-tree fanout (default: 2)\n"
        << "  --seed UINT               Construction seed (default: current time)\n"
        << "  --base_layer              Enable base-layer construction\n"
        << "  -h, --help                Show this help\n";
}

std::string Require(
    const std::unordered_map<std::string, std::string> &values,
    const std::string &name) {
    const auto found = values.find(name);
    if (found == values.end())
        throw std::runtime_error("missing required option " + name);
    return found->second;
}

Options ParseOptions(int argc, char **argv) {
    std::unordered_map<std::string, std::string> values;
    std::unordered_set<std::string> flags;

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            PrintUsage(argv[0]);
            std::exit(0);
        }
        if (arg == "--base_layer") {
            flags.insert(arg);
            continue;
        }
        if (arg.rfind("--", 0) != 0)
            throw std::runtime_error("unexpected argument " + arg);
        if (i + 1 >= argc)
            throw std::runtime_error("missing value for " + arg);
        values[arg] = argv[++i];
    }

    const std::unordered_set<std::string> known = {
        "--data_path", "--index_file", "--M", "--ef_construction",
        "--threads", "--M_min", "--alpha", "--ways", "--seed"};
    for (const auto &item : values) {
        if (!known.count(item.first))
            throw std::runtime_error("unknown option " + item.first);
    }

    Options options;
    options.data_path = Require(values, "--data_path");
    options.index_file = Require(values, "--index_file");
    options.M = std::stoi(Require(values, "--M"));
    options.ef_construction =
        std::stoi(Require(values, "--ef_construction"));
    options.threads = std::stoi(Require(values, "--threads"));
    if (values.count("--M_min"))
        options.M_min = std::stoi(values.at("--M_min"));
    if (values.count("--alpha"))
        options.alpha = std::stof(values.at("--alpha"));
    if (values.count("--ways"))
        options.ways = std::stoi(values.at("--ways"));
    if (values.count("--seed"))
        options.seed = static_cast<unsigned>(std::stoul(values.at("--seed")));
    options.use_base_layer = flags.count("--base_layer");

    if (options.M <= 0)
        throw std::runtime_error("--M must be positive");
    if (options.ef_construction <= 0)
        throw std::runtime_error("--ef_construction must be positive");
    if (options.threads <= 0)
        throw std::runtime_error("--threads must be positive");
    if (options.M_min <= 0)
        throw std::runtime_error("--M_min must be positive");
    if (options.M_min > options.M)
        throw std::runtime_error("--M_min must not exceed --M");
    if (options.alpha < 0)
        throw std::runtime_error("--alpha must be non-negative");
    if (options.ways < 2)
        throw std::runtime_error("--ways must be at least 2");
    return options;
}

std::size_t GetPeakRSSBytes() {
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS counters;
    if (GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters)))
        return static_cast<std::size_t>(counters.PeakWorkingSetSize);
    return 0;
#else
    struct rusage usage {};
    if (getrusage(RUSAGE_SELF, &usage) != 0)
        return 0;
#if defined(__APPLE__) && defined(__MACH__)
    return static_cast<std::size_t>(usage.ru_maxrss);
#else
    return static_cast<std::size_t>(usage.ru_maxrss) * 1024;
#endif
#endif
}

}  // namespace

int main(int argc, char **argv) {
    try {
        const Options options = ParseOptions(argc, argv);

        UPRG::DataLoader storage;
        storage.LoadData(options.data_path);
        UPRG::UPRG_Build<float> index(
            &storage, options.M, options.ef_construction, options.alpha,
            options.M_min, options.ways);
        index.max_threads = options.threads;
        index.use_base_layer = options.use_base_layer;
        index.build_seed = options.seed;
        std::cout << "Build seed: " << options.seed << '\n';
        index.buildandsave(options.index_file);

        const std::size_t peak_bytes = GetPeakRSSBytes();
        if (peak_bytes > 0) {
            const double peak_gib =
                static_cast<double>(peak_bytes) / (1024.0 * 1024.0 * 1024.0);
            std::cout << "Peak RSS: " << std::fixed << std::setprecision(3)
                      << peak_gib << " GiB\n";
        }
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "error: " << error.what() << "\n"
                  << "Run with --help for usage.\n";
        return 1;
    }
}
