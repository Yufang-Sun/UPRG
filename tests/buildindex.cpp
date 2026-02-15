#include "construction.h"
#include <cstddef>
#include <iomanip>

#if defined(_WIN32)
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

static size_t GetPeakRSSBytes()
{
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS counters;
    if (GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters)))
        return static_cast<size_t>(counters.PeakWorkingSetSize);
    return 0;
#else
    struct rusage usage;
    if (getrusage(RUSAGE_SELF, &usage) != 0)
        return 0;
#if defined(__APPLE__) && defined(__MACH__)
    return static_cast<size_t>(usage.ru_maxrss);
#else
    return static_cast<size_t>(usage.ru_maxrss) * 1024;
#endif
#endif
}

std::unordered_map<std::string, std::string> paths;

int M;
int ef_construction;
int threads;
float alpha = 0;
int M_min;       
int split_ways = 2;

int main(int argc, char **argv)
{
    for (int i = 0; i < argc; i++)
    {
        std::string arg = argv[i];
        if (arg == "--data_path")
            paths["data_vector"] = argv[i + 1];
        if (arg == "--index_file")
            paths["index_save"] = argv[i + 1];
        if (arg == "--M")
            M = std::stoi(argv[i + 1]);
        if (arg == "--alpha")
            alpha = std::stof(argv[i + 1]);
        if (arg == "--M_min")
            M_min = std::stoi(argv[i + 1]);
        if (arg == "--ef_construction")
            ef_construction = std::stoi(argv[i + 1]);
        if (arg == "--threads")
            threads = std::stoi(argv[i + 1]);
        if (arg == "--ways")
            split_ways = std::stoi(argv[i + 1]);
    }

    if (paths["data_vector"] == "")
        throw Exception("data path is empty");
    if (paths["index_save"] == "")
        throw Exception("index path is empty");
    if (M <= 0)
        throw Exception("M should be a positive integer");
    if (ef_construction <= 0)
        throw Exception("ef_construction should be a positive integer");
    if (threads <= 0)
        throw Exception("threads should be a positive integer");
    if (alpha < 0)
        throw Exception("alpha should be non-negative");
    if (M_min <= 0)
        throw Exception("M_min should be a positive integer");
    if (split_ways < 2)
        throw Exception("ways should be >= 2");

    UPRG::DataLoader storage;
    storage.LoadData(paths["data_vector"]);
    UPRG::iRangeGraph_Build<float> index(&storage, M, ef_construction, alpha, M_min, split_ways);
    index.max_threads = threads;
    index.buildandsave(paths["index_save"]);

    const size_t peak_bytes = GetPeakRSSBytes();
    if (peak_bytes > 0)
    {
        const double peak_gb = static_cast<double>(peak_bytes) / (1024.0 * 1024.0 * 1024.0);
        std::cout << "Peak RSS: " << std::fixed << std::setprecision(3) << peak_gb << " GB" << std::endl;
    }
}
