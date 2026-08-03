#include "UPRG_search.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace {

struct Options {
    std::string data_path;
    std::string query_path;
    std::string range_prefix;
    std::string groundtruth_prefix;
    std::string index_file;
    std::string output_file;
    int M = 64;
    int M_min = 16;
    float alpha = 0.1f;
    int suffix = 2;
    int ef = 500;
    int entry_points = 3;
    float query_m_scale = 1.0f;
    double norm_threshold = 3.18992439868575;
    bool strict_edge_budget = false;
    bool reuse_visited = true;
};

void PrintUsage(const char *program) {
    std::cout
        << "Usage: " << program << " [options]\n\n"
        << "Required:\n"
        << "  --data_path PATH\n"
        << "  --query_path PATH\n"
        << "  --range_saveprefix PREFIX\n"
        << "  --groundtruth_saveprefix PREFIX\n"
        << "  --index_file PATH\n\n"
        << "Optional:\n"
        << "  --output_file PATH\n"
        << "  --M INT                    (default: 64)\n"
        << "  --M_min INT                (default: 16)\n"
        << "  --alpha FLOAT              (default: 0.1)\n"
        << "  --suffix INT               (default: 2)\n"
        << "  --ef INT                   (default: 500)\n"
        << "  --norm_threshold FLOAT\n"
        << "  --strict_edge_budget\n"
        << "  -h, --help\n";
}

std::string Require(const std::unordered_map<std::string, std::string> &values,
                    const std::string &key) {
    auto it = values.find(key);
    if (it == values.end())
        throw std::runtime_error("missing required argument " + key);
    return it->second;
}

Options ParseOptions(int argc, char **argv) {
    std::unordered_map<std::string, std::string> values;
    std::set<std::string> flags;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            PrintUsage(argv[0]);
            std::exit(0);
        }
        if (arg == "--strict_edge_budget") {
            flags.insert(arg);
            continue;
        }
        if (arg.rfind("--", 0) != 0 || i + 1 >= argc)
            throw std::runtime_error("invalid argument " + arg);
        values[arg] = argv[++i];
    }

    const std::set<std::string> known = {
        "--data_path", "--query_path", "--range_saveprefix",
        "--groundtruth_saveprefix", "--index_file", "--output_file",
        "--M", "--M_min", "--alpha", "--suffix", "--ef",
        "--norm_threshold"};
    for (const auto &item : values) {
        if (!known.count(item.first))
            throw std::runtime_error("unknown option " + item.first);
    }

    Options options;
    options.data_path = Require(values, "--data_path");
    options.query_path = Require(values, "--query_path");
    options.range_prefix = Require(values, "--range_saveprefix");
    options.groundtruth_prefix = Require(values, "--groundtruth_saveprefix");
    options.index_file = Require(values, "--index_file");
    if (values.count("--output_file"))
        options.output_file = values.at("--output_file");
    if (values.count("--M"))
        options.M = std::stoi(values.at("--M"));
    if (values.count("--M_min"))
        options.M_min = std::stoi(values.at("--M_min"));
    if (values.count("--alpha"))
        options.alpha = std::stof(values.at("--alpha"));
    if (values.count("--suffix"))
        options.suffix = std::stoi(values.at("--suffix"));
    if (values.count("--ef"))
        options.ef = std::stoi(values.at("--ef"));
    if (values.count("--norm_threshold"))
        options.norm_threshold = std::stod(values.at("--norm_threshold"));
    options.strict_edge_budget = flags.count("--strict_edge_budget") != 0;
    if (options.M <= 0)
        throw std::runtime_error("--M must be positive");
    if (options.M_min <= 0 || options.M_min > options.M)
        throw std::runtime_error("--M_min must be in [1, M]");
    if (options.alpha < 0 || options.suffix < 0 || options.ef <= 0 ||
        options.norm_threshold < 0)
        throw std::runtime_error("invalid numeric option");
    return options;
}

std::pair<int, int> ReadShape(const std::string &path) {
    std::ifstream input(path, std::ios::binary);
    if (!input)
        throw std::runtime_error("cannot open " + path);
    int count = 0;
    int dim = 0;
    input.read(reinterpret_cast<char *>(&count), sizeof(count));
    input.read(reinterpret_cast<char *>(&dim), sizeof(dim));
    if (!input || count <= 0 || dim <= 0)
        throw std::runtime_error("invalid vector header in " + path);
    return {count, dim};
}

void Emit(std::ostream &out, const Options &options, int data_count,
          int query_count, int query_layer_min, int query_layer_max,
          int edge_limit_min, int edge_limit_max, int low_count,
          int low_hits, int other_count, int other_hits,
          std::size_t min_returned, std::size_t max_returned,
          double elapsed_seconds, double average_dco, double average_hops) {
    const int total_hits = low_hits + other_hits;
    const int total_count = low_count + other_count;
    const auto recall = [](int hits, int count) {
        return count == 0 ? 0.0 : static_cast<double>(hits) / (count * 10);
    };
    out << std::setprecision(12);
    out << "METHOD=UPRG\n";
    out << "INDEX=" << options.index_file << "\n";
    out << "DATA_COUNT=" << data_count << "\n";
    out << "QUERY_COUNT=" << query_count << "\n";
    out << "SUFFIX=" << options.suffix << "\n";
    out << "EF=" << options.ef << "\n";
    out << "K=10\n";
    out << "M=" << options.M << "\n";
    out << "M_MIN=" << options.M_min << "\n";
    out << "ALPHA=" << options.alpha << "\n";
    out << "ENTRY_POINTS=" << options.entry_points << "\n";
    out << "QUERY_M_SCALE=" << options.query_m_scale << "\n";
    out << "STRICT_EDGE_BUDGET=" << options.strict_edge_budget << "\n";
    out << "REUSE_VISITED=" << options.reuse_visited << "\n";
    out << "NORM_THRESHOLD=" << options.norm_threshold << "\n";
    out << "QUERY_LAYER_MIN=" << query_layer_min << "\n";
    out << "QUERY_LAYER_MAX=" << query_layer_max << "\n";
    out << "EDGE_LIMIT_MIN=" << edge_limit_min << "\n";
    out << "EDGE_LIMIT_MAX=" << edge_limit_max << "\n";
    out << "RETURNED_MIN=" << min_returned << "\n";
    out << "RETURNED_MAX=" << max_returned << "\n";
    out << "LOW_QUERIES=" << low_count << "\n";
    out << "LOW_HITS=" << low_hits << "\n";
    out << "LOW_DENOM=" << low_count * 10 << "\n";
    out << "LOW_RECALL=" << recall(low_hits, low_count) << "\n";
    out << "OTHER_QUERIES=" << other_count << "\n";
    out << "OTHER_HITS=" << other_hits << "\n";
    out << "OTHER_DENOM=" << other_count * 10 << "\n";
    out << "OTHER_RECALL=" << recall(other_hits, other_count) << "\n";
    out << "TOTAL_HITS=" << total_hits << "\n";
    out << "TOTAL_DENOM=" << total_count * 10 << "\n";
    out << "TOTAL_RECALL=" << recall(total_hits, total_count) << "\n";
    out << "QUERY_SECONDS=" << elapsed_seconds << "\n";
    out << "QPS=" << query_count / elapsed_seconds << "\n";
    out << "AVERAGE_DCO=" << average_dco << "\n";
    out << "AVERAGE_HOPS=" << average_hops << "\n";
}

}  // namespace

int main(int argc, char **argv) {
    try {
        const Options options = ParseOptions(argc, argv);
        const auto data_shape = ReadShape(options.data_path);

        UPRG::DataLoader storage;
        storage.query_K = 10;
        storage.LoadQuery(options.query_path);
        storage.LoadQueryRange(options.range_prefix, {options.suffix});
        storage.LoadGroundtruth(options.groundtruth_prefix);

        // The standard search path leaves data_nb uninitialized. Set it from
        // the data-file header so query-layer selection is deterministic.
        storage.data_nb = data_shape.first;
        if (storage.Dim != data_shape.second)
            throw std::runtime_error("data/query dimension mismatch");

        UPRG::UPRG_Search<float> index(
            options.data_path, options.index_file, &storage, options.M);
        if (static_cast<int>(index.max_elements_) != storage.data_nb)
            throw std::runtime_error("data/index count mismatch");

        index.metric_distance_computations = 0;
        index.metric_hops = 0;
        int low_count = 0;
        int other_count = 0;
        int low_hits = 0;
        int other_hits = 0;
        int query_layer_min = 10;
        int query_layer_max = 1;
        int edge_limit_min = options.M;
        int edge_limit_max = 0;
        std::size_t min_returned = 10;
        std::size_t max_returned = 0;

        const auto started = std::chrono::steady_clock::now();
        const auto &ranges = storage.query_range.at(options.suffix);
        const auto &groundtruth = storage.groundtruth.at(options.suffix);
        for (int i = 0; i < storage.query_nb; ++i) {
            const auto &query = storage.query_points[i];
            double squared_norm = 0.0;
            for (float value : query)
                squared_norm += static_cast<double>(value) * value;
            const bool low = std::sqrt(squared_norm) < options.norm_threshold;
            if (low)
                ++low_count;
            else
                ++other_count;

            const int ql = ranges[i].first;
            const int qr = ranges[i].second;
            const float range_percentage =
                static_cast<float>(qr - ql + 1) / storage.data_nb;
            int query_layer = 1;
            while (query_layer < 10) {
                const float threshold = 0.75f * std::pow(0.5f, query_layer);
                if (range_percentage >= threshold)
                    break;
                ++query_layer;
            }
            const int edge_limit = std::max(
                static_cast<int>(options.M / (1 + options.alpha * query_layer) *
                                 options.query_m_scale),
                options.M_min);
            query_layer_min = std::min(query_layer_min, query_layer);
            query_layer_max = std::max(query_layer_max, query_layer);
            edge_limit_min = std::min(edge_limit_min, edge_limit);
            edge_limit_max = std::max(edge_limit_max, edge_limit);

            auto result = index.TopDown_nodeentries_search(
                query.data(), options.ef, storage.query_K, ql, qr, edge_limit,
                options.entry_points, options.reuse_visited,
                options.strict_edge_budget);
            min_returned = std::min(min_returned, result.size());
            max_returned = std::max(max_returned, result.size());

            std::set<int> unique_results;
            int hits = 0;
            while (!result.empty()) {
                const int result_id = result.top().second;
                result.pop();
                if (!unique_results.insert(result_id).second)
                    throw std::runtime_error("duplicate result ID");
                if (std::find(groundtruth[i].begin(), groundtruth[i].end(),
                              result_id) != groundtruth[i].end())
                    ++hits;
            }
            if (low)
                low_hits += hits;
            else
                other_hits += hits;
        }
        const double elapsed_seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - started)
                .count();
        const double average_dco =
            static_cast<double>(index.metric_distance_computations) / storage.query_nb;
        const double average_hops =
            static_cast<double>(index.metric_hops) / storage.query_nb;

        Emit(std::cout, options, storage.data_nb, storage.query_nb,
             query_layer_min, query_layer_max, edge_limit_min, edge_limit_max,
             low_count, low_hits, other_count, other_hits, min_returned,
             max_returned, elapsed_seconds, average_dco, average_hops);
        if (!options.output_file.empty()) {
            CheckPath(options.output_file);
            std::ofstream output(options.output_file);
            if (!output)
                throw std::runtime_error("cannot open " + options.output_file);
            Emit(output, options, storage.data_nb, storage.query_nb,
                 query_layer_min, query_layer_max, edge_limit_min,
                 edge_limit_max, low_count, low_hits, other_count, other_hits,
                 min_returned, max_returned, elapsed_seconds, average_dco,
                 average_hops);
        }
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "ERROR=" << error.what() << std::endl;
        return 1;
    }
}
