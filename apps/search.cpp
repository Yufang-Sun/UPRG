#include "UPRG_search.h"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {

const std::vector<int> kDefaultEfList = {
    1000, 800, 700, 600, 500, 400, 320, 280, 240, 200, 160, 150, 140,
    130,  120, 110, 100, 90,  80,  70,  60,  55,  52,  49,  46,  43,
    40,   37,  34,  31,  28,  25,  22,  19,  16,  13,  10};

struct Options {
    std::string data_path;
    std::string query_path;
    std::string range_prefix;
    std::string groundtruth_prefix;
    std::string index_file;
    std::string result_prefix;
    int M = 0;
    int M_min = 8;
    float alpha = 0.1f;
    std::vector<int> suffixes;
    std::vector<int> ef_list = kDefaultEfList;
    bool generate_groundtruth = false;
    int entry_points = 3;
    bool reuse_visited = true;
    float query_m_scale = 1.0f;
    bool strict_edge_budget = false;
};

void PrintUsage(const char *program) {
    std::cout
        << "Usage: " << program << " [options]\n\n"
        << "Required:\n"
        << "  --data_path PATH              Indexed vectors\n"
        << "  --query_path PATH             Query vectors\n"
        << "  --range_saveprefix PREFIX     Range-file prefix\n"
        << "  --groundtruth_saveprefix PFX  Ground-truth-file prefix\n"
        << "  --index_file PATH             UPRG index\n"
        << "  --result_saveprefix PREFIX    Output CSV prefix\n"
        << "  --M INT                       M used to build the index\n\n"
        << "Optional:\n"
        << "  --M_min INT                   Minimum query degree (default: 8)\n"
        << "  --alpha FLOAT                 Query degree coefficient (default: 0.1)\n"
        << "  --suffixes LIST               Comma-separated range suffixes\n"
        << "  --ef_list LIST                Comma-separated ef values\n"
        << "  --strict_edge_budget          Count all inspected in-range edges\n"
        << "  --generate_groundtruth        Compute exact top-10 before search\n"
        << "  -h, --help                    Show this help\n";
}

std::vector<int> ParseIntegerList(const std::string &value,
                                  const std::string &option) {
    std::vector<int> parsed;
    std::stringstream stream(value);
    std::string item;
    while (std::getline(stream, item, ',')) {
        if (!item.empty())
            parsed.push_back(std::stoi(item));
    }
    if (parsed.empty())
        throw std::runtime_error(option + " must contain at least one integer");
    for (int number : parsed) {
        if (number < 0 || (option == "--ef_list" && number == 0))
            throw std::runtime_error(option + " contains an invalid value");
    }
    return parsed;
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
        if (arg == "--generate_groundtruth" ||
            arg == "--strict_edge_budget") {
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
        "--data_path",          "--query_path",
        "--range_saveprefix",  "--groundtruth_saveprefix",
        "--index_file",        "--result_saveprefix",
        "--M",                 "--M_min",
        "--alpha",             "--suffixes",
        "--ef_list"};
    for (const auto &item : values) {
        if (!known.count(item.first))
            throw std::runtime_error("unknown option " + item.first);
    }

    Options options;
    options.data_path = Require(values, "--data_path");
    options.query_path = Require(values, "--query_path");
    options.range_prefix = Require(values, "--range_saveprefix");
    options.groundtruth_prefix =
        Require(values, "--groundtruth_saveprefix");
    options.index_file = Require(values, "--index_file");
    options.result_prefix = Require(values, "--result_saveprefix");
    options.M = std::stoi(Require(values, "--M"));
    if (values.count("--M_min"))
        options.M_min = std::stoi(values.at("--M_min"));
    if (values.count("--alpha"))
        options.alpha = std::stof(values.at("--alpha"));
    if (values.count("--suffixes"))
        options.suffixes =
            ParseIntegerList(values.at("--suffixes"), "--suffixes");
    if (values.count("--ef_list"))
        options.ef_list =
            ParseIntegerList(values.at("--ef_list"), "--ef_list");
    options.generate_groundtruth = flags.count("--generate_groundtruth");
    options.strict_edge_budget = flags.count("--strict_edge_budget");

    if (options.M <= 0)
        throw std::runtime_error("--M must be positive");
    if (options.M_min <= 0 || options.M_min > options.M)
        throw std::runtime_error("--M_min must be in [1, M]");
    if (options.alpha < 0)
        throw std::runtime_error("--alpha must be non-negative");
    return options;
}

std::pair<int, int> ReadVectorShape(const std::string &filename) {
    std::ifstream input(filename, std::ios::binary);
    if (!input)
        throw std::runtime_error("cannot open " + filename);
    int count = 0;
    int dimension = 0;
    input.read(reinterpret_cast<char *>(&count), sizeof(count));
    input.read(reinterpret_cast<char *>(&dimension), sizeof(dimension));
    if (!input || count <= 0 || dimension <= 0)
        throw std::runtime_error("invalid vector header in " + filename);
    return {count, dimension};
}

}  // namespace

int main(int argc, char **argv) {
    try {
        const Options options = ParseOptions(argc, argv);

        UPRG::DataLoader storage;
        storage.query_K = 10;
        storage.LoadQuery(options.query_path);
        const auto data_shape = ReadVectorShape(options.data_path);
        storage.data_nb = data_shape.first;
        if (storage.Dim != data_shape.second)
            throw std::runtime_error("data/query dimension mismatch");

        storage.LoadQueryRange(options.range_prefix, options.suffixes);
        if (options.generate_groundtruth) {
            storage.LoadData(options.data_path);
            UPRG::QueryGenerator generator(storage.data_nb,
                                                   storage.query_nb);
            generator.GenerateGroundtruth(options.groundtruth_prefix, storage);
            std::vector<float>().swap(storage.data_points);
        }
        storage.LoadGroundtruth(options.groundtruth_prefix);

        UPRG::UPRG_Search<float> index(
            options.data_path, options.index_file, &storage, options.M);
        if (index.max_elements_ != static_cast<std::size_t>(storage.data_nb))
            throw std::runtime_error("data/index count mismatch");
        if (index.dim_ != static_cast<std::size_t>(storage.Dim))
            throw std::runtime_error("data/index dimension mismatch");

        std::vector<int> ef_list = options.ef_list;
        index.search(ef_list, options.result_prefix, options.M, options.M_min,
                     options.alpha, options.entry_points,
                     options.reuse_visited, options.query_m_scale,
                     options.strict_edge_budget);
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "error: " << error.what() << "\n"
                  << "Run with --help for usage.\n";
        return 1;
    }
}
