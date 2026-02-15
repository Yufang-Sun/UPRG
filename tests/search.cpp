#include "UPRG_search.h"

std::unordered_map<std::string, std::string> paths;

const int query_K = 10;
int M;
int M_min = 8;          
float alpha = 0.10f;    

void Generate(UPRG::DataLoader &storage)
{
    storage.LoadData(paths["data_vector"]);
    UPRG::QueryGenerator generator(storage.data_nb, storage.query_nb);
    
    storage.LoadQueryRange(paths["range_saveprefix"]);
    
}

void init()
{
    
    paths["data_vector"] = "";
    paths["query_vector"] = "";
    
    paths["range_saveprefix"] = "";
    
    paths["groundtruth_saveprefix"] = "";
    
    paths["index"] = "";
    
    paths["result_saveprefix"] = "";
    
}

int main(int argc, char **argv)
{
    

    for (int i = 0; i < argc; i++)
    {
        std::string arg = argv[i];
        if (arg == "--data_path")
            paths["data_vector"] = argv[i + 1];
        if (arg == "--query_path")
            paths["query_vector"] = argv[i + 1];
        if (arg == "--range_saveprefix")
            paths["range_saveprefix"] = argv[i + 1];
        if (arg == "--groundtruth_saveprefix")
            paths["groundtruth_saveprefix"] = argv[i + 1];
        if (arg == "--index_file")
            paths["index"] = argv[i + 1];
        if (arg == "--result_saveprefix")
            paths["result_saveprefix"] = argv[i + 1];
        if (arg == "--M")
            M = std::stoi(argv[i + 1]);
        if (arg == "--M_min")
            M_min = std::stoi(argv[i + 1]);
        if (arg == "--alpha")
            alpha = std::stof(argv[i + 1]);
    }

    if (argc != 19)  
        throw Exception("please check input parameters");

    UPRG::DataLoader storage;
    storage.query_K = query_K;
    storage.LoadQuery(paths["query_vector"]);
    
   
    Generate(storage);

    storage.LoadQueryRange(paths["range_saveprefix"]);
    storage.LoadGroundtruth(paths["groundtruth_saveprefix"]);

    UPRG::UPRG_Search<float> index(paths["data_vector"], paths["index"], &storage, M);
    
    std::vector<int> SearchEF = {500,480,400,320,280,240,200,160,150,140,130,120,110,100,90,80,70,60, 55,52, 49, 46, 43, 40,37,34,31,28, 25, 22, 19, 16, 13,10};
    
    
    index.search(SearchEF, paths["result_saveprefix"], M, M_min, alpha);
}