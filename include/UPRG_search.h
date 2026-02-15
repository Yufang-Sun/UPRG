#pragma once

#include <vector>
#include "utils.h"
#include "searcher.hpp"
#include "memory.hpp"
#include <bitset>
#include <algorithm>
namespace UPRG
{
    template <typename dist_t>
    class UPRG_Search
    {
    public:
        DataLoader *storage;
        SegmentTree *tree;
        size_t max_elements_{0};
        size_t dim_{0};
        size_t M_out{0};
        size_t ef_construction{0};

        size_t size_data_per_element_{0};
        size_t size_links_per_element_{0};
        size_t data_size_{0};

        size_t size_links_per_layer_{0};
        size_t offsetData_{0};

        char *data_memory_{nullptr};

        hnswlib::L2Space *space;
        hnswlib::DISTFUNC<dist_t> fstdistfunc_;
        void *dist_func_param_{nullptr};

        size_t metric_distance_computations{0};
        size_t metric_hops{0};

        int prefetch_lines{0};

        
        std::vector<std::vector<int>> neighbors_;


        
        
        
        
        
        
        
        
        
        

        
        

        

        

        
        
        
        

        
        
        
        
        
        

        
        
        

        
        
        
        
        
        
        
        
        
        
        
        
        
        
        

        
        
        
        

        
        
        
        

        
        UPRG_Search(std::string vectorfilename, std::string edgefilename, DataLoader *store, int M) : storage(store)
        {
            std::ifstream vectorfile(vectorfilename, std::ios::in | std::ios::binary);
            if (!vectorfile.is_open())
                throw Exception("cannot open " + vectorfilename);
            std::ifstream edgefile(edgefilename, std::ios::in | std::ios::binary);
            if (!edgefile.is_open())
                throw Exception("cannot open " + edgefilename);

            vectorfile.read((char *)&max_elements_, sizeof(int));
            vectorfile.read((char *)&dim_, sizeof(int));

            space = new hnswlib::L2Space(dim_);
            fstdistfunc_ = space->get_dist_func();
            dist_func_param_ = space->get_dist_func_param();
            M_out = M;

            data_size_ = (dim_ + 7) / 8 * 8 * sizeof(float); 
            size_data_per_element_ = data_size_;    

            data_memory_ = (char *)memory::align_mm<1 << 21>(max_elements_ * size_data_per_element_);
            
            
            std:: cout << " size_data_per_element_: "<< size_data_per_element_<< std::endl;
            
            if (data_memory_ == nullptr)
                throw std::runtime_error("Not enough memory");


    
for (int pid = 0; pid < max_elements_; pid++)
{
    char *data = getDataByInternalId(pid);
    vectorfile.read(data, dim_ * sizeof(float));
}


    
    neighbors_.resize(max_elements_); 
    for (int pid = 0; pid < max_elements_; pid++)
    {
        int size;
        edgefile.read((char *)&size, sizeof(int)); 
        neighbors_[pid].resize(size);
        for (int i = 0; i < size; i++)
        {
            int neighborId;
            edgefile.read((char *)&neighborId, sizeof(int)); 
            neighbors_[pid][i] = neighborId;

        }
    }

            edgefile.close();
            vectorfile.close();
            std::cout << "load new index finished ..." << std::endl;
        }

        ~UPRG_Search()
        {
            free(data_memory_);
            data_memory_ = nullptr;
        }

        inline char *getDataByInternalId(tableint internal_id) const
        {
            return (data_memory_ + internal_id * size_data_per_element_ + offsetData_);
        }

        linklistsizeint *get_linklist(tableint internal_id, int layer) const
        {
            return (linklistsizeint *)(data_memory_ + internal_id * size_data_per_element_ + layer * size_links_per_layer_);
        }

        int getListCount(linklistsizeint *ptr) const
        {
            return *((int *)ptr);
        }

        int GetOverLap(int l, int r, int ql, int qr)
        {
            int L = std::max(l, ql);
            int R = std::min(r, qr);
            return R - L + 1;
        }



std::vector<tableint> SelectEdge(int pid, int ql, int qr, int edge_limit, searcher::Bitset<uint64_t> &visited_set)
{
    std::vector<tableint> selected_edges;
    selected_edges.reserve(edge_limit);

    
    for (auto neighborId : neighbors_[pid])
    {
        if (neighborId < ql || neighborId > qr)
            continue;
        if (visited_set.get(neighborId))
            continue;

        selected_edges.emplace_back(neighborId);
        if (selected_edges.size() >= edge_limit)
            break;
    }
    return selected_edges;
}
















































        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        

        
        

        
        
        
        
        
        
        
        
        
        
        
        
        

        

        
        

        
        
        
        
        
        
        

        
        
        
        

        
        
        
        
        
        
        
        
        
        

        

        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        

        
        
        
        
        
        

        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        

std::priority_queue<PFI> TopDown_nodeentries_search(const void *query_data, int ef, int query_k, int QL, int QR, int edge_limit)
{
    
    unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();
    std::default_random_engine e(seed);

    
    std::priority_queue<PFI, std::vector<PFI>, std::greater<PFI>> candidate_set;
    std::priority_queue<PFI> top_candidates;
    searcher::Bitset<uint64_t> visited_set(max_elements_);

    
    std::uniform_int_distribution<int> u_start(QL, QR - 1);
    int pid = u_start(e);

    
    visited_set.set(pid);

    char *ep_data = getDataByInternalId(pid);

    float dis = fstdistfunc_(query_data, ep_data, dist_func_param_);
    candidate_set.emplace(dis, pid);
    top_candidates.emplace(dis, pid);

    float lowerBound = top_candidates.top().first;

    
    while (!candidate_set.empty())
    {

        
        auto current_point_pair = candidate_set.top();
        ++metric_hops;
        if (current_point_pair.first > lowerBound)
        {
            break;
        }
        candidate_set.pop();

        int current_pid = current_point_pair.second;

        
        auto selected_edges = SelectEdge(current_pid, QL, QR, edge_limit, visited_set);

        
        for (int neighbor_id : selected_edges)
        {
            if (visited_set.get(neighbor_id))
                continue;

            visited_set.set(neighbor_id);
            char *neighbor_data = getDataByInternalId(neighbor_id);

            float dis = fstdistfunc_(query_data, neighbor_data, dist_func_param_);
            ++metric_distance_computations;

            
            if (top_candidates.size() < ef)
            {
                candidate_set.emplace(dis, neighbor_id);
                top_candidates.emplace(dis, neighbor_id);
                lowerBound = top_candidates.top().first;
            }
            else if (dis < lowerBound)
            {
                candidate_set.emplace(dis, neighbor_id);
                top_candidates.emplace(dis, neighbor_id);
                top_candidates.pop();
                lowerBound = top_candidates.top().first;
            }
        }
    }

    
    while (top_candidates.size() > query_k)
        top_candidates.pop();

    return top_candidates;
}


void search(std::vector<int> &SearchEF, std::string saveprefix, int edge_limit, int M_min_param = 8, float alpha_param = 0.20f) {
    
    for (auto range : storage->query_range) {
        int suffix = range.first;
        std::vector<std::vector<int>> &gt = storage->groundtruth[suffix];
        std::string savepath = saveprefix + std::to_string(suffix) + ".csv";
        CheckPath(savepath);
        std::ofstream outfile(savepath);
        if (!outfile.is_open())
            throw Exception("cannot open " + savepath);

        std::vector<int> HOP;
        std::vector<int> DCO;
        std::vector<float> QPS;
        std::vector<float> RECALL;

        std::cout << "suffix = " << suffix << std::endl;

        
        for (auto ef : SearchEF) {
            int tp = 0;                
            float searchtime = 0;      
            metric_hops = 0;           
            metric_distance_computations = 0; 

            
            for (int i = 0; i < storage->query_nb; i++) {
                
                auto rp = range.second[i];
                int ql = rp.first, qr = rp.second;

                
                int total_range = storage->data_nb;  
                float range_percentage = float(qr - ql + 1) / total_range;

                
                
                int query_layer = 1;
                while (query_layer < 10) { 
                    float threshold = 0.75f * std::pow(0.5f, query_layer);
                    if (range_percentage >= threshold)
                        break;
                    query_layer++;
                }

                
                int current_query_M = std::max(int(edge_limit / (1 + alpha_param * query_layer)), M_min_param);

                
                timeval t1, t2;
                gettimeofday(&t1, NULL);

                
                std::priority_queue<PFI> res = TopDown_nodeentries_search(
                    storage->query_points[i].data(), ef, storage->query_K, ql, qr, current_query_M);

                
                gettimeofday(&t2, NULL);
                auto duration = GetTime(t1, t2);
                searchtime += duration;

                
                std::map<int, int> record;
                while (!res.empty()) {
                    int result_id = res.top().second;
                    res.pop();

                    
                    if (record.count(result_id))
                        throw Exception("repetitive search results");
                    record[result_id] = 1;

                    
                    if (std::find(gt[i].begin(), gt[i].end(), result_id) != gt[i].end())
                        tp++;
                }
            }

            
            float recall = 1.0f * tp / (storage->query_nb * storage->query_K);
            float qps = storage->query_nb / searchtime;
            float dco = metric_distance_computations * 1.0f / storage->query_nb;
            float hop = metric_hops * 1.0f / storage->query_nb;

            HOP.push_back(hop);
            DCO.push_back(dco);
            QPS.push_back(qps);
            RECALL.push_back(recall);
        }

        
        for (int i = 0; i < RECALL.size(); i++) {
            outfile << SearchEF[i] << "," << RECALL[i] << "," << QPS[i] << ","
                    << DCO[i] << "," << HOP[i] << std::endl;
        }
        outfile.close();
    }
}


    };
}