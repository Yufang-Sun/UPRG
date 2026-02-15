#pragma once

#include <thread>
#include <map>
#include "utils.h"
#include "searcher.hpp"
#include <bitset>

namespace UPRG
{
    typedef std::pair<float, int> PFI;

    template <typename dist_t>
    class iRangeGraph_Build
    {
    public:
        size_t max_threads = 32;
        SegmentTree *tree;
        DataLoader *storage;
        std::vector        std::vector<std::vector<std::vector<std::pair<float, int>>>> edges;
        std::vector<std::vector<PFI>> reverse_edges;
        std::vector<std::vector<int>> final_neighbors;
        std::vector<size_t> merge_seen;
        size_t merge_tag{0};
        int split_ways = 2;
        size_t M;
        size_t ef_construction;
        int current_M = 0;

        hnswlib::L2Space *space;
        hnswlib::DISTFUNC<dist_t> fstdistfunc_;
        void *dist_func_param_{nullptr};
        std::vector<size_t> visitedpool;
        size_t visited_tag{0};
        std::mutex tag_mutex;

        std::queue<int> threadidpool;

        float alpha;    
        int M_min;      

        
        std::function<int(int layer, int max_depth)> dynamic_M; 
        

        iRangeGraph_Build(DataLoader *store, int M_out = 32, int ef_c = 400, float alpha_val = 0.1, int M_min_val = 8, int split_ways_val = 2)
            : storage(store), split_ways(split_ways_val), M(M_out), ef_construction(ef_c), alpha(alpha_val), M_min(M_min_val)
        {
            space = new hnswlib::L2Space(storage->Dim);
            fstdistfunc_ = space->get_dist_func();
            dist_func_param_ = space->get_dist_func_param();
            tree = new SegmentTree(storage->data_nb, split_ways);
            tree->BuildTree(tree->root);
            edges.resize(storage->data_nb);
            for (int i = 0; i < storage->data_nb; i++)
            {
                edges[i].resize(tree->max_depth + 1);
            }
            visitedpool.resize(storage->data_nb);
            final_neighbors.resize(storage->data_nb);
            merge_seen.resize(storage->data_nb, 0);

            
            dynamic_M = [this](int layer, int max_depth) {
                int Mi = static_cast<int>(M / (1 + alpha * layer));
                return std::max(Mi, M_min);
            };
            
        }

        float dis_compute(std::vector<float> &v1, std::vector<float> &v2)
        {
            return fstdistfunc_(v1.data(), v2.data(), dist_func_param_);
        }

        int determine_base_layer(int &base_size) const
        {
            base_size = std::max(1, M_min);

            std::vector<int> max_size(tree->max_depth + 1, 0);
            for (auto node : tree->treenodes)
            {
                int size = node->rbound - node->lbound + 1;
                if (size > max_size[node->depth])
                    max_size[node->depth] = size;
            }

            for (int depth = 0; depth <= tree->max_depth; depth++)
            {
                if (max_size[depth] <= base_size)
                    return depth;
            }
            return tree->max_depth;
        }

        void build_base_layer(const std::vector<TreeNode *> &nodes, int layer)
        {
            std::cout << "building base layer " << layer << std::endl;
            int layer_M = dynamic_M(layer, tree->max_depth);
            std::vector<PFI> empty;

            for (auto node : nodes)
            {
                int l = node->lbound;
                int r = node->rbound;
                int span = r - l + 1;
                if (span <= 1)
                {
                    edges[l][layer].clear();
                    edges[l][layer].shrink_to_fit();
                    continue;
                }

                for (int pid = l; pid <= r; pid++)
                {
                    std::vector<PFI> candidates;
                    candidates.reserve(span - 1);
                    for (int nid = l; nid <= r; nid++)
                    {
                        if (nid == pid)
                            continue;
                        float dis = dis_compute(storage->data_points[pid], storage->data_points[nid]);
                        candidates.emplace_back(dis, nid);
                    }
                    edges[pid][layer] = PruneByHeuristic2(empty, candidates, layer_M);
                }
            }
        }


        void copyfirstchild(TreeNode *u)
        {
            TreeNode *firstchild = u->childs[0];
            for (int id = firstchild->lbound; id <= firstchild->rbound; id++)
            {
                int lower_layer = firstchild->depth;
                int higher_layer = u->depth;
                edges[id][higher_layer] = edges[id][lower_layer];   
            }
        }

        
        std::priority_queue<PFI> search_on_incomplete_graph(TreeNode *u, std::vector<float> &query_point, int ef, int query_k, std::vector<int> enterpoints)
        {
            size_t local_tag;
            {
                std::lock_guard<std::mutex> lock(tag_mutex);
                visited_tag++;
                local_tag = visited_tag;
            }

            std::priority_queue<PFI, std::vector<PFI>, std::greater<PFI>> pool;
            std::priority_queue<PFI> candidates;

            for (auto pid : enterpoints)
            {
                float dis = dis_compute(query_point, storage->data_points[pid]);
                visitedpool[pid] = local_tag;
                pool.emplace(dis, pid);
                candidates.emplace(dis, pid);
            }

            float lowerBound = candidates.top().first;

            int layer = u->depth;

            while (!pool.empty())
            {
                auto current_pair = pool.top();
                if (current_pair.first > lowerBound)
                    break;
                pool.pop();
                int current_pointId = current_pair.second;
                size_t size = edges[current_pointId][layer].size();

                for (int i = 0; i < size; i++)
                {
                    int neighborId = edges[current_pointId][layer][i].second;
                    if (visitedpool[neighborId] == local_tag)
                        continue;
                    visitedpool[neighborId] = local_tag;
                    float dis = dis_compute(query_point, storage->data_points[neighborId]);
                    if (candidates.size() < ef || dis < lowerBound)
                    {
                        candidates.emplace(dis, neighborId);
                        pool.emplace(dis, neighborId);

                        if (candidates.size() > ef)
                        {
                            candidates.pop();
                        }
                        if (candidates.size())
                        {
                            lowerBound = candidates.top().first;
                        }
                    }
                }
            }

            while (candidates.size() > query_k)
                candidates.pop();
            return candidates;
        }

        
        std::vector<PFI> PruneByHeuristic2(std::vector<PFI> &old_list, std::vector<PFI> &new_list, int current_M)
        {
            std::priority_queue<PFI, std::vector<PFI>, std::greater<PFI>> queue_closest;
            std::vector<PFI> return_list;
            std::vector<bool> return_list_belong_to_lowerlayer_list;

            for (auto t : old_list)
                queue_closest.emplace(t);
            for (auto t : new_list)
                queue_closest.emplace(t);
            if (queue_closest.size() <= current_M)
            {
                while (queue_closest.size())
                {
                    return_list.emplace_back(queue_closest.top());
                    queue_closest.pop();
                }
                return return_list;
            }

            while (queue_closest.size())
            {
                if (return_list.size() >= current_M)
                    break;

                auto current_pair = queue_closest.top();
                float dist_to_pid = current_pair.first;
                queue_closest.pop();

                bool good = true;
                bool current_old = false;
                for (auto t : old_list)
                {
                    if (t.second == current_pair.second)
                    {
                        current_old = true;
                        break;
                    }
                }
                for (int i = 0; i < return_list.size(); i++)
                {
                    if (current_old && return_list_belong_to_lowerlayer_list[i])
                        continue;
                    auto second_pair = return_list[i];
                    float curdist = dis_compute(storage->data_points[current_pair.second], storage->data_points[second_pair.second]);
                    if (curdist < dist_to_pid)
                    {
                        good = false;
                        break;
                    }
                }
                if (good)
                {
                    return_list.emplace_back(current_pair);
                    return_list_belong_to_lowerlayer_list.emplace_back(current_old);
                }
            }
            return return_list;
        }
        
        
        
        
        void process_node(TreeNode *u)
        {
            if (u->childs.size() == 0)
                return;

            copyfirstchild(u);
            int merged_point_num = u->childs[0]->rbound - u->childs[0]->lbound + 1;

            
            unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();
            std::default_random_engine e(seed);

            for (int i = 1; i < u->childs.size(); i++)
            {
                std::uniform_int_distribution<int> u_start(0, merged_point_num - 1);
                TreeNode *cur_child = u->childs[i];

                for (int pid = cur_child->lbound; pid <= cur_child->rbound; pid++)
                {
                    std::vector<int> enterpoints;
                    for (int i = 0; i < std::min(3, merged_point_num); i++)
                    {
                        int enterpid = u_start(e) + u->lbound;
                        enterpoints.emplace_back(enterpid);
                    }

                    
                    current_M = dynamic_M(u->depth, tree->max_depth);
                    
                    
                    
                    
                    
                    auto search_result = search_on_incomplete_graph(u, storage->data_points[pid], ef_construction, ef_construction, enterpoints);
                    while (search_result.size())
                    {
                        edges[pid][u->depth].emplace_back(search_result.top());
                        search_result.pop();
                    }
                    edges[pid][u->depth] = PruneByHeuristic2(edges[pid][cur_child->depth], edges[pid][u->depth], current_M);
                }

                for (int j = 0; j < merged_point_num; j++)
                {
                    int pid = u->lbound + j;
                    reverse_edges[pid].clear();
                }

                for (int pid = cur_child->lbound; pid <= cur_child->rbound; pid++)
                {
                    for (auto neighbor_pair : edges[pid][u->depth])
                    {
                        int neighborId = neighbor_pair.second;
                        if (neighborId < cur_child->lbound)
                        {
                            reverse_edges[neighborId].emplace_back(neighbor_pair.first, pid);
                        }
                    }
                }

                for (int j = 0; j < merged_point_num; j++)
                {
                    int pid = u->lbound + j;
                    edges[pid][u->depth] = PruneByHeuristic2(edges[pid][u->depth], reverse_edges[pid], current_M);
                }

                merged_point_num += cur_child->rbound - cur_child->lbound + 1;
            }
        }

        
        void deduplicate_layer_against_lower(int upper_layer, int lower_layer) {
            for (int pid = 0; pid < storage->data_nb; pid++) {
                if (edges[pid][lower_layer].empty()) {
                    continue;
                }
                
                
                std::unordered_set<int> lower_neighbors;
                for (const auto& neighbor : edges[pid][lower_layer]) {
                    lower_neighbors.insert(neighbor.second);
                }
                
                
                std::vector<PFI> filtered_neighbors;
                for (const auto& neighbor : edges[pid][upper_layer]) {
                    if (lower_neighbors.find(neighbor.second) == lower_neighbors.end()) {
                        filtered_neighbors.push_back(neighbor);
                    }
                }
                
                
                edges[pid][upper_layer] = std::move(filtered_neighbors);
                edges[pid][upper_layer].shrink_to_fit();
            }
        }

        void merge_layer_to_final(int layer) {
            for (int pid = 0; pid < storage->data_nb; pid++) {
                auto &layer_edges = edges[pid][layer];
                if (layer_edges.empty()) {
                    std::vector<PFI>().swap(layer_edges);
                    continue;
                }

                ++merge_tag;
                if (merge_tag == 0) {
                    for (auto &tag : merge_seen) {
                        tag = 0;
                    }
                    merge_tag = 1;
                }

                std::vector<int> new_ids;
                new_ids.reserve(layer_edges.size());
                for (const auto &neighbor : layer_edges) {
                    int neighbor_id = neighbor.second;
                    if (merge_seen[neighbor_id] == merge_tag) {
                        continue;
                    }
                    merge_seen[neighbor_id] = merge_tag;
                    new_ids.push_back(neighbor_id);
                }

                std::vector<int> merged;
                merged.reserve(new_ids.size() + final_neighbors[pid].size());
                merged.insert(merged.end(), new_ids.begin(), new_ids.end());
                for (int neighbor_id : final_neighbors[pid]) {
                    if (merge_seen[neighbor_id] != merge_tag) {
                        merged.push_back(neighbor_id);
                    }
                }
                final_neighbors[pid].swap(merged);

                std::vector<PFI>().swap(layer_edges);
            }
        }

        
        void merge_all_layers() {
            for (int pid = 0; pid < storage->data_nb; pid++) {
                
                std::unordered_set<int> unique_neighbors;
                std::vector<PFI> final_neighbors;
                
                
                int estimated_size = 0;
                for (int layer = 0; layer <= tree->max_depth; layer++) {
                    estimated_size += edges[pid][layer].size();
                }
                final_neighbors.reserve(estimated_size);
                
                
                for (int layer = 0; layer <= tree->max_depth; layer++) {
                    for (const auto& neighbor : edges[pid][layer]) {
                        int neighborId = neighbor.second;
                        
                        
                        if (unique_neighbors.find(neighborId) == unique_neighbors.end()) {
                            unique_neighbors.insert(neighborId);
                            final_neighbors.push_back(neighbor);
                        }
                    }
                }
                
                
                edges[pid][0] = std::move(final_neighbors);
                
                
                for (int layer = 1; layer <= tree->max_depth; layer++) {
                    edges[pid][layer].clear();
                    edges[pid][layer].shrink_to_fit();
                }
            }
        }

        
        void buildindex()
        {
            std::vector<std::vector<TreeNode *>> level_nodes;
            level_nodes.resize(tree->max_depth + 1);
            for (auto node : tree->treenodes)
            {
                level_nodes[node->depth].emplace_back(node);
            }

            int base_size = 0;
            int base_layer = determine_base_layer(base_size);
            std::cout << "base layer: " << base_layer << ", base size: " << base_size << std::endl;
            build_base_layer(level_nodes[base_layer], base_layer);

            for (int layer = base_layer - 1; layer >= 0; layer--)
            {
                std::cout << "building for layer " << layer << std::endl;
                std::vector<std::thread> threads;

                for (int i = 0; i < level_nodes[layer].size(); i++)
                {
                    if (threads.size() >= max_threads)
                    {
                        for (auto &thread : threads)
                        {
                            if (thread.joinable())
                            {
                                thread.join();
                            }
                        }
                        threads.clear();
                    }
                    TreeNode *u = level_nodes[layer][i];
                    threads.emplace_back(std::thread(&iRangeGraph_Build<dist_t>::process_node, this, u));
                }
                for (auto &thread : threads)
                {
                    if (thread.joinable())
                    {
                        thread.join();
                    }
                }
                threads.clear();

                
                if (layer < base_layer) {
                    deduplicate_layer_against_lower(layer + 1, layer);
                    merge_layer_to_final(layer + 1);
                }
            }

            merge_layer_to_final(0);
        }

        
        void buildandsave(std::string indexpath)
        {
            
            CheckPath(indexpath); 
            std::ofstream indexfile(indexpath, std::ios::out | std::ios::binary);
            if (!indexfile.is_open())
                throw Exception("cannot open " + indexpath);
            
            
            reverse_edges.resize(storage->data_nb);
            
            
            timeval t1, t2;
            gettimeofday(&t1, NULL);
            buildindex();  
            gettimeofday(&t2, NULL);
            double construction_time = GetTime(t1, t2);
            std::cout << "construction time:" << construction_time << "s" << std::endl;

            
            for (int pid = 0; pid < storage->data_nb; pid++) {
                std::vector<int>& neighbors = final_neighbors[pid];

                
                int size = neighbors.size();
                indexfile.write((char*)&size, sizeof(int));
                for (auto& neighborId : neighbors) {
                    indexfile.write((char*)&neighborId, sizeof(int));
                }
            }

            
