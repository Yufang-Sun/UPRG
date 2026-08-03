#pragma once

#include <chrono>
#include <thread>
#include <map>
#include <algorithm>
#include <cstdint>
#include <limits>
#include "utils.h"
#include "searcher.hpp"
#include <bitset>

namespace UPRG
{
    typedef std::pair<float, int> PFI;

    template <typename dist_t>
    class UPRG_Build
    {
    public:
        size_t max_threads = 32;
        SegmentTree *tree;
        DataLoader *storage;
        std::vector<std::vector<PFI>> lower_edges;   // edges for the already-built lower layer
        std::vector<std::vector<PFI>> current_edges; // edges being built for the current layer
        struct FinalizedLayerChunk
        {
            std::vector<int> neighbors;
            std::vector<uint32_t> offsets;
        };
        std::vector<FinalizedLayerChunk> finalized_layers;
        std::vector<size_t> merge_seen;
        size_t merge_tag{0};
        int split_ways = 2;
        size_t M;
        size_t ef_construction;
        int current_M = 0;
        bool use_base_layer = false;
        unsigned build_seed = static_cast<unsigned>(
            std::chrono::high_resolution_clock::now().time_since_epoch().count());

        hnswlib::L2Space *space;
        hnswlib::DISTFUNC<dist_t> fstdistfunc_;
        void *dist_func_param_{nullptr};
        std::vector<size_t> visitedpool;
        size_t visited_tag{0};
        std::mutex tag_mutex;

        std::queue<int> threadidpool;

        float alpha;    // 新增：动态M递减系数
        int M_min;      // 新增：最小出度

        // 动态 M /////////////////////////////////////////////////////////////////
        std::function<int(int layer, int max_depth)> dynamic_M; 
        // 动态 M /////////////////////////////////////////////////////////////////

        UPRG_Build(DataLoader *store, int M_out = 32, int ef_c = 400, float alpha_val = 0.1, int M_min_val = 8, int split_ways_val = 2)
            : storage(store), split_ways(split_ways_val), M(M_out), ef_construction(ef_c), alpha(alpha_val), M_min(M_min_val)
        {
            space = new hnswlib::L2Space(storage->Dim);
            fstdistfunc_ = space->get_dist_func();//获得距离函数
            dist_func_param_ = space->get_dist_func_param();
            tree = new SegmentTree(storage->data_nb, split_ways);
            tree->BuildTree(tree->root);//建立一个区间树
            lower_edges.resize(storage->data_nb);
            current_edges.resize(storage->data_nb);
            visitedpool.resize(storage->data_nb);//已访问数据点
            merge_seen.resize(storage->data_nb, 0);

            // 动态 M 计算逻辑（使用传入的参数）/////////////////////////////////////////////////////////////
            dynamic_M = [this](int layer, int max_depth) {
                int Mi = static_cast<int>(M / (1 + alpha * layer));
                return std::max(Mi, M_min);
            };
            // 动态 M 计算逻辑/////////////////////////////////////////////////////////////
        }

        float dis_compute(const float *v1, const float *v2)//计算欧氏距离
        {
            return fstdistfunc_(v1, v2, dist_func_param_);
        }

        size_t next_merge_tag()
        {
            ++merge_tag;
            if (merge_tag == 0)
            {
                std::fill(merge_seen.begin(), merge_seen.end(), 0);
                merge_tag = 1;
            }
            return merge_tag;
        }

        uint32_t checked_chunk_offset(size_t offset) const
        {
            if (offset > std::numeric_limits<uint32_t>::max())
                throw Exception("finalized layer chunk is too large for uint32_t offsets");
            return static_cast<uint32_t>(offset);
        }

        bool has_neighbor(const std::vector<PFI> &neighbors, int neighbor_id) const
        {
            for (const auto &neighbor : neighbors)
            {
                if (neighbor.second == neighbor_id)
                    return true;
            }
            return false;
        }

        void add_edge_if_absent(std::vector<PFI> &edges, int src, int dst)
        {
            if (src == dst || has_neighbor(edges, dst))
                return;
            float distance = dis_compute(storage->data_point(src), storage->data_point(dst));
            edges.emplace_back(distance, dst);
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
                    lower_edges[l].clear();
                    lower_edges[l].shrink_to_fit();
                    continue;
                }

                std::vector<PFI> candidates;
                candidates.reserve(span - 1);
                for (int pid = l; pid <= r; pid++)
                {
                    candidates.clear();
                    for (int nid = l; nid <= r; nid++)
                    {
                        if (nid == pid)
                            continue;
                        float dis = dis_compute(storage->data_point(pid), storage->data_point(nid));
                        candidates.emplace_back(dis, nid);
                    }
                    lower_edges[pid] = PruneByHeuristic2(empty, candidates, layer_M);
                }
            }
        }


        void copyfirstchild(TreeNode *u)//TreeNode *u当前父节点
        {
            TreeNode *firstchild = tree->child(u, 0);//获取第一个子节点
            for (int id = firstchild->lbound; id <= firstchild->rbound; id++)//父节点的边集合被初始化为第一个子节点的边集合
            {
                current_edges[id] = lower_edges[id];
            }
        }

        //返回一个存储 query_k 个近邻结果的优先队列
        std::priority_queue<PFI> search_on_incomplete_graph(TreeNode *u, const float *query_point, int ef, int query_k, const std::vector<int> &enterpoints)
        {
            size_t local_tag;
            {
                std::lock_guard<std::mutex> lock(tag_mutex);
                visited_tag++;
                local_tag = visited_tag;
            }

            std::vector<PFI> pool_storage;
            pool_storage.reserve(ef + enterpoints.size());
            std::priority_queue<PFI, std::vector<PFI>, std::greater<PFI>> pool(std::greater<PFI>(), std::move(pool_storage));
            std::vector<PFI> candidate_storage;
            candidate_storage.reserve(ef + enterpoints.size());
            std::priority_queue<PFI> candidates(std::less<PFI>(), std::move(candidate_storage));

            for (auto pid : enterpoints)
            {
                float dis = dis_compute(query_point, storage->data_point(pid));
                visitedpool[pid] = local_tag;
                pool.emplace(dis, pid);
                candidates.emplace(dis, pid);
            }

            float lowerBound = candidates.top().first;

            while (!pool.empty())
            {
                auto current_pair = pool.top();
                if (current_pair.first > lowerBound)
                    break;
                pool.pop();
                int current_pointId = current_pair.second;
                size_t size = current_edges[current_pointId].size();

                for (int i = 0; i < size; i++)
                {
                    int neighborId = current_edges[current_pointId][i].second;
                    if (visitedpool[neighborId] == local_tag)
                        continue;
                    visitedpool[neighborId] = local_tag;
                    float dis = dis_compute(query_point, storage->data_point(neighborId));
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

        //合并剪枝，最终返回不超过 current_M 个邻居
        std::vector<PFI> PruneByHeuristic2(std::vector<PFI> &old_list, std::vector<PFI> &new_list, int current_M)
        {
            std::vector<PFI> queue_storage;
            queue_storage.reserve(old_list.size() + new_list.size());
            std::priority_queue<PFI, std::vector<PFI>, std::greater<PFI>> queue_closest(std::greater<PFI>(), std::move(queue_storage));
            std::vector<PFI> return_list;
            return_list.reserve(current_M);
            std::vector<bool> return_list_belong_to_lowerlayer_list;
            return_list_belong_to_lowerlayer_list.reserve(current_M);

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
                    float curdist = dis_compute(storage->data_point(current_pair.second), storage->data_point(second_pair.second));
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
        
        // 将子节点数据合并到当前节点。
        // 建立节点之间的边关系。
        // 优化图的稀疏性，减少冗余边，提升查询效率。
        void process_node(TreeNode *u)
        {
            if (u->child_count == 0)//无子节点则为叶子节点
                return;

            copyfirstchild(u);//复制第一个节点的边
            TreeNode *firstchild = tree->child(u, 0);
            int merged_point_num = firstchild->rbound - firstchild->lbound + 1;//第一个节点包含的数据点数量

            // Use a deterministic per-node seed so build comparisons are meaningful.
            unsigned seed = build_seed;
            seed ^= static_cast<unsigned>(u->lbound + 0x9e3779b9u + (seed << 6) + (seed >> 2));
            seed ^= static_cast<unsigned>(u->rbound + 0x85ebca6bu + (seed << 6) + (seed >> 2));
            seed ^= static_cast<unsigned>(u->depth + 0xc2b2ae35u + (seed << 6) + (seed >> 2));
            std::default_random_engine e(seed);
            std::vector<int> reverse_slot;
            std::vector<int> touched_offsets;
            std::vector<std::vector<PFI>> local_reverse_edges;
            std::vector<PFI> empty_reverse_edges;

            for (int i = 1; i < u->child_count; i++)//处理剩余子节点
            {
                std::uniform_int_distribution<int> u_start(0, merged_point_num - 1);
                TreeNode *cur_child = tree->child(u, i);//正在处理的子节点
                std::vector<int> enterpoints;
                enterpoints.reserve(3);
                if (static_cast<int>(reverse_slot.size()) < merged_point_num)
                    reverse_slot.resize(merged_point_num, -1);
                touched_offsets.clear();
                local_reverse_edges.clear();

                auto ensure_reverse_slot = [&](int offset) {
                    int slot = reverse_slot[offset];
                    if (slot == -1)
                    {
                        slot = static_cast<int>(local_reverse_edges.size());
                        reverse_slot[offset] = slot;
                        touched_offsets.emplace_back(offset);
                        local_reverse_edges.emplace_back();
                    }
                    return slot;
                };

                const int left_boundary = cur_child->lbound - 1;
                const int right_boundary = cur_child->lbound;
                add_edge_if_absent(lower_edges[left_boundary], left_boundary, right_boundary);
                add_edge_if_absent(lower_edges[right_boundary], right_boundary, left_boundary);

                const int boundary_offset = left_boundary - u->lbound;
                const int boundary_slot = ensure_reverse_slot(boundary_offset);
                add_edge_if_absent(local_reverse_edges[boundary_slot], left_boundary, right_boundary);

                for (int pid = cur_child->lbound; pid <= cur_child->rbound; pid++)
                {
                    enterpoints.clear();
                    for (int i = 0; i < std::min(3, merged_point_num); i++)
                    {
                        int enterpid = u_start(e) + u->lbound;
                        enterpoints.emplace_back(enterpid);
                    }

                    // // //计算动态M ////////////////////////////////////////////////////////////
                    int local_M = dynamic_M(u->depth, tree->max_depth);
                    // // //计算动态M ////////////////////////////////////////////////////////////
                    // M不变 ////////////////////////////////////////////////////////////
                    // current_M = this->M;
	                    // M不变 ////////////////////////////////////////////////////////////
	                    
                    auto search_result = search_on_incomplete_graph(u, storage->data_point(pid), ef_construction, ef_construction, enterpoints);
                    current_edges[pid].reserve(current_edges[pid].size() + search_result.size());
                    while (search_result.size())
                    {
                        current_edges[pid].emplace_back(search_result.top());
                        search_result.pop();
                    }
                    current_edges[pid] = PruneByHeuristic2(lower_edges[pid], current_edges[pid], local_M);
                }

                for (int pid = cur_child->lbound; pid <= cur_child->rbound; pid++)
                {
                    for (auto neighbor_pair : current_edges[pid])
                    {
                        int neighborId = neighbor_pair.second;
                        if (neighborId < cur_child->lbound)
                        {
                            int offset = neighborId - u->lbound;
                            if (offset < 0 || offset >= merged_point_num)
                                continue;
                            int slot = ensure_reverse_slot(offset);
                            if (!has_neighbor(local_reverse_edges[slot], pid))
                                local_reverse_edges[slot].emplace_back(neighbor_pair.first, pid);
                        }
                    }
                }

                for (int j = 0; j < merged_point_num; j++)
                {
                    int pid = u->lbound + j;
                    int local_M = dynamic_M(u->depth, tree->max_depth);
                    int slot = reverse_slot[j];
                    std::vector<PFI> &reverse_for_pid = slot == -1 ? empty_reverse_edges : local_reverse_edges[slot];
                    current_edges[pid] = PruneByHeuristic2(current_edges[pid], reverse_for_pid, local_M);
                }

                for (int offset : touched_offsets)
                    reverse_slot[offset] = -1;

                merged_point_num += cur_child->rbound - cur_child->lbound + 1;
            }
        }

        // 【简化版本】：去重函数（无调试信息）
        void deduplicate_lower_against_current() {
            for (int pid = 0; pid < storage->data_nb; pid++) {
                if (current_edges[pid].empty()) {
                    continue;
                }

                auto &upper_neighbors = lower_edges[pid];
                const auto &lower_neighbors = current_edges[pid];
                size_t write_idx = 0;
                for (const auto& neighbor : upper_neighbors) {
                    if (!has_neighbor(lower_neighbors, neighbor.second)) {
                        upper_neighbors[write_idx++] = neighbor;
                    }
                }
                
                upper_neighbors.resize(write_idx);
                upper_neighbors.shrink_to_fit();
            }
        }

        void merge_edges_to_final(std::vector<std::vector<PFI>> &layer_buffer) {
            size_t layer_total = 0;
            for (const auto &layer_edges : layer_buffer) {
                layer_total += layer_edges.size();
            }

            if (layer_total == 0) {
                for (auto &layer_edges : layer_buffer) {
                    std::vector<PFI>().swap(layer_edges);
                }
                return;
            }

            FinalizedLayerChunk chunk;
            chunk.neighbors.reserve(layer_total);
            chunk.offsets.resize(storage->data_nb + 1, 0);

            for (int pid = 0; pid < storage->data_nb; pid++) {
                auto &layer_edges = layer_buffer[pid];
                if (layer_edges.empty()) {
                    chunk.offsets[pid + 1] = checked_chunk_offset(chunk.neighbors.size());
                    std::vector<PFI>().swap(layer_edges);
                    continue;
                }

                size_t local_tag = next_merge_tag();

                for (const auto &neighbor : layer_edges) {
                    int neighbor_id = neighbor.second;
                    if (merge_seen[neighbor_id] == local_tag) {
                        continue;
                    }
                    merge_seen[neighbor_id] = local_tag;
                    chunk.neighbors.push_back(neighbor_id);
                }

                chunk.offsets[pid + 1] = checked_chunk_offset(chunk.neighbors.size());

                std::vector<PFI>().swap(layer_edges);
            }

            finalized_layers.emplace_back(std::move(chunk));
        }

        int count_final_neighbors(int pid)
        {
            size_t local_tag = next_merge_tag();
            size_t count = 0;
            for (auto layer = finalized_layers.rbegin(); layer != finalized_layers.rend(); ++layer)
            {
                uint32_t begin = layer->offsets[pid];
                uint32_t end = layer->offsets[pid + 1];
                for (uint32_t i = begin; i < end; i++)
                {
                    int neighbor_id = layer->neighbors[i];
                    if (merge_seen[neighbor_id] == local_tag)
                        continue;
                    merge_seen[neighbor_id] = local_tag;
                    count++;
                }
            }
            if (count > static_cast<size_t>(std::numeric_limits<int>::max()))
                throw Exception("too many final neighbors for one point");
            return static_cast<int>(count);
        }

        void write_final_neighbors_for_point(std::ofstream &indexfile, int pid)
        {
            size_t local_tag = next_merge_tag();
            for (auto layer = finalized_layers.rbegin(); layer != finalized_layers.rend(); ++layer)
            {
                uint32_t begin = layer->offsets[pid];
                uint32_t end = layer->offsets[pid + 1];
                for (uint32_t i = begin; i < end; i++)
                {
                    int neighbor_id = layer->neighbors[i];
                    if (merge_seen[neighbor_id] == local_tag)
                        continue;
                    merge_seen[neighbor_id] = local_tag;
                    indexfile.write((char *)&neighbor_id, sizeof(int));
                }
            }
        }

        // 【简化版本】：构建索引函数（保留层级信息）
        void buildindex()
        {
            std::vector<std::vector<TreeNode *>> level_nodes;
            level_nodes.resize(tree->max_depth + 1);
            for (auto node : tree->treenodes)
            {
                level_nodes[node->depth].emplace_back(node);
            }

            int base_size = 0;
            int base_layer = tree->max_depth;
            if (use_base_layer)
            {
                base_layer = determine_base_layer(base_size);
                std::cout << "base layer: " << base_layer << ", base size: " << base_size << std::endl;
                build_base_layer(level_nodes[base_layer], base_layer);
            }
            else
            {
                std::cout << "base layer disabled, start from leaf layer " << base_layer << std::endl;
            }

            for (int layer = base_layer - 1; layer >= 0; layer--)
            {
                std::cout << "building for layer " << layer << std::endl;
                for (auto &edges_for_point : current_edges)
                {
                    edges_for_point.clear();
                }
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
                    threads.emplace_back(std::thread(&UPRG_Build<dist_t>::process_node, this, u));
                }
                for (auto &thread : threads)
                {
                    if (thread.joinable())
                    {
                        thread.join();
                    }
                }
                threads.clear();

                // 构建完当前层后，去掉下层中已经被当前层覆盖的重复边，
                // 再把下层合并到最终邻居，当前层成为下一轮的下层。
                deduplicate_lower_against_current();
                merge_edges_to_final(lower_edges);
                lower_edges.swap(current_edges);
            }

            merge_edges_to_final(lower_edges);
        }

        //单层 dsit 和 id 存储///////////////////////////////////////////////////////////////
        void buildandsave(std::string indexpath)
        {
            // 检查文件路径有效性
            CheckPath(indexpath); 
            std::ofstream indexfile(indexpath, std::ios::out | std::ios::binary);
            if (!indexfile.is_open())
                throw Exception("cannot open " + indexpath);
            
            // 记录构建时间
            timeval t1, t2;
            gettimeofday(&t1, NULL);
            buildindex();  // 构建索引（包含逐层去重和最终合并）
            gettimeofday(&t2, NULL);
            double construction_time = GetTime(t1, t2);
            std::cout << "construction time:" << construction_time << "s" << std::endl;

            // 【简化】：直接保存最终邻居（已去重合并）
            for (int pid = 0; pid < storage->data_nb; pid++) {
                // 将邻居信息写入文件
                int size = count_final_neighbors(pid);
                indexfile.write((char *)&size, sizeof(int));
                write_final_neighbors_for_point(indexfile, pid);
            }

            ///////////////////////////////////////////////////////////////////////////
            std::cout << "save index done" << std::endl;
            indexfile.close();
        }

    };

}
