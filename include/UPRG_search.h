#pragma once

#include <vector>
#include "utils.h"
#include "searcher.hpp"
#include "memory.hpp"
#include <bitset>
#include <algorithm>
#include <cstdint>
#include <memory>
namespace UPRG
{
    template <typename dist_t>
    class UPRG_Search
    {
    public:
        DataLoader *storage;//保存数据点和查询范围
        SegmentTree *tree;//分层图的索引结构，用于高效范围查询
        size_t max_elements_{0};
        size_t dim_{0};
        size_t M_out{0};//最大出度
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

        //存储每个节点的单层邻居列表//////////////////////////////////////////////////////////////
        std::vector<std::vector<int>> neighbors_;
        std::vector<uint32_t> visited_tags_;
        uint32_t visited_tag_{0};


        //从文件中加载已构建索引，包括节点向量和边信息
        //分配对齐内存，初始化树结构和距离计算模块
        // UPRG_Search(std::string vectorfilename, std::string edgefilename, DataLoader *store, int M) : storage(store)
        // {
        //     std::ifstream vectorfile(vectorfilename, std::ios::in | std::ios::binary);//加载向量文件
        //     if (!vectorfile.is_open())
        //         throw Exception("cannot open " + vectorfilename);
        //     std::ifstream edgefile(edgefilename, std::ios::in | std::ios::binary);
        //     if (!edgefile.is_open())
        //         throw Exception("cannot open " + edgefilename);

        //     vectorfile.read((char *)&max_elements_, sizeof(int));//读取向量总数
        //     vectorfile.read((char *)&dim_, sizeof(int));//读取向量维度

        //     tree = new SegmentTree(max_elements_);//分配空间

        //     tree->BuildTree(tree->root);//建立一个区间树

        //     space = new hnswlib::L2Space(dim_);
        //     fstdistfunc_ = space->get_dist_func();//距离公式
        //     dist_func_param_ = space->get_dist_func_param();
        //     M_out = M;

        //     data_size_ = (dim_ + 7) / 8 * 8 * sizeof(float);
        //     size_links_per_layer_ = M_out * sizeof(tableint) + sizeof(linklistsizeint);
        //     size_links_per_element_ = (size_links_per_layer_ * (tree->max_depth + 1) + 31) / 32 * 32;
        //     size_data_per_element_ = size_links_per_element_ + data_size_;
        //     offsetData_ = size_links_per_element_;
        //     prefetch_lines = data_size_ >> 4;

        //     data_memory_ = (char *)memory::align_mm<1 << 21>(max_elements_ * size_data_per_element_);//分配内存
        //     if (data_memory_ == nullptr)
        //         throw std::runtime_error("Not enough memory");

        //     for (int pid = 0; pid < max_elements_; pid++)//读取并加载每个数据点的邻居和向量数据
        //     {
        //         for (int layer = 0; layer <= tree->max_depth; layer++)
        //         {
        //             linklistsizeint *data = get_linklist(pid, layer);
        //             edgefile.read((char *)data, sizeof(tableint));
        //             int size = getListCount(data);
        //             if (size > M_out)
        //                 throw Exception("real linklist size is bigger than defined M_out");
        //             for (int i = 0; i < size; i++)
        //             {
        //                 char *current_neighbor_ = (char *)(data + 1 + i);
        //                 edgefile.read(current_neighbor_, sizeof(tableint));
        //             }
        //         }

        //         char *data = getDataByInternalId(pid);
        //         // vectorfile.read(data, data_size_);
        //         vectorfile.read(data, dim_ * sizeof(float));
        //     }

        //     edgefile.close();
        //     vectorfile.close();
        //     std::cout << "load index finished ..." << std::endl;
        // }

        //读取新索引//////////////////////////////////////////////////////////////
        UPRG_Search(std::string vectorfilename, std::string edgefilename, DataLoader *store, int M) : storage(store)
        {
            std::ifstream vectorfile(vectorfilename, std::ios::in | std::ios::binary);//加载向量文件
            if (!vectorfile.is_open())
                throw Exception("cannot open " + vectorfilename);
            std::ifstream edgefile(edgefilename, std::ios::in | std::ios::binary);
            if (!edgefile.is_open())
                throw Exception("cannot open " + edgefilename);

            vectorfile.read((char *)&max_elements_, sizeof(int));//读取向量总数
            vectorfile.read((char *)&dim_, sizeof(int));//读取向量维度

            space = new hnswlib::L2Space(dim_);
            fstdistfunc_ = space->get_dist_func();//距离公式
            dist_func_param_ = space->get_dist_func_param();
            M_out = M;

            data_size_ = (dim_ + 7) / 8 * 8 * sizeof(float); // 按8字节对齐
            size_data_per_element_ = data_size_;    

            data_memory_ = (char *)memory::align_mm<1 << 21>(max_elements_ * size_data_per_element_);
            
            if (data_memory_ == nullptr)
                throw std::runtime_error("Not enough memory");


    //////////////////////////////////////////////////////////加载向量数据
for (int pid = 0; pid < max_elements_; pid++)
{
    char *data = getDataByInternalId(pid);//这里可以正确读取
    vectorfile.read(data, dim_ * sizeof(float));
}


    /////////////////////////////////////////////////////////加载单层邻居信息
    neighbors_.resize(max_elements_); // 单层邻居数组
    for (int pid = 0; pid < max_elements_; pid++)
    {
        int size;
        edgefile.read((char *)&size, sizeof(int)); // 读取邻居数量
        neighbors_[pid].resize(size);
        for (int i = 0; i < size; i++)
        {
            int neighborId;
            edgefile.read((char *)&neighborId, sizeof(int)); // 读取邻居ID
            neighbors_[pid][i] = neighborId;

        }
    }
    visited_tags_.assign(max_elements_, 0);

            edgefile.close();
            vectorfile.close();
            std::cout << "load new index finished ..." << std::endl;
        }

        ~UPRG_Search()
        {
            free(data_memory_);
            data_memory_ = nullptr;
            delete space;
            space = nullptr;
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


//距离排序选边，保留M个边///////////////////////////////////////////////////////////////////////////////////////////////////////
std::vector<tableint> SelectEdge(int pid, int ql, int qr, int edge_limit, searcher::Bitset<uint64_t> &visited_set)
{
    std::vector<tableint> selected_edges;
    selected_edges.reserve(edge_limit);

    // 直接遍历已排序的邻居列表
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

//距离排序选边，全保留///////////////////////////////////////////////////////////////////////////////////////////////////////
// std::vector<tableint> SelectEdge(int pid, int ql, int qr, int edge_limit, searcher::Bitset<uint64_t> &visited_set)
// {
//     std::vector<tableint> selected_edges;

//     // 遍历已排序的邻居列表
//     for (auto neighborId : neighbors_[pid])
//     {
//         // 如果邻居不在查询范围内，跳过
//         if (neighborId < ql || neighborId > qr)
//             continue;

//         // 如果邻居已经被访问过，跳过
//         if (visited_set.get(neighborId))
//             continue;

//         // 将符合条件的邻居添加到结果中
//         selected_edges.emplace_back(neighborId);
//     }

//     return selected_edges;
// }

//id排序二分选边，全保留///////////////////////////////////////////////////////////////////////////////////////////
// std::vector<tableint> SelectEdge(int pid, int ql, int qr, int edge_limit, searcher::Bitset<uint64_t> &visited_set)
// {
//     std::vector<tableint> selected_edges;

//     const auto& neighbors = neighbors_[pid];

//     // 使用二分法找到第一个满足 neighborId >= ql 的位置
//     auto lower = std::lower_bound(neighbors.begin(), neighbors.end(), ql);

//     // 遍历从 lower 到 *it > qr 为止
//     for (auto it = lower; it != neighbors.end() && *it <= qr; ++it)
//     {
//         tableint neighborId = *it;
//         if (!visited_set.get(neighborId))
//         {
//             selected_edges.emplace_back(neighborId);
//         }
//     }

//     return selected_edges;
// }


        // std::vector<tableint> SelectEdge(int pid, int ql, int qr, int edge_limit, searcher::Bitset<uint64_t> &visited_set)
        // {
        //     TreeNode *cur_node = nullptr, *nxt_node = tree->root;
        //     std::vector<tableint> selected_edges;
        //     selected_edges.reserve(edge_limit);
        //     do
        //     {
        //         cur_node = nxt_node;
        //         bool contain = false;
        //         do
        //         {
        //             contain = false;
        //             if (cur_node->childs.size() == 0)
        //                 nxt_node = nullptr;
        //             else
        //             {
        //                 for (int i = 0; i < cur_node->childs.size(); ++i)
        //                     if (cur_node->childs[i]->lbound <= pid && cur_node->childs[i]->rbound >= pid)
        //                     {
        //                         nxt_node = cur_node->childs[i];
        //                         break;
        //                     }
        //                 if (GetOverLap(cur_node->lbound, cur_node->rbound, ql, qr) == GetOverLap(nxt_node->lbound, nxt_node->rbound, ql, qr))
        //                 {
        //                     cur_node = nxt_node;
        //                     contain = true;
        //                 }
        //             }
        //         } while (contain);

        //         int *data = (int *)get_linklist(pid, cur_node->depth);
        //         size_t size = getListCount((linklistsizeint *)data);

        //         for (size_t j = 1; j <= size; ++j)
        //         {
        //             int neighborId = *(data + j);
        //             if (neighborId < ql || neighborId > qr)
        //                 continue;
        //             // if (visitedpool[neighborId] == visited_tag)
        //             //     continue;
        //             if (visited_set.get(neighborId))
        //                 continue;
        //             selected_edges.emplace_back(neighborId);
        //             if (selected_edges.size() == edge_limit)
        //                 return selected_edges;
        //         }

        //     } while (cur_node->lbound < ql || cur_node->rbound > qr);

        //     return selected_edges;
        // }

        // std::priority_queue<PFI> TopDown_nodeentries_search(std::vector<TreeNode *> &filterednodes, const void *query_data, int ef, int query_k, int QL, int QR, int edge_limit)
        // {
        //     // To fix the starting points for different 'ef' parameter, set seed to a fixed number, e.g., seed =0
        //     // unsigned seed = 0;
        //     // 初始化随机种子和随机数生成器
        //     unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();
        //     std::default_random_engine e(seed);

        //     // 初始化候选集和结果集
        //     std::priority_queue<PFI, std::vector<PFI>, std::greater<PFI>> candidate_set;
        //     std::priority_queue<PFI> top_candidates;
        //     searcher::Bitset<uint64_t> visited_set(max_elements_);

        //     for (auto u : filterednodes)
        //     {
        //         std::uniform_int_distribution<int> u_start(u->lbound, u->rbound);
        //         int pid = u_start(e);
        //         visited_set.set(pid);
        //         char *ep_data = getDataByInternalId(pid);
        //         float dis = fstdistfunc_(query_data, ep_data, dist_func_param_);
        //         candidate_set.emplace(dis, pid);
        //         top_candidates.emplace(dis, pid);
        //     }

        //     float lowerBound = top_candidates.top().first;

        //     while (!candidate_set.empty())
        //     {
        //         auto current_point_pair = candidate_set.top();
        //         ++metric_hops;
        //         if (current_point_pair.first > lowerBound)
        //         {
        //             break;
        //         }
        //         candidate_set.pop();
        //         int current_pid = current_point_pair.second;
        //         auto selected_edges = SelectEdge(current_pid, QL, QR, edge_limit, visited_set);
        //         int num_edges = selected_edges.size();
        //         for (int i = 0; i < std::min(num_edges, 3); ++i)
        //         {
        //             memory::mem_prefetch_L1(getDataByInternalId(selected_edges[i]), this->prefetch_lines);
        //         }
        //         for (int i = 0; i < num_edges; ++i)
        //         {
        //             int neighbor_id = selected_edges[i];

        //             if (visited_set.get(neighbor_id))
        //                 continue;
        //             visited_set.set(neighbor_id);
        //             char *neighbor_data = getDataByInternalId(neighbor_id);
        //             float dis = fstdistfunc_(query_data, neighbor_data, dist_func_param_);
        //             ++metric_distance_computations;

        //             if (top_candidates.size() < ef)
        //             {
        //                 candidate_set.emplace(dis, neighbor_id);
        //                 top_candidates.emplace(dis, neighbor_id);
        //                 lowerBound = top_candidates.top().first;
        //             }
        //             else if (dis < lowerBound)
        //             {
        //                 candidate_set.emplace(dis, neighbor_id);
        //                 top_candidates.emplace(dis, neighbor_id);
        //                 top_candidates.pop();
        //                 lowerBound = top_candidates.top().first;
        //             }
        //         }
        //     }
        //     while (top_candidates.size() > query_k)
        //         top_candidates.pop();
        //     return top_candidates;
        // }

std::priority_queue<PFI> TopDown_nodeentries_search(const void *query_data, int ef, int query_k, int QL, int QR, int edge_limit, int entry_points, bool reuse_visited, bool strict_edge_budget)
{
    // 初始化候选集和结果集
    std::priority_queue<PFI, std::vector<PFI>, std::greater<PFI>> candidate_set;//最小堆
    std::priority_queue<PFI> top_candidates;//最大堆

    std::unique_ptr<searcher::Bitset<uint64_t>> bitset_visited;
    if (reuse_visited)
    {
        ++visited_tag_;
        if (visited_tag_ == 0)
        {
            std::fill(visited_tags_.begin(), visited_tags_.end(), 0);
            visited_tag_ = 1;
        }
    }
    else
    {
        bitset_visited.reset(new searcher::Bitset<uint64_t>(max_elements_));
    }

    auto is_visited = [&](int id) {
        return reuse_visited ? visited_tags_[id] == visited_tag_ : bitset_visited->get(id);
    };
    auto mark_visited = [&](int id) {
        if (reuse_visited)
            visited_tags_[id] = visited_tag_;
        else
            bitset_visited->set(id);
    };

    int span = QR - QL + 1;
    int actual_entry_points = std::max(1, std::min(entry_points, span));
    for (int ep = 0; ep < actual_entry_points; ep++)
    {
        int offset = (static_cast<long long>(ep) + 1) * span / (actual_entry_points + 1);
        int pid = QL + offset;
        if (pid > QR)
            pid = QR;
        if (is_visited(pid))
            continue;
        mark_visited(pid);

        char *ep_data = getDataByInternalId(pid);
        float dis = fstdistfunc_(query_data, ep_data, dist_func_param_);
        ++metric_distance_computations;
        candidate_set.emplace(dis, pid);
        top_candidates.emplace(dis, pid);
    }

    float lowerBound = top_candidates.top().first;//取top堆的最大值

    // 主搜索循环
    while (!candidate_set.empty())
    {

        // 取出候选集中距离最小的点
        auto current_point_pair = candidate_set.top();
        ++metric_hops;
        if (current_point_pair.first > lowerBound)
        {
            break;
        }
        candidate_set.pop();

        int current_pid = current_point_pair.second;

        int selected_count = 0;
        const auto &neighbors = neighbors_[current_pid];

        auto try_expand = [&](int neighbor_id) {
            if (neighbor_id < QL || neighbor_id > QR)
                return;
            if (strict_edge_budget && selected_count >= edge_limit)
                return;
            if (strict_edge_budget)
                selected_count++;
            if (is_visited(neighbor_id))
                return;
            if (!strict_edge_budget && selected_count >= edge_limit)
                return;
            if (!strict_edge_budget)
                selected_count++;

            mark_visited(neighbor_id);
            char *neighbor_data = getDataByInternalId(neighbor_id);

            float dis = fstdistfunc_(query_data, neighbor_data, dist_func_param_);
            ++metric_distance_computations;

            // 更新候选集和结果集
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
        };

        for (int neighbor_id : neighbors)
        {
            try_expand(neighbor_id);
            if (selected_count >= edge_limit)
                break;
        }
    }

    // 返回 Top-K 结果
    while (top_candidates.size() > query_k)
        top_candidates.pop();

    return top_candidates;
}


void search(std::vector<int> &SearchEF, std::string saveprefix, int edge_limit, int M_min_param = 8, float alpha_param = 0.20f, int entry_points = 3, bool reuse_visited = true, float query_m_scale = 1.0f, bool strict_edge_budget = false) {
    // edge_limit 作为基准 M 值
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

        // 遍历不同的 ef 参数
        for (auto ef : SearchEF) {
            int tp = 0;                // 正确邻居个数
            float searchtime = 0;      // 查询总时间
            metric_hops = 0;           // 搜索跳数累计
            metric_distance_computations = 0; // 距离计算次数累计

            // 对每个查询
            for (int i = 0; i < storage->query_nb; i++) {
                // 获取当前查询的范围
                auto rp = range.second[i];
                int ql = rp.first, qr = rp.second;

                // 计算查询范围占总范围的比例
                int total_range = storage->data_nb;  // 这里以数据点总数为总体范围
                float range_percentage = float(qr - ql + 1) / total_range;

                // 使用循环映射到查询层级
                // 对应层 i 的阈值为：0.75 * 2^(-i)
                int query_layer = 1;
                while (query_layer < 10) { // 假设最多10层
                    float threshold = 0.75f * std::pow(0.5f, query_layer);
                    if (range_percentage >= threshold)
                        break;
                    query_layer++;
                }

                // 【修改】：使用传入的参数计算动态 M 值
                int current_query_M = std::max(int(edge_limit / (1 + alpha_param * query_layer) * query_m_scale), M_min_param);

                // 开始计时
                timeval t1, t2;
                gettimeofday(&t1, NULL);

                // 执行搜索，传入动态计算的 current_query_M 作为扩展邻居数
                std::priority_queue<PFI> res = TopDown_nodeentries_search(
                    storage->query_points[i].data(), ef, storage->query_K, ql, qr, current_query_M, entry_points, reuse_visited, strict_edge_budget);

                // 结束计时
                gettimeofday(&t2, NULL);
                auto duration = GetTime(t1, t2);
                searchtime += duration;

                // 处理搜索结果
                std::map<int, int> record;
                while (!res.empty()) {
                    int result_id = res.top().second;
                    res.pop();

                    // 检查重复结果
                    if (record.count(result_id))
                        throw Exception("repetitive search results");
                    record[result_id] = 1;

                    // 判断结果是否正确
                    if (std::find(gt[i].begin(), gt[i].end(), result_id) != gt[i].end())
                        tp++;
                }
            }

            // 计算性能指标
            float recall = 1.0f * tp / (storage->query_nb * storage->query_K);
            float qps = storage->query_nb / searchtime;
            float dco = metric_distance_computations * 1.0f / storage->query_nb;
            float hop = metric_hops * 1.0f / storage->query_nb;

            HOP.push_back(hop);
            DCO.push_back(dco);
            QPS.push_back(qps);
            RECALL.push_back(recall);
        }

        // 将性能指标写入文件
        for (int i = 0; i < RECALL.size(); i++) {
            outfile << SearchEF[i] << "," << RECALL[i] << "," << QPS[i] << ","
                    << DCO[i] << "," << HOP[i] << std::endl;
        }
        outfile.close();
    }
}


    };
}
