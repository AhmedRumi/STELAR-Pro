// Dense fixed-backbone placement over the gene trees (stelar/dense_placement.hpp).
// Included inside backend.cu's anonymous namespace after placement.cuh.
//
// The host restricts each gene tree to the round's backbone copies (T_S) and
// resolves every query copy to an entry node, a flag and a meeting node. The
// device holds one table column per backbone vertex: the l, r counts of every
// T_S node bottom-up, then the across, left, right prefixes top-down. A query
// adds one or two table cells per copy, so the cost no longer grows with the
// depth of the gene trees or the number of observed partitions.

struct DenseCell32 {
    uint32_t x, y, z, w;
};
struct DenseCell64 {
    U64 x, y, z, w;
};
template <class Cell> __device__ __forceinline__ Cell dense_cell(U64 x, U64 y, U64 z, U64 w) {
    Cell c;
    c.x = decltype(c.x)(x), c.y = decltype(c.y)(y), c.z = decltype(c.z)(z), c.w = decltype(c.w)(w);
    return c;
}

struct DenseChunkView {
    const uint32_t *k;
    const uint64_t *node_base, *inner_base, *leaf_base;
    const uint32_t *rank, *order, *child, *kill_offsets, *kills;
    const uint8_t *spec;
};

// One gene tree per blockIdx.x, one backbone vertex per thread. The l and r
// counts share one word (16 bits each); a node's word is its children's less
// its kills, exact modulo 2^32 because the final counts fit. A thread reads
// and writes only its vertex's column.
template <class Cell>
__global__ void dense_tables_kernel(DenseChunkView c, uint32_t width, const uint32_t *wlo,
                                    const uint32_t *wmid, const uint32_t *whi, uint32_t *cnt,
                                    Cell *tab) {
    const uint32_t w = blockIdx.y * blockDim.x + threadIdx.x;
    if (w >= width)
        return;
    const uint32_t t = blockIdx.x, k = c.k[t];
    const uint64_t nb = c.node_base[t], ib = c.inner_base[t], lb = c.leaf_base[t];
    const uint32_t lo = wlo[w], mid = wmid[w], hi = whi[w];
    auto side = [&](uint32_t x) {
        return uint32_t(x >= lo && x < mid) | (uint32_t(x >= mid && x < hi) << 16);
    };
    auto at = [&](uint32_t v) { return (nb + v) * width + w; };
    for (uint32_t i = 0; i < k; ++i)
        cnt[at(i)] = side(c.rank[lb + i]);
    for (uint32_t i = 0; i + 1 < k; ++i) {
        const uint32_t v = c.order[ib + i], j = v - k;
        uint32_t x = cnt[at(c.child[2 * (ib + j)])] + cnt[at(c.child[2 * (ib + j) + 1])];
        for (uint32_t q = c.kill_offsets[ib + j]; q < c.kill_offsets[ib + j + 1]; ++q)
            x -= side(c.kills[q]);
        cnt[at(v)] = x;
    }
    const uint32_t root = c.order[ib + k - 2];
    {
        const uint32_t x = cnt[at(root)];
        tab[at(root)] = dense_cell<Cell>(0, 0, 0, U64(x & 0xffffu) * (x >> 16));
    }
    for (uint32_t i = k - 1; i-- > 0;) {
        const uint32_t v = c.order[ib + i], j = v - k;
        const Cell p = tab[at(v)];
        const U64 sp = c.spec[ib + j];
        const uint32_t a = c.child[2 * (ib + j)], b = c.child[2 * (ib + j) + 1];
        const uint32_t ca = cnt[at(a)], cb = cnt[at(b)];
        const U64 la = ca & 0xffffu, ra = ca >> 16, lb2 = cb & 0xffffu, rb = cb >> 16;
        tab[at(a)] = dense_cell<Cell>(p.x + sp * lb2 * rb, p.y + sp * la * rb, p.z + sp * lb2 * ra,
                                      la * ra);
        tab[at(b)] = dense_cell<Cell>(p.x + sp * la * ra, p.y + sp * lb2 * ra, p.z + sp * la * rb,
                                      lb2 * rb);
    }
}

// One query row per block, vertices over the threads. Each copy's sum is
// non-negative, so 64-bit modular accumulation is exact below the bound the
// host checks.
template <class Cell>
__global__ void dense_sum_kernel(uint32_t width, const uint32_t *row_offsets,
                                 const uint32_t *entry, const uint32_t *top, const Cell *tab,
                                 U64 *out) {
    const uint32_t row = blockIdx.x;
    const uint32_t c0 = row_offsets[row], c1 = row_offsets[row + 1];
    if (c0 == c1)
        return;
    for (uint32_t w = threadIdx.x; w < width; w += blockDim.x) {
        U64 a = 0, l = 0, r = 0;
        for (uint32_t c = c0; c < c1; ++c) {
            const uint32_t e = entry[c];
            const Cell x = tab[U64(e & 0x7fffffffu) * width + w];
            a += U64(x.x) + ((e >> 31) ? U64(x.w) : 0);
            l += U64(x.y);
            r += U64(x.z);
            const uint32_t above = top[c];
            if (above != UINT32_MAX) {
                const Cell y = tab[U64(above) * width + w];
                a -= U64(y.x);
                l -= U64(y.y);
                r -= U64(y.z);
            }
        }
        U64 *o = out + (U64(row) * width + w) * 3;
        o[0] += a;
        o[1] += l;
        o[2] += r;
    }
}

class CudaDensePlacement final : public CudaPlacement {
    const DenseForest &forest_;
    DenseBackbone backbone_;
    Config cfg_;
    uint32_t width_ = 0;
    size_t rows_ = 0, pass_rows_ = 0, pass_ = SIZE_MAX, chunk_budget_ = 0;
    bool wide_ = false;
    std::vector<int32_t> row_of_, pass_row_of_;
    std::vector<uint32_t> k_;
    std::vector<size_t> chunk_starts_;
    std::vector<DenseScratch> scratch_;
    std::vector<DenseTreePlan> plans_;
    std::vector<uint32_t> host_k_, host_rank_, host_order_, host_child_, host_koff_, host_kills_,
        host_row_offsets_, host_entry_, host_top_;
    std::vector<uint64_t> host_node_base_, host_inner_base_, host_leaf_base_;
    std::vector<uint8_t> host_spec_;
    std::vector<U64> host_out_;
    DeviceArray<uint32_t> wlo_, wmid_, whi_, k_dev_, rank_, order_, child_, koff_, kills_,
        row_offsets_, entry_, top_, cnt_;
    DeviceArray<uint64_t> node_base_, inner_base_, leaf_base_;
    DeviceArray<uint8_t> spec_;
    DeviceArray<DenseCell32> tab32_;
    DeviceArray<DenseCell64> tab64_;
    DeviceArray<U64> out_;
    std::mutex mutex_;
    double host_seconds_ = 0, device_seconds_ = 0;
    size_t terms_ = 0, nodes_ = 0;

    size_t cell_bytes() const {
        return wide_ ? sizeof(DenseCell64) : sizeof(DenseCell32);
    }
    size_t tree_bytes(size_t t) const {
        const size_t k = k_[t], leaves = forest_.offsets[t + 1] - forest_.offsets[t];
        if (k < 2)
            return 0;
        const size_t nodes = 2 * k - 1;
        return add_size(multiply_size(multiply_size(nodes, width_), cell_bytes() + sizeof(uint32_t)),
                        add_size(multiply_size(k, 64), multiply_size(leaves - k, 8)));
    }

    void compute_pass(size_t pass) {
        const auto host_start = std::chrono::steady_clock::now();
        double host = 0;
        const size_t lo = pass * pass_rows_, hi = std::min(rows_, lo + pass_rows_), count = hi - lo;
        for (Id s = 0; s < forest_.taxa; ++s) {
            const int32_t row = row_of_[s];
            pass_row_of_[s] = row >= 0 && size_t(row) >= lo && size_t(row) < hi ? int32_t(row - lo) : -1;
        }
        out_.clear(multiply_size(multiply_size(count, width_), 3));
        host += std::chrono::duration<double>(std::chrono::steady_clock::now() - host_start).count();
        for (size_t chunk = 0; chunk + 1 < chunk_starts_.size(); ++chunk) {
            const auto start = std::chrono::steady_clock::now();
            const size_t t0 = chunk_starts_[chunk], t1 = chunk_starts_[chunk + 1];
            std::vector<size_t> trees;
            for (size_t t = t0; t < t1; ++t)
                if (k_[t] >= 2)
                    trees.push_back(t);
            if (trees.empty())
                continue;
            if (plans_.size() < trees.size())
                plans_.resize(trees.size());
            std::atomic<size_t> next{0};
            parallel_for(scratch_.size(), int(scratch_.size()), [&](size_t worker) {
                for (size_t i; (i = next++) < trees.size();)
                    scratch_[worker].plan(forest_, trees[i], backbone_, pass_row_of_, plans_[i]);
            });
            host_k_.clear();
            host_node_base_.clear();
            host_inner_base_.clear();
            host_leaf_base_.clear();
            uint64_t nodes = 0, inner = 0, leaves = 0, kills = 0, terms = 0;
            for (size_t i = 0; i < trees.size(); ++i) {
                const DenseTreePlan &plan = plans_[i];
                if (plan.k != k_[trees[i]])
                    throw std::logic_error("dense placement backbone copy count changed");
                host_k_.push_back(plan.k);
                host_node_base_.push_back(nodes);
                host_inner_base_.push_back(inner);
                host_leaf_base_.push_back(leaves);
                nodes += 2 * plan.k - 1;
                inner += plan.k - 1;
                leaves += plan.k;
                kills += plan.kills.size();
                terms += plan.terms.size();
            }
            if (nodes >= 0x7fffffffu || kills >= UINT32_MAX || terms >= UINT32_MAX)
                throw std::length_error("dense placement chunk exceeds 32-bit indices");
            host_rank_.resize(leaves);
            host_order_.resize(inner);
            host_child_.resize(2 * inner);
            host_spec_.resize(inner);
            host_koff_.resize(inner + 1);
            host_kills_.resize(kills);
            host_row_offsets_.assign(count + 1, 0);
            for (size_t i = 0; i < trees.size(); ++i)
                for (const DenseTerm &term : plans_[i].terms)
                    ++host_row_offsets_[term.row + 1];
            for (size_t r = 0; r < count; ++r)
                host_row_offsets_[r + 1] += host_row_offsets_[r];
            host_entry_.resize(terms);
            host_top_.resize(terms);
            {
                std::vector<uint32_t> kill_base(trees.size() + 1, 0);
                for (size_t i = 0; i < trees.size(); ++i)
                    kill_base[i + 1] = kill_base[i] + uint32_t(plans_[i].kills.size());
                parallel_for(trees.size(), cfg_.threads, [&](size_t i) {
                    const DenseTreePlan &plan = plans_[i];
                    const uint64_t ib = host_inner_base_[i];
                    std::copy(plan.rank.begin(), plan.rank.end(), host_rank_.begin() + host_leaf_base_[i]);
                    std::copy(plan.order.begin(), plan.order.end(), host_order_.begin() + ib);
                    std::copy(plan.child.begin(), plan.child.end(), host_child_.begin() + 2 * ib);
                    std::copy(plan.spec.begin(), plan.spec.end(), host_spec_.begin() + ib);
                    for (uint32_t j = 0; j + 1 < plan.k; ++j)
                        host_koff_[ib + j] = kill_base[i] + plan.kill_offsets[j];
                    std::copy(plan.kills.begin(), plan.kills.end(), host_kills_.begin() + kill_base[i]);
                });
                host_koff_[inner] = kill_base.back();
            }
            {
                std::vector<uint32_t> fill(host_row_offsets_.begin(), host_row_offsets_.end() - 1);
                for (size_t i = 0; i < trees.size(); ++i) {
                    const uint32_t base = uint32_t(host_node_base_[i]);
                    for (const DenseTerm &term : plans_[i].terms) {
                        const uint32_t at = fill[term.row]++;
                        host_entry_[at] = (term.entry & 0x80000000u) | (base + (term.entry & 0x7fffffffu));
                        host_top_[at] = term.top == UINT32_MAX ? UINT32_MAX : base + term.top;
                    }
                }
            }
            host += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            const auto device_start = std::chrono::steady_clock::now();
            k_dev_.upload(host_k_);
            node_base_.upload(host_node_base_);
            inner_base_.upload(host_inner_base_);
            leaf_base_.upload(host_leaf_base_);
            rank_.upload(host_rank_);
            order_.upload(host_order_);
            child_.upload(host_child_);
            spec_.upload(host_spec_);
            koff_.upload(host_koff_);
            kills_.upload(host_kills_);
            row_offsets_.upload(host_row_offsets_);
            entry_.upload(host_entry_);
            top_.upload(host_top_);
            const size_t cells = multiply_size(nodes, width_);
            cnt_.reserve(cells);
            const DenseChunkView view{k_dev_.data(), node_base_.data(), inner_base_.data(),
                                      leaf_base_.data(), rank_.data(), order_.data(), child_.data(),
                                      koff_.data(), kills_.data(), spec_.data()};
            const unsigned table_threads = 128;
            const dim3 table_grid(unsigned(trees.size()), (width_ + table_threads - 1) / table_threads);
            const unsigned sum_threads = std::min(256u, (width_ + 31) / 32 * 32);
            if (wide_) {
                tab64_.reserve(cells);
                dense_tables_kernel<<<table_grid, table_threads>>>(view, width_, wlo_.data(), wmid_.data(),
                                                                   whi_.data(), cnt_.data(), tab64_.data());
                check(cudaGetLastError(), "launch dense placement tables");
                dense_sum_kernel<<<unsigned(count), sum_threads>>>(width_, row_offsets_.data(), entry_.data(),
                                                                   top_.data(), tab64_.data(), out_.data());
            } else {
                tab32_.reserve(cells);
                dense_tables_kernel<<<table_grid, table_threads>>>(view, width_, wlo_.data(), wmid_.data(),
                                                                   whi_.data(), cnt_.data(), tab32_.data());
                check(cudaGetLastError(), "launch dense placement tables");
                dense_sum_kernel<<<unsigned(count), sum_threads>>>(width_, row_offsets_.data(), entry_.data(),
                                                                   top_.data(), tab32_.data(), out_.data());
            }
            check(cudaGetLastError(), "launch dense placement sums");
            device_seconds_ +=
                std::chrono::duration<double>(std::chrono::steady_clock::now() - device_start).count();
            terms_ += terms;
            nodes_ += nodes;
        }
        const auto sync_start = std::chrono::steady_clock::now();
        check(cudaDeviceSynchronize(), "dense placement");
        device_seconds_ +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - sync_start).count();
        host_seconds_ += host;
        pass_ = pass;
    }

  public:
    CudaDensePlacement(const DenseForest &forest, const std::vector<Id> &leaves,
                       const std::vector<PlacementBranch> &branches,
                       const std::vector<Id> &queries, const Config &cfg)
        : forest_(forest), backbone_(make_dense_backbone(forest.taxa, leaves, branches)), cfg_(cfg) {
        width_ = backbone_.width();
        rows_ = queries.size();
        if (rows_ >= size_t(INT32_MAX))
            throw std::length_error("dense placement has too many queries");
        row_of_.assign(forest_.taxa, -1);
        pass_row_of_.assign(forest_.taxa, -1);
        for (size_t i = 0; i < rows_; ++i) {
            if (queries[i] >= forest_.taxa || backbone_.rank[queries[i]] >= 0 || row_of_[queries[i]] >= 0)
                throw std::invalid_argument("invalid dense placement query");
            row_of_[queries[i]] = int32_t(i);
        }
        const size_t trees = forest_.trees();
        k_.assign(trees, 0);
        parallel_for(trees, cfg_.threads, [&](size_t t) {
            uint32_t k = 0;
            for (uint64_t at = forest_.offsets[t]; at < forest_.offsets[t + 1]; ++at)
                k += backbone_.rank[forest_.species[at]] >= 0;
            k_[t] = k;
        });
        // One copy's root-path sum is at most C_L * C_R <= k^2 / 4 for the k
        // backbone copies of its tree: 32-bit cells while k <= 131071. A
        // query's total is then at most sum_t L_t * k_t^2 / 4.
        long double bound = 0;
        for (size_t t = 0; t < trees; ++t) {
            wide_ = wide_ || k_[t] > 131071;
            bound += (long double)(forest_.offsets[t + 1] - forest_.offsets[t]) * k_[t] * k_[t] / 4;
        }
        if (bound >= 9.2e18L)
            throw std::length_error("dense placement totals may exceed 64 bits");
        const size_t capacity = placement_budget(cfg_);
        const size_t row_bytes = multiply_size(width_, 3 * sizeof(U64));
        pass_rows_ = std::max<size_t>(1, std::min(rows_, (capacity / 2) / std::max<size_t>(1, row_bytes)));
        chunk_budget_ = capacity - std::min(capacity, add_size(multiply_size(pass_rows_, row_bytes),
                                                                multiply_size(pass_rows_ + 1, 4)));
        chunk_starts_.push_back(0);
        size_t used = 0;
        for (size_t t = 0; t < trees; ++t) {
            const size_t bytes = tree_bytes(t);
            if (bytes > chunk_budget_)
                throw std::length_error("dense placement gene tree exceeds the CUDA budget");
            if (used + bytes > chunk_budget_) {
                chunk_starts_.push_back(t);
                used = 0;
            }
            used += bytes;
        }
        chunk_starts_.push_back(trees);
        wlo_.upload(backbone_.lo);
        wmid_.upload(backbone_.mid);
        whi_.upload(backbone_.hi);
        const int workers = std::max(1, cfg_.threads);
        scratch_.resize(size_t(workers));
        // Compute the first pass here, so that an allocation failure leaves
        // the caller free to choose another scorer.
        if (rows_)
            compute_pass(0);
        log(cfg_, "CUDA dense placement: " + std::to_string(width_) + " backbone vertices, " +
                      std::to_string(rows_) + " queries in " +
                      std::to_string((rows_ + pass_rows_ - 1) / std::max<size_t>(1, pass_rows_)) +
                      " pass(es), " + std::to_string(chunk_starts_.size() - 1) + " tree chunk(s), " +
                      std::to_string(8 * (wide_ ? 8 : 4)) + "-bit table cells");
    }
    ~CudaDensePlacement() override {
        if (pass_ != SIZE_MAX)
            log(cfg_, "CUDA dense placement tables and sums: " + std::to_string(nodes_) +
                          " T_S nodes, " + std::to_string(terms_) + " copy terms; host " +
                          std::to_string(host_seconds_) + " s, device " +
                          std::to_string(device_seconds_) + " s");
    }

    std::vector<std::vector<PlacementNodeTotals>> evaluate(const std::vector<Id> &queries) override {
        std::lock_guard<std::mutex> guard(mutex_);
        std::vector<std::vector<PlacementNodeTotals>> result;
        fill(queries, result);
        return result;
    }
    const std::vector<std::vector<PlacementNodeTotals>> &evaluate_reused(
        const std::vector<Id> &queries) override {
        std::lock_guard<std::mutex> guard(mutex_);
        fill(queries, reused_);
        return reused_;
    }

  private:
    // Writes the totals of the queries into `result`. Every call writes the
    // same output nodes and leaves the other nodes of a row zero, so a row
    // this scorer filled before is reused without clearing.
    void fill(const std::vector<Id> &queries, std::vector<std::vector<PlacementNodeTotals>> &result) {
        std::vector<size_t> rows(queries.size());
        for (size_t q = 0; q < queries.size(); ++q) {
            if (queries[q] >= forest_.taxa || row_of_[queries[q]] < 0)
                throw std::invalid_argument("invalid dense placement species");
            rows[q] = size_t(row_of_[queries[q]]);
        }
        result.resize(queries.size());
        for (auto &row : result)
            if (row.size() != backbone_.outputs)
                row.assign(backbone_.outputs, PlacementNodeTotals{{0, 0, 0}});
        const size_t row_values = size_t(width_) * 3;
        for (size_t begin = 0; begin < queries.size();) {
            const size_t pass = rows[begin] / pass_rows_;
            if (pass != pass_)
                compute_pass(pass);
            size_t end = begin + 1;
            while (end < queries.size() && rows[end] == rows[end - 1] + 1 && rows[end] / pass_rows_ == pass)
                ++end;
            const size_t first = rows[begin] - pass * pass_rows_;
            host_out_.resize((end - begin) * row_values);
            if (!host_out_.empty())
                check(cudaMemcpy(host_out_.data(), out_.data() + first * row_values,
                                 host_out_.size() * sizeof(U64), cudaMemcpyDeviceToHost),
                      "download dense placement sums");
            for (size_t q = begin; q < end; ++q)
                for (uint32_t w = 0; w < width_; ++w) {
                    const U64 *value = &host_out_[((q - begin) * width_ + w) * 3];
                    result[q][backbone_.output[w]] = {{Score(value[0]), Score(value[1]), Score(value[2])}};
                }
            begin = end;
        }
    }
};
