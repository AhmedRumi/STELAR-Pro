// Exact fixed-backbone triplet placement. Included inside backend.cu's
// anonymous namespace so the normal CUDA ownership/error helpers are shared.
// The source is the same distinct-species child CSR used by the colour scorer.
// Only selected backbone ranks are resident; no species-pair slice is built.

// Independent limb additions implement addition modulo 2^128. A carry is
// applied once for each low-limb wrap; no consumer reads either limb before
// the kernel completes. This also permits exact subtractive child corrections
// in any scheduling order, with no floating-point or overflowing 64-bit score.
__device__ __forceinline__ void sparse_placement_add(U128 *out, U128 value) {
    if (!value.lo && !value.hi) return;
    U64 old = atomicAdd(&out->lo, value.lo);
    atomicAdd(&out->hi, value.hi + (old > ~value.lo));
}
template <class Count> __global__ void sparse_placement_kernel(
    const SparsePlacementBaseRow<Count> *bases, const uint64_t *part_offsets,
    const SparsePlacementChildRow<Count> *details, const uint64_t *child_offsets,
    const SparsePlacementJob *jobs, size_t count, size_t outputs, U128 *result) {
    constexpr unsigned lanes = 8;
    size_t job_id = size_t(blockIdx.x) * (blockDim.x / lanes) + threadIdx.x / lanes;
    if (job_id >= count) return;
    const unsigned lane = threadIdx.x % lanes;
    const SparsePlacementJob job = jobs[job_id];
    U128 *out = result + size_t(job.query) * outputs * 3;
    for (uint64_t at = part_offsets[job.part] + lane;
         at < part_offsets[job.part + 1]; at += lanes) {
        auto row = bases[at];
        sparse_placement_add(out + size_t(row.node) * 3, product128(row.across, job.frequency));
    }
    if (job.child != none)
        for (uint64_t at = child_offsets[job.child] + lane;
             at < child_offsets[job.child + 1]; at += lanes) {
            auto row = details[at];
            U128 remove = product128(row.remove, job.frequency);
            if (remove.lo || remove.hi) {
                U128 negative{~remove.lo + 1, ~remove.hi + (remove.lo == 0)};
                sparse_placement_add(out + size_t(row.node) * 3, negative);
            }
            sparse_placement_add(out + size_t(row.node) * 3 + 1, product128(row.left, job.frequency));
            sparse_placement_add(out + size_t(row.node) * 3 + 2, product128(row.right, job.frequency));
        }
}

template <class Count> class CudaSparsePlacement final : public CudaPlacement {
    std::shared_ptr<const SparsePlacementData<Count>> plan_;
    Config cfg_;
    size_t capacity_, static_bytes_;
    DeviceArray<SparsePlacementBaseRow<Count>> bases_;
    DeviceArray<SparsePlacementChildRow<Count>> details_;
    DeviceArray<uint64_t> parts_, children_;
    DeviceArray<SparsePlacementJob> jobs_;
    DeviceArray<U128> output_;
    std::vector<SparsePlacementJob> host_jobs_;
    std::vector<U128> host_output_;
    std::mutex mutex_;
  public:
    CudaSparsePlacement(std::shared_ptr<const SparsePlacementData<Count>> plan, const Config &cfg)
        : plan_(std::move(plan)), cfg_(cfg), capacity_(budget(cfg, cfg.gpu_treewalk_cap_mb)) {
        static_bytes_ = multiply_size(plan_->bases.size(), sizeof(plan_->bases[0]));
        static_bytes_ = add_size(static_bytes_, multiply_size(plan_->details.size(), sizeof(plan_->details[0])));
        static_bytes_ = add_size(static_bytes_, multiply_size(
            plan_->part_offsets.size() + plan_->child_offsets.size(), sizeof(uint64_t)));
        const size_t one_output = multiply_size(plan_->output_nodes, 3 * sizeof(U128));
        if (add_size(static_bytes_, add_size(one_output, sizeof(SparsePlacementJob))) > capacity_)
            throw std::length_error("sparse placement device plan exceeds CUDA cap");
        bases_.upload(plan_->bases);
        details_.upload(plan_->details);
        parts_.upload(plan_->part_offsets);
        children_.upload(plan_->child_offsets);
        log(cfg_, "CUDA sparse virtual-tree placement: " + std::to_string(plan_->part_ids.size()) +
            " relevant partitions, " + std::to_string(plan_->virtual_forks) + " virtual forks, " +
            std::to_string(plan_->bases.size()) + " shared rows, " +
            std::to_string(plan_->details.size()) + " child rows, " +
            std::to_string(static_bytes_) + " device bytes; " +
            std::to_string(8 * sizeof(Count)) + "-bit coefficients, exact 128-bit scores");
    }
    std::vector<std::vector<PlacementNodeTotals>> evaluate(const std::vector<Id> &queries) override {
        std::lock_guard<std::mutex> guard(mutex_);
        std::vector<std::vector<PlacementNodeTotals>> result;
        result.reserve(queries.size());
        for (size_t q = 0; q < queries.size(); ++q) {
            // Validate before launching any work, including empty evidence.
            if (queries[q] >= plan_->index.taxa || std::binary_search(
                    plan_->selected.begin(), plan_->selected.end(), queries[q]))
                throw std::invalid_argument("invalid sparse placement species");
            result.emplace_back(plan_->output_nodes);
        }
        const size_t one_output = multiply_size(plan_->output_nodes, 3 * sizeof(U128));
        if (queries.empty() || !one_output || plan_->part_ids.empty()) return result;
        const size_t remaining = capacity_ - static_bytes_;
        const size_t tile = std::min({queries.size(), size_t(512),
            std::max(size_t(1), (remaining / 2) / one_output)});
        const size_t output_bytes = multiply_size(tile, one_output);
        const size_t jobs = std::min(size_t(1) << 20,
            (remaining - output_bytes) / sizeof(SparsePlacementJob));
        if (!jobs) throw std::length_error("sparse CUDA placement cannot fit a job");
        // Release old capacities when a differently sized batch changes quotas.
        if (output_.bytes() != output_bytes) output_.release();
        if (jobs_.bytes() > jobs * sizeof(SparsePlacementJob)) jobs_.release();
        output_.reserve(output_bytes / sizeof(U128));
        jobs_.reserve(jobs);
        host_jobs_.reserve(jobs);
        host_output_.resize(output_bytes / sizeof(U128));
        for (size_t begin = 0; begin < queries.size(); begin += tile) {
            const size_t count = std::min(tile, queries.size() - begin);
            output_.clear(count * one_output / sizeof(U128));
            host_jobs_.clear();
            auto flush = [&] {
                if (host_jobs_.empty()) return;
                jobs_.upload(host_jobs_);
                sparse_placement_kernel<<<unsigned((host_jobs_.size() + 31) / 32), block_size>>>(
                    bases_.data(), parts_.data(), details_.data(), children_.data(), jobs_.data(),
                    host_jobs_.size(), plan_->output_nodes, output_.data());
                check(cudaGetLastError(), "launch sparse virtual-tree placement");
                host_jobs_.clear();
            };
            for (Id q = 0; q < count; ++q)
                plan_->jobs(queries[begin + q], q, [&](const SparsePlacementJob &job) {
                    host_jobs_.push_back(job);
                    if (host_jobs_.size() == jobs) flush();
                });
            flush();
            output_.download(host_output_.data(), count * one_output / sizeof(U128));
            for (size_t q = 0; q < count; ++q)
                for (size_t node = 0; node < plan_->output_nodes; ++node)
                    for (size_t k = 0; k < 3; ++k) {
                        const auto value = host_output_[3 * (q * plan_->output_nodes + node) + k];
                        result[begin + q][node][k] = (Score(value.hi) << 64) | value.lo;
                    }
        }
        return result;
    }
};

struct PlacementRankBranch {
    uint32_t output, left_lo, left_hi, right_lo, right_hi;
};
struct PlacementRankJob {
    Id child, part;
};
struct PlacementCounts {
    uint32_t left, right;
};
__device__ __forceinline__ uint64_t placement_lower_bound(const uint32_t *ranks,
                                                         uint64_t lo, uint64_t hi,
                                                         uint32_t value) {
    while (lo < hi) {
        uint64_t mid = lo + ((hi - lo) >> 1);
        if (ranks[mid] < value)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo;
}
__global__ void placement_counts_kernel(const uint64_t *offsets, const uint32_t *ranks,
                                        size_t children, const PlacementRankBranch *branches,
                                        size_t begin, size_t count, PlacementCounts *counts) {
    size_t child = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    size_t branch = blockIdx.y;
    if (child >= children || branch >= count)
        return;
    PlacementRankBranch b = branches[begin + branch];
    uint64_t lo = offsets[child], hi = offsets[child + 1];
    // Both descendant intervals are disjoint and contiguous in backbone DFS
    // order. Bounds count species even when the original gene has many copies.
    uint64_t ll = placement_lower_bound(ranks, lo, hi, b.left_lo);
    uint64_t lh = placement_lower_bound(ranks, ll, hi, b.left_hi);
    uint64_t rl = placement_lower_bound(ranks, lo, hi, b.right_lo);
    uint64_t rh = placement_lower_bound(ranks, rl, hi, b.right_hi);
    counts[branch * children + child] = {uint32_t(lh - ll), uint32_t(rh - rl)};
}
__global__ void placement_totals_kernel(const PlacementCounts *counts, size_t children,
                                        const Id *parts, const uint32_t *frequencies,
                                        const PlacementRankJob *jobs, const uint64_t *offsets,
                                        const PlacementRankBranch *branches, size_t begin,
                                        size_t count, size_t outputs, U128 *result) {
    size_t branch = blockIdx.x, query = blockIdx.y;
    if (branch >= count)
        return;
    const PlacementCounts *row = counts + branch * children;
    U128 across{0, 0}, left{0, 0}, right{0, 0};
    for (uint64_t at = offsets[query] + threadIdx.x; at < offsets[query + 1];
         at += blockDim.x) {
        PlacementRankJob job = jobs[at];
        PlacementCounts inside = row[job.child];
        U64 outside_left = 0, outside_right = 0;
        for (Id child = parts[job.part]; child < parts[job.part + 1]; ++child) {
            if (child == job.child)
                continue;
            PlacementCounts outside = row[child];
            // Every occurrence of x in a different child is intentionally a
            // separate job. This preserves overlapping child sets/polytomies.
            across = plus128(across, scale128(product128(outside.left, outside.right),
                                              frequencies[job.part]));
            outside_left += outside.left;
            outside_right += outside.right;
        }
        left = plus128(left, scale128(product128(inside.left, outside_right),
                                      frequencies[job.part]));
        right = plus128(right, scale128(product128(inside.right, outside_left),
                                        frequencies[job.part]));
    }
    __shared__ U128 sums[3][block_size];
    sums[0][threadIdx.x] = across;
    sums[1][threadIdx.x] = left;
    sums[2][threadIdx.x] = right;
    __syncthreads();
    for (unsigned stride = blockDim.x / 2; stride; stride >>= 1) {
        if (threadIdx.x < stride)
            for (unsigned score = 0; score < 3; ++score)
                sums[score][threadIdx.x] =
                    plus128(sums[score][threadIdx.x], sums[score][threadIdx.x + stride]);
        __syncthreads();
    }
    if (!threadIdx.x) {
        // One block owns each (query, branch). Job stages run in stream order,
        // so exact two-limb addition needs no contended device atomics.
        U128 *out = result + 3 * (query * outputs + branches[begin + branch].output);
        for (unsigned score = 0; score < 3; ++score)
            out[score] = plus128(out[score], sums[score][0]);
    }
}
class CudaPlacementImpl final : public CudaPlacement {
    PlacementIndexView index_;
    Config config_;
    size_t output_nodes_ = 0, child_count_ = 0, capacity_ = 0, static_bytes_ = 0;
    std::vector<Id> selected_;
    std::vector<PlacementRankBranch> branches_;
    DeviceArray<Id> parts_;
    DeviceArray<uint32_t> frequency_, ranks_;
    DeviceArray<uint64_t> rank_offsets_, job_offsets_;
    DeviceArray<PlacementRankBranch> device_branches_;
    DeviceArray<PlacementRankJob> jobs_;
    DeviceArray<PlacementCounts> counts_;
    DeviceArray<U128> output_;
    std::vector<PlacementRankJob> host_jobs_;
    std::vector<uint64_t> host_job_offsets_;
    std::vector<U128> host_output_;
    bool cached_counts_ = false;
    std::mutex mutex_;

    void prepare_counts(size_t begin, size_t count) {
        counts_.reserve(multiply_size(count, child_count_));
        if (!count || !child_count_)
            return;
        size_t blocks = (child_count_ + block_size - 1) / block_size;
        if (blocks > UINT32_MAX || count > 65535)
            throw std::length_error("CUDA placement rank tile exceeds launch range");
        placement_counts_kernel<<<dim3(unsigned(blocks), unsigned(count)), block_size>>>(
            rank_offsets_.data(), ranks_.data(), child_count_, device_branches_.data(),
            begin, count, counts_.data());
        check(cudaGetLastError(), "prepare fixed-backbone placement rank counts");
    }

    void launch_jobs(size_t branch_begin, size_t branch_count, size_t queries) {
        if (host_jobs_.empty() || !branch_count)
            return;
        jobs_.upload(host_jobs_);
        job_offsets_.upload(host_job_offsets_);
        placement_totals_kernel<<<dim3(unsigned(branch_count), unsigned(queries)), block_size>>>(
            counts_.data(), child_count_, parts_.data(), frequency_.data(), jobs_.data(),
            job_offsets_.data(), device_branches_.data(), branch_begin, branch_count,
            output_nodes_, output_.data());
        check(cudaGetLastError(), "launch aggregate fixed-backbone triplet placement");
    }

  public:
    CudaPlacementImpl(const PlacementIndexView &index, const std::vector<Id> &backbone,
                      const std::vector<PlacementBranch> &branches, const Config &cfg)
        : index_(index), config_(cfg), output_nodes_(branches.size()),
          child_count_(index.part_of_child.size()), selected_(backbone) {
        if (backbone.size() > UINT32_MAX || branches.size() > UINT32_MAX ||
            index.parts.empty() || index.parts.back() != child_count_ ||
            index.parts.size() != index.frequency.size() + 1 ||
            index.offsets.size() != index.taxa + 1)
            throw std::invalid_argument("invalid fixed-backbone CUDA placement index");
        std::sort(selected_.begin(), selected_.end());
        if ((!selected_.empty() && selected_.back() >= index.taxa) ||
            std::adjacent_find(selected_.begin(), selected_.end()) != selected_.end())
            throw std::invalid_argument("invalid or repeated backbone placement species");
        for (size_t id = 0; id < branches.size(); ++id) {
            const auto &b = branches[id];
            if (b.left_lo > b.left_hi || b.right_lo > b.right_hi ||
                b.left_hi > backbone.size() || b.right_hi > backbone.size() ||
                (b.left_hi > b.left_lo && b.right_hi > b.right_lo &&
                 b.left_lo < b.right_hi && b.right_lo < b.left_hi))
                throw std::invalid_argument("invalid backbone child intervals");
            if (b.left_lo != b.left_hi && b.right_lo != b.right_hi)
                branches_.push_back({uint32_t(id), b.left_lo, b.left_hi, b.right_lo, b.right_hi});
        }
        capacity_ = budget(cfg, cfg.gpu_treewalk_cap_mb);
        size_t rank_count = 0;
        for (Id taxon : backbone)
            rank_count = add_size(rank_count, size_t(index.offsets[taxon + 1] - index.offsets[taxon]));
        static_bytes_ = add_size(
            multiply_size(index.parts.size(), sizeof(Id)),
            add_size(multiply_size(index.frequency.size(), sizeof(uint32_t)),
                     add_size(multiply_size(child_count_ + 1, sizeof(uint64_t)),
                              add_size(multiply_size(rank_count, sizeof(uint32_t)),
                                       multiply_size(branches_.size(), sizeof(PlacementRankBranch))))));
        // Leave room for at least one bounded child-count tile, query output,
        // and job stage. Oversized backbones use the exact CPU colour path.
        size_t one_counts = multiply_size(child_count_, sizeof(PlacementCounts));
        size_t one_output = multiply_size(output_nodes_, 3 * sizeof(U128));
        if (static_bytes_ > capacity_ / 2 ||
            add_size(static_bytes_, add_size(one_counts, one_output)) > capacity_ * 3 / 4)
            throw std::runtime_error("fixed-backbone CUDA placement index exceeds configured cap");
        std::vector<uint64_t> offsets(child_count_ + 1, 0);
        for (Id taxon : backbone)
            for (uint64_t at = index.offsets[taxon]; at < index.offsets[taxon + 1]; ++at)
                ++offsets.at(size_t(index.memberships[at]) + 1);
        for (size_t child = 1; child < offsets.size(); ++child)
            offsets[child] += offsets[child - 1];
        std::vector<uint32_t> ranks(rank_count);
        std::vector<uint64_t> cursor = offsets;
        for (uint32_t rank = 0; rank < backbone.size(); ++rank) {
            Id taxon = backbone[rank];
            for (uint64_t at = index.offsets[taxon]; at < index.offsets[taxon + 1]; ++at) {
                Id child = index.memberships[at];
                ranks[cursor[child]++] = rank;
            }
        }
        parts_.upload(index.parts);
        frequency_.upload(index.frequency);
        rank_offsets_.upload(offsets);
        ranks_.upload(ranks);
        device_branches_.upload(branches_);
        // Cache only modest complete tables. Larger backbones use bounded
        // tiles rather than a child-by-backbone dense resident allocation.
        size_t full_counts = multiply_size(one_counts, branches_.size());
        if (full_counts <= std::min(size_t(64) << 20, capacity_ / 4) &&
            add_size(static_bytes_, full_counts) <= capacity_ / 2 && branches_.size() <= 65535) {
            prepare_counts(0, branches_.size());
            cached_counts_ = true;
        }
        log(config_, "CUDA aggregate triplet placement: " + std::to_string(backbone.size()) +
                         " backbone species, " + std::to_string(rank_count) +
                         " sparse child ranks, " + std::to_string(static_bytes_ >> 20) +
                         " MiB static index" + (cached_counts_ ? ", cached rank counts" : ", tiled rank counts"));
    }

    std::vector<std::vector<PlacementNodeTotals>> evaluate(const std::vector<Id> &queries) override {
        std::lock_guard<std::mutex> guard(mutex_);
        std::vector<std::vector<PlacementNodeTotals>> result;
        result.reserve(queries.size());
        for (Id taxon : queries) {
            if (taxon >= index_.taxa || std::binary_search(selected_.begin(), selected_.end(), taxon))
                throw std::invalid_argument("invalid focused placement species");
            result.emplace_back(output_nodes_);
        }
        if (queries.empty() || branches_.empty() || !child_count_)
            return result;
        size_t one_output = multiply_size(output_nodes_, 3 * sizeof(U128));
        size_t count_bytes = multiply_size(child_count_, sizeof(PlacementCounts));
        size_t remaining = capacity_ - static_bytes_;
        size_t query_tile = std::min({queries.size(), size_t(512),
                                     std::max(size_t(1), (remaining / 4) / one_output)});
        size_t output_bytes = multiply_size(query_tile, one_output);
        // Child counts are independent of queries. Keep their streaming tile
        // modest even on a large GPU: extra simultaneous nodes consume VRAM
        // without reducing the total number of membership/count operations.
        size_t count_quota = std::min(size_t(64) << 20, remaining / 3);
        size_t branch_tile = cached_counts_ ? branches_.size() :
            std::min({branches_.size(), size_t(16), std::max(size_t(1), count_quota / count_bytes)});
        size_t live_counts = cached_counts_ ? counts_.bytes() : multiply_size(branch_tile, count_bytes);
        size_t fixed = add_size(static_bytes_, add_size(output_bytes,
                        add_size(live_counts, multiply_size(query_tile + 1, sizeof(uint64_t)))));
        if (fixed >= capacity_)
            throw std::runtime_error("aggregate placement scratch exceeds configured CUDA cap");
        size_t job_capacity = std::min(size_t(1) << 20,
                                      (capacity_ - fixed) / sizeof(PlacementRankJob));
        if (!job_capacity)
            throw std::runtime_error("CUDA placement cap cannot hold one membership job");
        // reserve() deliberately keeps capacity. A later larger query batch
        // needs more output but fewer job slots, so release obsolete scratch
        // capacities before allocating its new balance. Otherwise the maxima
        // of two individually capped batches could coexist above the cap.
        const size_t offset_bytes = multiply_size(query_tile + 1, sizeof(uint64_t));
        const size_t job_bytes = multiply_size(job_capacity, sizeof(PlacementRankJob));
        if (output_.bytes() != output_bytes)
            output_.release();
        if (!cached_counts_ && counts_.bytes() != live_counts)
            counts_.release();
        if (job_offsets_.bytes() != offset_bytes)
            job_offsets_.release();
        if (jobs_.bytes() > job_bytes)
            jobs_.release();
        output_.reserve(multiply_size(query_tile, output_nodes_ * 3));
        jobs_.reserve(job_capacity);
        job_offsets_.reserve(query_tile + 1);
        if (!cached_counts_)
            counts_.reserve(multiply_size(branch_tile, child_count_));
        host_jobs_.reserve(job_capacity);
        host_output_.resize(multiply_size(query_tile, output_nodes_ * 3));
        for (size_t qb = 0; qb < queries.size(); qb += query_tile) {
            size_t count = std::min(query_tile, queries.size() - qb);
            output_.clear(multiply_size(count, output_nodes_ * 3));
            for (size_t nb = 0; nb < branches_.size(); nb += branch_tile) {
                size_t nc = std::min(branch_tile, branches_.size() - nb);
                if (!cached_counts_)
                    prepare_counts(nb, nc);
                size_t query = 0;
                uint64_t position = index_.offsets[queries[qb]];
                while (query < count) {
                    host_jobs_.clear();
                    host_job_offsets_.assign(count + 1, 0);
                    for (size_t q = 0; q < count; ++q) {
                        host_job_offsets_[q] = host_jobs_.size();
                        if (q != query)
                            continue;
                        const uint64_t end = index_.offsets[queries[qb + q] + 1];
                        while (position < end && host_jobs_.size() < job_capacity) {
                            Id child = index_.memberships[position++];
                            host_jobs_.push_back({child, index_.part_of_child[child]});
                        }
                        if (position == end) {
                            ++query;
                            if (query < count)
                                position = index_.offsets[queries[qb + query]];
                        }
                    }
                    host_job_offsets_[count] = host_jobs_.size();
                    launch_jobs(nb, nc, count);
                }
            }
            output_.download(host_output_.data(), multiply_size(count, output_nodes_ * 3));
            for (size_t q = 0; q < count; ++q)
                for (size_t node = 0; node < output_nodes_; ++node)
                    for (size_t score = 0; score < 3; ++score) {
                        const U128 value = host_output_[3 * (q * output_nodes_ + node) + score];
                        result[qb + q][node][score] = (Score(value.hi) << 64) | value.lo;
                    }
        }
        return result;
    }
};
