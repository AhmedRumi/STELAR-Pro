// Standalone CUDA backend. All ownership stays in C++; no JNI arrays or objects
// cross the device boundary. I1 uses packed species bitsets; I2 uploads only
// immutable indexed leaf orderings and subtree range tuples. Both count each
// species once, regardless of the number of gene copies.
#include "stelar/core.hpp"
#include "stelar/compact_tiles.hpp"
#include "stelar/sparse_placement.hpp"
#include "stelar/dense_placement.hpp"
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cuda_runtime.h>
#include <numeric>
#include <queue>
#include <sstream>

namespace stelar {
namespace {
using U64 = unsigned long long;
constexpr unsigned block_size = 256;
struct U128 {
    U64 lo, hi;
};
static_assert(sizeof(U128) == 16, "two-limb score layout");

void check(cudaError_t e, const char *what) {
    if (e == cudaErrorMemoryAllocation) {
        // A failed allocation also stays as the last error. Clear it, so that
        // a smaller retry's launch checks do not report it again.
        cudaGetLastError();
        throw CudaMemoryError(std::string("CUDA ") + what + ": " + cudaGetErrorString(e));
    }
    if (e != cudaSuccess)
        throw std::runtime_error(std::string("CUDA ") + what + ": " + cudaGetErrorString(e));
}
size_t multiply_size(size_t a, size_t b) {
    if (b && a > std::numeric_limits<size_t>::max() / b)
        throw std::length_error("CUDA array size overflow");
    return a * b;
}
size_t add_size(size_t a, size_t b) {
    if (b > std::numeric_limits<size_t>::max() - a)
        throw std::length_error("CUDA array size overflow");
    return a + b;
}
template <class T> class DeviceArray {
    T *ptr_ = nullptr;
    size_t capacity_ = 0;

  public:
    DeviceArray() = default;
    explicit DeviceArray(size_t n) {
        reserve(n);
    }
    ~DeviceArray() {
        if (ptr_)
            cudaFree(ptr_);
    }
    DeviceArray(const DeviceArray &) = delete;
    DeviceArray &operator=(const DeviceArray &) = delete;
    T *data() const {
        return ptr_;
    }
    size_t bytes() const {
        return capacity_ * sizeof(T);
    }
    void release() {
        if (ptr_)
            check(cudaFree(ptr_), "release device array");
        ptr_ = nullptr;
        capacity_ = 0;
    }
    void reserve(size_t n) {
        if (n <= capacity_)
            return;
        // These buffers are scratch or are overwritten by upload; preserving
        // their discarded contents would briefly double the live device RAM.
        if (ptr_)
            check(cudaFree(ptr_), "release resized device array");
        ptr_ = nullptr;
        capacity_ = 0;
        check(cudaMalloc(reinterpret_cast<void **>(&ptr_), multiply_size(n, sizeof(T))),
              "allocate device array");
        capacity_ = n;
    }
    void upload(const T *p, size_t n) {
        reserve(n);
        if (n)
            check(cudaMemcpy(ptr_, p, n * sizeof(T), cudaMemcpyHostToDevice),
                  "upload device array");
    }
    void upload(const std::vector<T> &v) {
        upload(v.data(), v.size());
    }
    void download(T *p, size_t n) const {
        if (n)
            check(cudaMemcpy(p, ptr_, n * sizeof(T), cudaMemcpyDeviceToHost),
                  "download device array");
    }
    void clear(size_t n) {
        reserve(n);
        if (n)
            check(cudaMemset(ptr_, 0, n * sizeof(T)), "clear device array");
    }
};
size_t budget(const Config &cfg, int cap_mb = 0) {
    size_t free = 0, total = 0;
    check(cudaMemGetInfo(&free, &total), "query free device memory");
    const double fraction = std::min(.98, std::max(.01, cfg.gpu_occupancy));
    size_t bytes = static_cast<size_t>(free * fraction);
    if (cap_mb > 0)
        bytes = std::min(bytes, multiply_size(size_t(cap_mb), size_t(1) << 20));
    if (bytes < (size_t(1) << 20))
        throw CudaMemoryError("less than 1 MiB available within CUDA memory budget");
    return bytes;
}
// One compact or flat weight layout may take half the budget.
// STELAR_COMPACT_LIMIT_MB lowers that share (tests use it to force the tiled
// path on small inputs; fractions such as 0.05 reach kilobyte fixtures).
size_t compact_limit(const Config &cfg) {
    size_t limit = budget(cfg) / 2;
    if (const char *mb = std::getenv("STELAR_COMPACT_LIMIT_MB")) {
        const double bytes = std::strtod(mb, nullptr) * double(size_t(1) << 20);
        if (bytes >= 0 && bytes < double(limit))
            limit = static_cast<size_t>(bytes);
    }
    return limit;
}
// The compact and flat weight kernels run one block per split below 8192
// splits and one thread per split above; S2's and S3's compact weights use
// the range-pruned kernel (compact_pruned_kernel). STELAR_COMPACT_KERNEL=
// block|thread|pruned forces one of them (benchmarks); all give the same
// weights.
// kernel_override: the weight bench's choice for one scoring pass, if any, or
// "unpruned" (block or thread by size) when pruned tiles do not fit.
thread_local const char *kernel_override = nullptr;
std::string requested_kernel() {
    if (kernel_override)
        return kernel_override;
    const char *kernel = std::getenv("STELAR_COMPACT_KERNEL");
    return kernel ? kernel : "";
}
bool compact_by_block(size_t count) {
    const std::string kernel = requested_kernel();
    if (kernel == "block")
        return true;
    if (kernel == "thread")
        return false;
    return count < 8192;
}
enum class CompactKernel { thread, block, pruned };
CompactKernel compact_kernel(size_t count, const Config &cfg) {
    const std::string kernel = requested_kernel();
    if (kernel == "pruned" || (kernel != "block" && kernel != "thread" && kernel != "unpruned" &&
                               (cfg.mode == 2 || cfg.mode == 3)))
        return CompactKernel::pruned;
    return compact_by_block(count) ? CompactKernel::block : CompactKernel::thread;
}
const char *kernel_name(CompactKernel kernel) {
    return kernel == CompactKernel::pruned ? "pruned" :
           kernel == CompactKernel::block  ? "block"  : "thread";
}
size_t placement_budget(const Config &cfg) {
    // S3's placements take the share of free VRAM that the other CUDA stages
    // take (--gpu-vram-occupancy-factor, 0.75 by default) rather than all of
    // it: at 100K species a fuller device saves only one tree chunk a round,
    // with no measurable gain in time.
    return budget(cfg, cfg.gpu_treewalk_cap_mb);
}
size_t similarity_budget(const Config &cfg) {
    // Without an explicit cap or occupancy override, stage against currently
    // free VRAM. budget() still reserves 2% for CUDA/runtime allocations.
    if (cfg.gpu_sim_cap_mb == 0 && !cfg.option("--gpu-vram-occupancy-factor")) {
        Config similarity = cfg;
        similarity.gpu_occupancy = 1.0;
        return budget(similarity);
    }
    return budget(cfg, cfg.gpu_sim_cap_mb);
}
using GSet = SetPool::Record;
using GPart = Observation;
struct PackedObservations {
    std::vector<GSet> sets;
    std::vector<U64> bits;
    std::vector<Id> children;
    std::vector<GPart> parts;
};
PackedObservations pack_observations(const Observations &obs, size_t begin, size_t end,
                                     bool whole_pool) {
    PackedObservations p;
    if (whole_pool) {
        p.sets.reserve(obs.sets.records.size());
        for (const auto &r : obs.sets.records)
            p.sets.push_back({r.offset, r.words});
        p.bits.assign(obs.sets.arena.begin(), obs.sets.arena.end());
        p.children = obs.child_sets;
        p.parts.reserve(end - begin);
        for (size_t i = begin; i < end; ++i) {
            const auto &v = obs.partitions[i];
            p.parts.push_back({v.offset, v.children, v.frequency});
        }
        return p;
    }
    std::unordered_map<Id, Id> mapping;
    for (size_t i = begin; i < end; ++i) {
        const auto &v = obs.partitions[i];
        p.parts.push_back({p.children.size(), v.children, v.frequency});
        for (uint32_t j = 0; j < v.children; ++j) {
            Id old = obs.child_sets[v.offset + j];
            auto it = mapping.find(old);
            Id id;
            if (it == mapping.end()) {
                if (p.sets.size() >= none)
                    throw std::length_error("too many CUDA sets");
                id = static_cast<Id>(p.sets.size());
                mapping.emplace(old, id);
                const auto &r = obs.sets.records[old];
                p.sets.push_back({p.bits.size(), r.words, r.count});
                const auto *data = obs.sets.data(old);
                p.bits.insert(p.bits.end(), data, data + r.words);
            } else
                id = it->second;
            p.children.push_back(id);
        }
    }
    return p;
}
size_t resident_bytes(const Observations &obs) {
    return obs.sets.records.size() * sizeof(GSet) + obs.sets.arena.size() * sizeof(U64) +
           obs.child_sets.size() * sizeof(Id) + obs.partitions.size() * sizeof(GPart);
}
struct DeviceObservations {
    DeviceArray<GSet> sets;
    DeviceArray<U64> bits;
    DeviceArray<Id> children;
    DeviceArray<GPart> parts;
    size_t bytes() const {
        return sets.bytes() + bits.bytes() + children.bytes() + parts.bytes();
    }
    void release() {
        sets.release();
        bits.release();
        children.release();
        parts.release();
    }
    void upload(const PackedObservations &p) {
        sets.upload(p.sets);
        bits.upload(p.bits);
        children.upload(p.children);
        parts.upload(p.parts);
    }
    void upload_whole(const Observations &p) {
        // The C++ host arena is already the device's POD representation.
        // cudaMemcpy reads bytes; no second host forest/bitset arena is built.
        sets.upload(p.sets.records);
        bits.upload(reinterpret_cast<const U64 *>(p.sets.arena.data()), p.sets.arena.size());
        children.upload(p.child_sets);
        parts.upload(p.partitions);
    }
};
// Conservative ranges bound every intermediate doubled weight before launch.
// Division first avoids overflow in the bound itself.
Score maximum_two_score(const Observations &obs, size_t n) {
    Score freq = 0;
    for (const auto &p : obs.partitions)
        freq += p.frequency;
    if (n < 3)
        return 0;
    uint64_t a = n, b = n - 1, c = n - 2;
    if (a % 3 == 0)
        a /= 3;
    else if (b % 3 == 0)
        b /= 3;
    else
        c /= 3;
    Score answer = freq, max = ~Score(0);
    for (uint64_t x : {a, b, c}) {
        if (x && answer > max / x)
            throw std::overflow_error("triplet score may exceed exact 128-bit range");
        answer *= x;
    }
    return answer;
}
__device__ __forceinline__ U128 plus128(U128 a, U128 b) {
    U64 lo = a.lo + b.lo;
    return {lo, a.hi + b.hi + (lo < a.lo)};
}
__device__ __forceinline__ U128 product128(U64 a, U64 b) {
    return {a * b, __umul64hi(a, b)};
}
__device__ __forceinline__ U128 scale128(U128 a, U64 f) {
    U128 b = product128(a.lo, f);
    b.hi += a.hi * f;
    return b;
}
__device__ __forceinline__ uint32_t intersection(const U64 *a, uint32_t aw, const U64 *bits,
                                                 GSet s) {
    uint32_t result = 0, len = min(aw, s.words);
    for (uint32_t w = 0; w < len; ++w)
        result += __popcll(a[w] & bits[s.offset + w]);
    return result;
}
__device__ __forceinline__ bool has(const U64 *bits, GSet s, Id x) {
    uint32_t w = x >> 6;
    return w < s.words && ((bits[s.offset + w] >> (x & 63)) & 1ULL);
}
template <bool Wide> struct Arithmetic;
template <> struct Arithmetic<true> {
    using Acc = U128;
    __device__ static Acc zero() {
        return {0, 0};
    }
    __device__ static Acc add(Acc a, Acc b) {
        return plus128(a, b);
    }
    __device__ static Acc triple(U64 a, U64 b, U64 c) {
        return scale128(product128(a, b), c);
    }
    __device__ static Acc scale(Acc a, U64 b) {
        return scale128(a, b);
    }
};
template <> struct Arithmetic<false> {
    using Acc = U64;
    __device__ static Acc zero() {
        return 0;
    }
    __device__ static Acc add(Acc a, Acc b) {
        return a + b;
    }
    __device__ static Acc triple(U64 a, U64 b, U64 c) {
        return a * b * c;
    }
    __device__ static Acc scale(Acc a, U64 b) {
        return a * b;
    }
};
template <bool Wide>
__global__ void weight_kernel(const U64 *candidate, uint32_t words, size_t split_count,
                              const GSet *sets, const U64 *bits, const Id *children,
                              const GPart *parts, size_t part_count,
                              typename Arithmetic<Wide>::Acc *output) {
    using Op = Arithmetic<Wide>;
    using Acc = typename Op::Acc;
    __shared__ Acc sums[block_size];
    size_t split = blockIdx.x;
    if (split >= split_count)
        return;
    const U64 *a = candidate + (2 * split) * words;
    const U64 *b = a + words;
    Acc sum = Op::zero();
    for (size_t i = threadIdx.x; i < part_count; i += blockDim.x) {
        GPart p = parts[i];
        Acc value = Op::zero();
        if (p.children == 2) {
            GSet c0 = sets[children[p.offset]], c1 = sets[children[p.offset + 1]];
            U64 a0 = intersection(a, words, bits, c0), a1 = intersection(a, words, bits, c1);
            U64 b0 = intersection(b, words, bits, c0), b1 = intersection(b, words, bits, c1);
            if (a0 && b1)
                value = Op::add(value, Op::triple(a0, b1, a0 + b1 - 2));
            if (a1 && b0)
                value = Op::add(value, Op::triple(a1, b0, a1 + b0 - 2));
        } else {
            U64 sa = 0, sb = 0;
            for (uint32_t j = 0; j < p.children; ++j) {
                GSet s = sets[children[p.offset + j]];
                sa += intersection(a, words, bits, s);
                sb += intersection(b, words, bits, s);
            }
            for (uint32_t j = 0; j < p.children; ++j) {
                GSet s = sets[children[p.offset + j]];
                U64 ai = intersection(a, words, bits, s), bi = intersection(b, words, bits, s);
                if (ai >= 2 && sb > bi)
                    value = Op::add(value, Op::triple(ai, ai - 1, sb - bi));
                if (bi >= 2 && sa > ai)
                    value = Op::add(value, Op::triple(bi, bi - 1, sa - ai));
            }
        }
        sum = Op::add(sum, Op::scale(value, p.frequency));
    }
    sums[threadIdx.x] = sum;
    __syncthreads();
    for (unsigned stride = blockDim.x / 2; stride; stride >>= 1) {
        if (threadIdx.x < stride)
            sums[threadIdx.x] = Op::add(sums[threadIdx.x], sums[threadIdx.x + stride]);
        __syncthreads();
    }
    if (!threadIdx.x)
        output[split] = sums[0];
}
size_t choose_split_batch(size_t q, size_t per_split, size_t available, size_t resident,
                          const Config &cfg) {
    size_t requested = q;
    if (!cfg.no_gpu_batch) {
        if (cfg.gpu_batches > 0)
            requested = (q + cfg.gpu_batches - 1) / cfg.gpu_batches;
        else if (cfg.gpu_batch_size > 0)
            requested = cfg.gpu_batch_size;
        else if (cfg.gpu_control > 0)
            requested = std::max(size_t(1), size_t(resident * cfg.gpu_control) / per_split);
        else
            requested = std::max(size_t(1), available / per_split);
    }
    size_t fit = available / per_split;
    if (!fit)
        throw std::runtime_error("CUDA memory budget cannot hold a single candidate split");
    if ((cfg.no_gpu_batch || cfg.gpu_batches > 0 || cfg.gpu_batch_size > 0) && requested > fit)
        throw std::runtime_error(
            "explicit GPU split batch exceeds available CUDA memory; reduce batch size");
    return std::min({q, requested, fit, size_t(INT_MAX)});
}
void pack_candidates(const CandidateSpace &space, const std::vector<Id> &ids, size_t begin,
                     size_t count, size_t words, std::vector<U64> &packed) {
    packed.assign(multiply_size(count, 2 * words), 0);
    for (size_t i = 0; i < count; ++i) {
        const auto &s = space.splits.at(ids[begin + i]);
        Id sides[2] = {s.left, s.right};
        for (size_t j = 0; j < 2; ++j) {
            const auto &r = space.sets.records.at(sides[j]);
            std::copy_n(space.sets.data(sides[j]), r.words, packed.data() + (2 * i + j) * words);
        }
    }
}

// I2 mirrors Java's smaller-side range traversal. No candidate or observation
// is expanded into a species bitset, including when its source tree is staged.
struct GIndexedTree {
    uint64_t leaves, taxa, offsets, positions;
    uint32_t leaf_count, taxon_count;
};
struct IndexedView {
    const GIndexedTree *trees;
    const Id *leaves, *taxa, *offsets, *positions, *previous;
    const IndexedRange *sets;
    const RangeSpan *ranges;
};
struct PackedIndexed {
    std::vector<GIndexedTree> trees;
    std::vector<Id> leaves, taxa, offsets, positions, previous;
    std::vector<IndexedRange> sets;
    std::vector<RangeSpan> ranges;
    std::vector<Id> children;
    std::vector<GPart> parts;
    std::unordered_map<Id, Id> tree_map, set_map;
    size_t bytes() const {
        size_t result = 0;
        auto add = [&](size_t count, size_t item) {
            size_t extra = multiply_size(count, item);
            if (extra > std::numeric_limits<size_t>::max() - result)
                throw std::length_error("CUDA indexed forest size overflow");
            result += extra;
        };
        add(trees.size(), sizeof(GIndexedTree));
        for (size_t count : {leaves.size(), taxa.size(), offsets.size(), positions.size(), previous.size()})
            add(count, sizeof(Id));
        add(sets.size(), sizeof(IndexedRange));
        add(ranges.size(), sizeof(RangeSpan));
        add(children.size(), sizeof(Id));
        add(parts.size(), sizeof(GPart));
        return result;
    }
    size_t extra_set_bytes(const SetPool &pool, Id id) const {
        if (set_map.count(id))
            return 0;
        const auto &r = pool.range_records.at(id);
        size_t bytes = sizeof(IndexedRange) + r.range_count * sizeof(RangeSpan);
        if (!tree_map.count(r.tree)) {
            const auto &t = *pool.indexed_trees.at(r.tree);
            bytes += sizeof(GIndexedTree) +
                     (t.leaves.size() + t.taxa.size() + t.offsets.size() + t.positions.size() +
                      t.previous.size()) *
                         sizeof(Id);
        }
        return bytes;
    }
    Id append_set(const SetPool &pool, Id id) {
        auto found = set_map.find(id);
        if (found != set_map.end())
            return found->second;
        IndexedRange r = pool.range_records.at(id);
        auto tree = tree_map.find(r.tree);
        if (tree == tree_map.end()) {
            const auto &t = *pool.indexed_trees.at(r.tree);
            Id local = static_cast<Id>(trees.size());
            tree_map.emplace(r.tree, local);
            trees.push_back({leaves.size(), taxa.size(), offsets.size(), positions.size(),
                             uint32_t(t.leaves.size()), uint32_t(t.taxa.size())});
            leaves.insert(leaves.end(), t.leaves.begin(), t.leaves.end());
            taxa.insert(taxa.end(), t.taxa.begin(), t.taxa.end());
            offsets.insert(offsets.end(), t.offsets.begin(), t.offsets.end());
            positions.insert(positions.end(), t.positions.begin(), t.positions.end());
            previous.insert(previous.end(), t.previous.begin(), t.previous.end());
            r.tree = local;
        } else
            r.tree = tree->second;
        if (r.range_count) {
            auto begin = pool.ranges.begin() + r.range_offset;
            r.range_offset = static_cast<uint32_t>(ranges.size());
            ranges.insert(ranges.end(), begin, begin + r.range_count);
        }
        Id local = static_cast<Id>(sets.size());
        set_map.emplace(id, local);
        sets.push_back(r);
        return local;
    }
    void append_part(const Observations &obs, size_t id) {
        const auto &p = obs.partitions.at(id);
        parts.push_back({children.size(), p.children, p.frequency});
        for (uint32_t j = 0; j < p.children; ++j)
            children.push_back(append_set(obs.sets, obs.child_sets[p.offset + j]));
    }
    size_t extra_part_bytes(const Observations &obs, size_t id) const {
        const auto &p = obs.partitions.at(id);
        size_t size = sizeof(GPart) + p.children * sizeof(Id);
        // This may count a repeated tree twice, intentionally conservative.
        for (uint32_t j = 0; j < p.children; ++j)
            size += extra_set_bytes(obs.sets, obs.child_sets[p.offset + j]);
        return size;
    }
};
struct DeviceIndexed {
    DeviceArray<GIndexedTree> trees;
    DeviceArray<Id> leaves, taxa, offsets, positions, previous, children;
    DeviceArray<IndexedRange> sets;
    DeviceArray<RangeSpan> ranges;
    DeviceArray<GPart> parts;
    size_t bytes() const {
        return trees.bytes() + leaves.bytes() + taxa.bytes() + offsets.bytes() +
               positions.bytes() + previous.bytes() + children.bytes() + sets.bytes() +
               ranges.bytes() + parts.bytes();
    }
    void release() {
        trees.release();
        leaves.release();
        taxa.release();
        offsets.release();
        positions.release();
        previous.release();
        children.release();
        sets.release();
        ranges.release();
        parts.release();
    }
    void upload(const PackedIndexed &p) {
        trees.upload(p.trees);
        leaves.upload(p.leaves);
        taxa.upload(p.taxa);
        offsets.upload(p.offsets);
        positions.upload(p.positions);
        previous.upload(p.previous);
        sets.upload(p.sets);
        ranges.upload(p.ranges);
        children.upload(p.children);
        parts.upload(p.parts);
    }
    IndexedView view() const {
        return {trees.data(), leaves.data(), taxa.data(), offsets.data(), positions.data(), previous.data(),
                sets.data(), ranges.data()};
    }
};
__device__ uint32_t index_lower_bound(const Id *values, uint32_t lo, uint32_t hi, Id key) {
    while (lo < hi) {
        uint32_t mid = lo + (hi - lo) / 2;
        if (values[mid] < key)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo;
}
__device__ uint32_t indexed_row(const IndexedView &v, GIndexedTree t, Id taxon) {
    uint32_t row = index_lower_bound(v.taxa + t.taxa, 0, t.taxon_count, taxon);
    return row < t.taxon_count && v.taxa[t.taxa + row] == taxon ? row : none;
}
// First occurrence of taxon in the selected interval union (or its outside
// leaf ranges for a complement). A copy in another interval never counts twice.
__device__ uint32_t indexed_first(const IndexedView &v, IndexedRange r, Id taxon) {
    GIndexedTree t = v.trees[r.tree];
    uint32_t row = indexed_row(v, t, taxon);
    if (row == none)
        return none;
    uint32_t begin = v.offsets[t.offsets + row], end = v.offsets[t.offsets + row + 1];
    const Id *pos = v.positions + t.positions;
    if (!r.range_count && !r.complement) {
        uint32_t found = index_lower_bound(pos, begin, end, r.lo);
        return found < end && pos[found] < r.hi ? pos[found] : none;
    }
    uint32_t count = r.range_count ? r.range_count : 1, cursor = 0;
    for (uint32_t i = 0; i < count; ++i) {
        RangeSpan s = r.range_count ? v.ranges[r.range_offset + i] : RangeSpan{r.lo, r.hi};
        uint32_t lo = r.complement ? cursor : s.lo, hi = r.complement ? s.lo : s.hi;
        uint32_t found = index_lower_bound(pos, begin, end, lo);
        if (found < end && pos[found] < hi)
            return pos[found];
        cursor = s.hi;
    }
    if (r.complement) {
        uint32_t found = index_lower_bound(pos, begin, end, cursor);
        if (found < end)
            return pos[found];
    }
    return none;
}
__device__ uint32_t indexed_occurrences(const IndexedView &v, IndexedRange r) {
    uint32_t length = 0;
    if (!r.range_count)
        length = r.hi - r.lo;
    else
        for (uint32_t i = 0; i < r.range_count; ++i) {
            RangeSpan s = v.ranges[r.range_offset + i];
            length += s.hi - s.lo;
        }
    return r.complement ? v.trees[r.tree].leaf_count - length : length;
}
__device__ uint32_t indexed_scan_span(const IndexedView &a, IndexedRange x, RangeSpan span,
                                       const IndexedView &b, IndexedRange y) {
    GIndexedTree t = a.trees[x.tree];
    uint32_t count = 0;
    for (uint32_t pos = span.lo; pos < span.hi; ++pos) {
        Id taxon = a.leaves[t.leaves + pos];
        // For a scalar interval, previous-copy position is exactly the first
        // lower_bound test in Java, precomputed once instead of repeated here.
        Id previous = a.previous[t.leaves + pos];
        bool first = !x.range_count && !x.complement
                         ? previous == none || previous < x.lo
                         : indexed_first(a, x, taxon) == pos;
        if (first && indexed_first(b, y, taxon) != none)
            ++count;
    }
    return count;
}
__device__ uint32_t indexed_scan(const IndexedView &a, IndexedRange x, const IndexedView &b,
                                 IndexedRange y) {
    if (!x.range_count && !x.complement)
        return indexed_scan_span(a, x, {x.lo, x.hi}, b, y);
    uint32_t result = 0, cursor = 0, count = x.range_count ? x.range_count : 1;
    for (uint32_t i = 0; i < count; ++i) {
        RangeSpan span = x.range_count ? a.ranges[x.range_offset + i] : RangeSpan{x.lo, x.hi};
        result += indexed_scan_span(a, x, x.complement ? RangeSpan{cursor, span.lo} : span, b, y);
        cursor = span.hi;
    }
    if (x.complement)
        result += indexed_scan_span(a, x, {cursor, a.trees[x.tree].leaf_count}, b, y);
    return result;
}
__device__ uint32_t indexed_intersection(const IndexedView &a, Id x, const IndexedView &b,
                                         Id y) {
    IndexedRange left = a.sets[x], right = b.sets[y];
    return indexed_occurrences(a, left) <= indexed_occurrences(b, right)
               ? indexed_scan(a, left, b, right)
               : indexed_scan(b, right, a, left);
}
template <bool Wide>
__global__ void indexed_weight_kernel(IndexedView candidate, const Id *sides, size_t split_count,
                                      IndexedView observed, const Id *children, const GPart *parts,
                                      size_t part_count, typename Arithmetic<Wide>::Acc *output) {
    using Op = Arithmetic<Wide>;
    using Acc = typename Op::Acc;
    __shared__ Acc sums[block_size];
    size_t split = blockIdx.x;
    if (split >= split_count)
        return;
    Id a = sides[2 * split], b = sides[2 * split + 1];
    Acc sum = Op::zero();
    for (size_t i = threadIdx.x; i < part_count; i += blockDim.x) {
        GPart p = parts[i];
        Acc value = Op::zero();
        if (p.children == 2) {
            Id c0 = children[p.offset], c1 = children[p.offset + 1];
            U64 a0 = indexed_intersection(candidate, a, observed, c0);
            U64 a1 = indexed_intersection(candidate, a, observed, c1);
            U64 b0 = indexed_intersection(candidate, b, observed, c0);
            U64 b1 = indexed_intersection(candidate, b, observed, c1);
            if (a0 && b1)
                value = Op::add(value, Op::triple(a0, b1, a0 + b1 - 2));
            if (a1 && b0)
                value = Op::add(value, Op::triple(a1, b0, a1 + b0 - 2));
        } else {
            U64 sa = 0, sb = 0;
            for (uint32_t j = 0; j < p.children; ++j) {
                Id set = children[p.offset + j];
                sa += indexed_intersection(candidate, a, observed, set);
                sb += indexed_intersection(candidate, b, observed, set);
            }
            for (uint32_t j = 0; j < p.children; ++j) {
                Id set = children[p.offset + j];
                U64 ai = indexed_intersection(candidate, a, observed, set);
                U64 bi = indexed_intersection(candidate, b, observed, set);
                if (ai >= 2 && sb > bi)
                    value = Op::add(value, Op::triple(ai, ai - 1, sb - bi));
                if (bi >= 2 && sa > ai)
                    value = Op::add(value, Op::triple(bi, bi - 1, sa - ai));
            }
        }
        sum = Op::add(sum, Op::scale(value, p.frequency));
    }
    sums[threadIdx.x] = sum;
    __syncthreads();
    for (unsigned stride = blockDim.x / 2; stride; stride >>= 1) {
        if (threadIdx.x < stride)
            sums[threadIdx.x] = Op::add(sums[threadIdx.x], sums[threadIdx.x + stride]);
        __syncthreads();
    }
    if (!threadIdx.x)
        output[split] = sums[0];
}
// Compact I2 path: scalar ranges and direct taxon-indexed occurrence vectors.
// A singleton is stored as its position, just like STELAR-X. Only a species
// with multiple copies points to a sorted variable-length position list.
struct CompactBip {
    Id left_tree, left_lo, left_hi, right_tree, right_lo, right_hi;
};
struct CompactPart {
    CompactBip bip;
    uint32_t frequency;
};
struct CompactTree {
    uint64_t leaves, previous; // previous == UINT64_MAX when every species is unique
};
constexpr Id duplicate_row_flag = Id(1) << 31;
struct CompactView {
    const CompactTree *trees;
    const Id *leaves, *previous, *positions;
    const Id *inverse;
    size_t taxa;
};
struct PackedCompact {
    size_t taxa;
    std::vector<CompactTree> trees;
    std::vector<Id> leaves, previous, positions;
    std::vector<Id> inverse;
    std::vector<CompactBip> candidates;
    std::vector<CompactPart> parts;
    std::unordered_map<const IndexedTree *, Id> tree_ids;
    // With share_identical, trees with the same leaf order share one packed
    // tree (S2: a complete single-copy DISCO component repeats its gene tree),
    // which halves the rows the kernel reads at random.
    bool share_identical = false;
    std::unordered_map<uint64_t, std::vector<std::pair<const IndexedTree *, Id>>> same_order;
    // What the two maps gained, so that the tiled path can drop one batch of
    // candidate trees and keep the gene trees packed before it.
    std::vector<const IndexedTree *> added_keys;
    std::vector<uint64_t> added_orders;
    struct Mark {
        size_t trees, leaves, previous, positions, inverse, candidates, parts, keys, orders;
    };
    explicit PackedCompact(size_t n, bool share = false) : taxa(n), share_identical(share) {}
    Mark mark() const {
        return {trees.size(), leaves.size(), previous.size(), positions.size(), inverse.size(),
                candidates.size(), parts.size(), added_keys.size(), added_orders.size()};
    }
    void rollback(const Mark &m) {
        for (size_t i = m.keys; i < added_keys.size(); ++i)
            tree_ids.erase(added_keys[i]);
        for (size_t i = added_orders.size(); i-- > m.orders;) {
            auto found = same_order.find(added_orders[i]);
            found->second.pop_back();
            if (found->second.empty())
                same_order.erase(found);
        }
        added_keys.resize(m.keys);
        added_orders.resize(m.orders);
        trees.resize(m.trees);
        leaves.resize(m.leaves);
        previous.resize(m.previous);
        positions.resize(m.positions);
        inverse.resize(m.inverse);
        candidates.resize(m.candidates);
        parts.resize(m.parts);
    }
    // The bytes append_tree adds for a tree not packed yet (an upper bound when
    // an identical tree is already packed).
    static size_t tree_bytes(const IndexedTree &t, size_t taxa) {
        size_t ids = t.leaves.size() + taxa;
        if (t.leaves.size() != t.taxa.size())
            ids += t.previous.size();
        for (size_t row = 0; row < t.taxa.size(); ++row) {
            const uint32_t copies = t.offsets[row + 1] - t.offsets[row];
            if (copies > 1)
                ids += 1 + copies;
        }
        return sizeof(CompactTree) + ids * sizeof(Id);
    }
    Id append_tree(const std::shared_ptr<const IndexedTree> &owner) {
        const IndexedTree *key = owner.get();
        auto found = tree_ids.find(key);
        if (found != tree_ids.end())
            return found->second;
        const IndexedTree &t = *owner;
        uint64_t hash = 1469598103934665603ULL;
        if (share_identical) {
            for (Id x : t.leaves)
                hash = (hash ^ x) * 1099511628211ULL;
            for (const auto &known : same_order[hash])
                if (known.first->leaves == t.leaves) {
                    tree_ids.emplace(key, known.second);
                    added_keys.push_back(key);
                    return known.second;
                }
        }
        Id id = static_cast<Id>(trees.size());
        tree_ids.emplace(key, id);
        added_keys.push_back(key);
        if (share_identical) {
            same_order[hash].emplace_back(&t, id);
            added_orders.push_back(hash);
        }
        // The high bit marks a duplicate-row offset. Very large trees use the
        // general exact indexed kernel instead of truncating positions.
        if (t.leaves.size() >= duplicate_row_flag)
            throw CudaMemoryError("compact I2 tree exceeds encoded position range");
        bool single_copy = t.leaves.size() == t.taxa.size();
        trees.push_back({leaves.size(), single_copy ? UINT64_MAX : previous.size()});
        leaves.insert(leaves.end(), t.leaves.begin(), t.leaves.end());
        if (!single_copy)
            previous.insert(previous.end(), t.previous.begin(), t.previous.end());
        const size_t inverse_base = inverse.size();
        inverse.resize(add_size(inverse_base, taxa), none);
        for (size_t row = 0; row < t.taxa.size(); ++row) {
            Id taxon = t.taxa[row];
            if (taxon >= taxa)
                throw std::out_of_range("compact I2 taxon exceeds species universe");
            uint32_t begin = t.offsets[row], end = t.offsets[row + 1];
            if (end - begin == 1) {
                inverse[inverse_base + taxon] = t.positions[begin];
            } else {
                size_t offset = positions.size();
                if (offset >= duplicate_row_flag - 1 ||
                    end - begin > duplicate_row_flag - 1 - offset)
                    throw CudaMemoryError("compact I2 duplicate rows exceed encoded offset range");
                positions.push_back(end - begin);
                positions.insert(positions.end(), t.positions.begin() + begin,
                                 t.positions.begin() + end);
                inverse[inverse_base + taxon] = duplicate_row_flag | static_cast<Id>(offset);
            }
        }
        return id;
    }
    CompactBip bip(const SetPool &pool, Id left, Id right) {
        const IndexedRange &a = pool.range_records[left], &b = pool.range_records[right];
        Id left_tree = append_tree(pool.indexed_trees[a.tree]);
        Id right_tree = append_tree(pool.indexed_trees[b.tree]);
        return {left_tree, a.lo, a.hi, right_tree, b.lo, b.hi};
    }
    size_t bytes() const {
        return trees.size() * sizeof(CompactTree) +
               (leaves.size() + previous.size() + positions.size() + inverse.size()) * sizeof(Id) +
               candidates.size() * sizeof(CompactBip) + parts.size() * sizeof(CompactPart);
    }
};
bool compact_i2_eligible(const CandidateSpace &space, const Observations &obs,
                         const std::vector<Id> &ids) {
    auto scalar_pair = [](const SetPool &pool, Id left, Id right) {
        const auto &a = pool.range_records[left], &b = pool.range_records[right];
        return !a.range_count && !b.range_count && !a.complement && !b.complement;
    };
    for (Id id : ids) {
        const auto &s = space.splits[id];
        if (!scalar_pair(space.sets, s.left, s.right))
            return false;
    }
    for (const auto &p : obs.partitions)
        if (p.children != 2 ||
            !scalar_pair(obs.sets, obs.child_sets[p.offset], obs.child_sets[p.offset + 1]))
            return false;
    return true;
}
// Range pruning (S3's compact weights). A (split, partition) pair adds
// f(|A∩X|, |B∩Y|) + f(|A∩Y|, |B∩X|), which is zero unless A meets X and B
// meets Y, or A meets Y and B meets X. In a species order where clusters are
// close to intervals, the interval [lowest rank, highest rank] of each side
// proves most sides disjoint: at 10K species in the leaf order of a guide
// tree, 2.2% of the S3 final pairs have overlapping intervals and 0.11% pass
// the test on each side (in a random order, 99% and 77%). The partitions are
// sorted by the width class of their interval and then by its low end, so that
// a split visits only the partitions whose intervals can meet its own. A
// skipped pair adds exactly zero and the sums are exact integers in any order,
// so the weights are those of the full kernels whatever the order.
struct SideRanges {
    uint32_t alo, ahi, blo, bhi; // lo > hi for an empty side
};
// The sorted partitions [begin, end) whose intervals are at most `width` long
// (a power-of-two class; width is its longest interval).
struct PruneClass {
    uint32_t begin, end, width;
};
// The leaf order of the candidate tree with the most species (S3's final
// candidates: the last guide tree), then the species it lacks.
std::vector<uint32_t> prune_ranks(const CandidateSpace &space) {
    const IndexedTree *order = nullptr;
    for (const auto &tree : space.sets.indexed_trees)
        if (tree && (!order || tree->taxa.size() >= order->taxa.size()))
            order = tree.get();
    std::vector<uint32_t> rank(space.taxa, UINT32_MAX);
    uint32_t next = 0;
    if (order)
        for (Id taxon : order->leaves)
            if (taxon < space.taxa && rank[taxon] == UINT32_MAX)
                rank[taxon] = next++;
    for (auto &r : rank)
        if (r == UINT32_MAX)
            r = next++;
    return rank;
}
SideRanges bip_ranges(const PackedCompact &p, const CompactBip &b,
                      const std::vector<uint32_t> &rank) {
    auto side = [&](Id tree, Id lo, Id hi, uint32_t &low, uint32_t &high) {
        low = UINT32_MAX;
        high = 0;
        const Id *leaves = p.leaves.data() + p.trees[tree].leaves;
        for (Id at = lo; at < hi; ++at) {
            const uint32_t r = rank[leaves[at]];
            low = std::min(low, r);
            high = std::max(high, r);
        }
    };
    SideRanges r;
    side(b.left_tree, b.left_lo, b.left_hi, r.alo, r.ahi);
    side(b.right_tree, b.right_lo, b.right_hi, r.blo, r.bhi);
    return r;
}
// Chunks of items per pool job: the ranges of one item are cheap.
template <class Fn> void parallel_chunks(size_t n, int threads, Fn fn) {
    const size_t chunk = 4096;
    parallel_for((n + chunk - 1) / chunk, threads, [&](size_t c) {
        for (size_t i = c * chunk, end = std::min(n, i + chunk); i < end; ++i)
            fn(i);
    });
}
std::vector<SideRanges> candidate_ranges(const PackedCompact &p, const std::vector<uint32_t> &rank,
                                         int threads) {
    std::vector<SideRanges> ranges(p.candidates.size());
    parallel_chunks(ranges.size(), threads,
                    [&](size_t i) { ranges[i] = bip_ranges(p, p.candidates[i], rank); });
    return ranges;
}
// Sorts p.parts by (width class, low end), stably, and returns their ranges
// in the new order with the non-empty classes. A partition with no species
// (none in practice) meets nothing and is left out of every class.
std::vector<PruneClass> sort_parts(PackedCompact &p, const std::vector<uint32_t> &rank,
                                   int threads, std::vector<SideRanges> &sorted) {
    const size_t n = p.parts.size();
    // The kernel strides 32-bit partition indexes by a warp, so it keeps a
    // warp of headroom below 2^32.
    if (n > UINT32_MAX - 32)
        throw CudaMemoryError("range-pruned compact I2 batch exceeds 32-bit partition indices");
    std::vector<SideRanges> ranges(n);
    parallel_chunks(n, threads, [&](size_t i) { ranges[i] = bip_ranges(p, p.parts[i].bip, rank); });
    constexpr uint32_t empty = 33;
    auto low = [&](size_t i) { return std::min(ranges[i].alo, ranges[i].blo); };
    auto width_class = [&](size_t i) -> uint32_t {
        const uint32_t lo = low(i), hi = std::max(ranges[i].ahi, ranges[i].bhi);
        if (lo > hi)
            return empty;
        const uint32_t width = hi - lo + 1;
        return width == 1 ? 0 : 32 - uint32_t(__builtin_clz(width - 1));
    };
    // Stable counting passes: low end first, then class.
    const size_t lows = rank.size() + 1;
    std::vector<uint32_t> order(n), scratch(n);
    {
        std::vector<size_t> offset(lows + 1, 0);
        auto key = [&](size_t i) { return std::min<size_t>(low(i), lows - 1); };
        for (size_t i = 0; i < n; ++i)
            ++offset[key(i) + 1];
        std::partial_sum(offset.begin(), offset.end(), offset.begin());
        for (size_t i = 0; i < n; ++i)
            scratch[offset[key(i)]++] = uint32_t(i);
    }
    {
        std::vector<size_t> offset(empty + 2, 0);
        for (size_t i = 0; i < n; ++i)
            ++offset[width_class(i) + 1];
        std::partial_sum(offset.begin(), offset.end(), offset.begin());
        for (uint32_t i : scratch)
            order[offset[width_class(i)]++] = i;
    }
    std::vector<CompactPart> parts(n);
    sorted.resize(n);
    parallel_chunks(n, threads, [&](size_t k) {
        parts[k] = p.parts[order[k]];
        sorted[k] = ranges[order[k]];
    });
    p.parts.swap(parts);
    std::vector<PruneClass> classes;
    for (size_t k = 0; k < n;) {
        const uint32_t c = width_class(order[k]);
        size_t end = k;
        uint32_t width = 0;
        for (; end < n && width_class(order[end]) == c; ++end) {
            const SideRanges &r = sorted[end];
            width = std::max(width, std::max(r.ahi, r.bhi) - std::min(r.alo, r.blo) + 1);
        }
        if (c != empty)
            classes.push_back({uint32_t(k), uint32_t(end), width});
        k = end;
    }
    return classes;
}
size_t prune_bytes(const PackedCompact &p) {
    return (p.candidates.size() + p.parts.size()) * sizeof(SideRanges) + 34 * sizeof(PruneClass);
}
struct DeviceCompact {
    DeviceArray<CompactTree> trees;
    DeviceArray<Id> leaves, previous, positions;
    DeviceArray<Id> inverse;
    DeviceArray<CompactBip> candidates;
    DeviceArray<CompactPart> parts;
    DeviceArray<SideRanges> candidate_ranges, part_ranges;
    DeviceArray<PruneClass> classes;
    unsigned class_count = 0;
    size_t packed_taxa = 0;
    void upload(const PackedCompact &p) {
        packed_taxa = p.taxa;
        trees.upload(p.trees);
        leaves.upload(p.leaves);
        previous.upload(p.previous);
        positions.upload(p.positions);
        inverse.upload(p.inverse);
        candidates.upload(p.candidates);
        parts.upload(p.parts);
    }
    void upload_ranges(const std::vector<SideRanges> &candidate, const std::vector<SideRanges> &part,
                       const std::vector<PruneClass> &prune) {
        candidate_ranges.upload(candidate);
        part_ranges.upload(part);
        classes.upload(prune);
        class_count = unsigned(prune.size());
    }
    CompactView view() const {
        return {trees.data(), leaves.data(), previous.data(), positions.data(), inverse.data(),
                packed_taxa};
    }
};
// Whether an inverse row (one position, or a duplicate row of sorted
// positions) has a copy in [lo, hi).
__device__ __forceinline__ bool compact_row_contains(const CompactView &v, Id row, Id lo,
                                                     Id hi) {
    if (row == none)
        return false;
    if (!(row & duplicate_row_flag))
        return row >= lo && row < hi;
    Id begin = (row & ~duplicate_row_flag);
    Id end = begin + 1 + v.positions[begin];
    Id found = index_lower_bound(v.positions, begin + 1, end, lo);
    return found < end && v.positions[found] < hi;
}
__device__ __forceinline__ bool compact_contains(const CompactView &v, Id tree,
                                                   Id taxon, Id lo, Id hi) {
    return compact_row_contains(v, v.inverse[size_t(tree) * v.taxa + taxon], lo, hi);
}
__device__ __forceinline__ uint32_t compact_intersection(const CompactView &v,
    Id tree_a, Id lo_a, Id hi_a, Id tree_b, Id lo_b, Id hi_b) {
    if (hi_a - lo_a > hi_b - lo_b) {
        Id tree = tree_a, lo = lo_a, hi = hi_a;
        tree_a = tree_b; lo_a = lo_b; hi_a = hi_b;
        tree_b = tree; lo_b = lo; hi_b = hi;
    }
    CompactTree a = v.trees[tree_a];
    uint32_t count = 0;
    for (uint32_t pos = lo_a; pos < hi_a; ++pos) {
        if (a.previous != UINT64_MAX) {
            Id previous = v.previous[a.previous + pos];
            if (previous != none && previous >= lo_a)
                continue;
        }
        Id taxon = v.leaves[a.leaves + pos];
        count += compact_contains(v, tree_b, taxon, lo_b, hi_b);
    }
    return count;
}
// One pass over the species of [lo, hi) in `tree` (each species once, as in
// compact_intersection) counts how many lie in each of two target sets. One
// inverse row serves both targets when they are ranges of the same tree.
__device__ __forceinline__ void compact_classify(const CompactView &v, Id tree, Id lo, Id hi,
                                                 Id t0, Id lo0, Id hi0, Id t1, Id lo1, Id hi1,
                                                 uint32_t &n0, uint32_t &n1) {
    const CompactTree a = v.trees[tree];
    const Id *inverse0 = v.inverse + size_t(t0) * v.taxa;
    const Id *inverse1 = v.inverse + size_t(t1) * v.taxa;
    for (uint32_t pos = lo; pos < hi; ++pos) {
        if (a.previous != UINT64_MAX) {
            Id previous = v.previous[a.previous + pos];
            if (previous != none && previous >= lo)
                continue;
        }
        const Id taxon = v.leaves[a.leaves + pos];
        const Id row0 = inverse0[taxon];
        const Id row1 = t1 == t0 ? row0 : inverse1[taxon];
        n0 += compact_row_contains(v, row0, lo0, hi0);
        n1 += compact_row_contains(v, row1, lo1, hi1);
    }
}
// Which side a (split, partition) pair walks. Both sides give the same four
// counts: walking the split's sides A, B classifies each species into the
// partition's children X, Y; walking X, Y classifies into A, B. A side costs a
// leaf read plus one inverse read per species when the other side's two sets
// lie in one tree, two otherwise. Either walk reads no more species than the
// four separate smaller-side intersections, min(|A|+|B|, |X|+|Y|) <=
// min(|A|,|X|) + min(|A|,|Y|) + min(|B|,|X|) + min(|B|,|Y|).
struct PairPlan {
    Id h1_tree, h1_lo, h1_hi, h2_tree, h2_lo, h2_hi; // walked: h1 is the smaller half
    Id t0_tree, t0_lo, t0_hi, t1_tree, t1_lo, t1_hi; // classified into
};
template <class Bip>
__device__ __forceinline__ PairPlan plan_pair(const Bip &c, const Bip &p) {
    const uint64_t c_size = uint64_t(c.left_hi - c.left_lo) + (c.right_hi - c.right_lo);
    const uint64_t p_size = uint64_t(p.left_hi - p.left_lo) + (p.right_hi - p.right_lo);
    const uint64_t walk_c = c_size * (p.left_tree == p.right_tree ? 2 : 3);
    const uint64_t walk_p = p_size * (c.left_tree == c.right_tree ? 2 : 3);
    const Bip &w = walk_c <= walk_p ? c : p, &t = walk_c <= walk_p ? p : c;
    const bool swap = w.left_hi - w.left_lo > w.right_hi - w.right_lo;
    PairPlan plan;
    plan.h1_tree = swap ? w.right_tree : w.left_tree;
    plan.h1_lo = swap ? w.right_lo : w.left_lo;
    plan.h1_hi = swap ? w.right_hi : w.left_hi;
    plan.h2_tree = swap ? w.left_tree : w.right_tree;
    plan.h2_lo = swap ? w.left_lo : w.right_lo;
    plan.h2_hi = swap ? w.left_hi : w.right_hi;
    plan.t0_tree = t.left_tree;
    plan.t0_lo = t.left_lo;
    plan.t0_hi = t.left_hi;
    plan.t1_tree = t.right_tree;
    plan.t1_lo = t.right_lo;
    plan.t1_hi = t.right_hi;
    return plan;
}
// With walked halves H1, H2 and targets T0, T1 the doubled weight is
// f(|H1∩T0|, |H2∩T1|) + f(|H1∩T1|, |H2∩T0|), f(a, b) = a*b*(a+b-2), whichever
// side was walked (f is symmetric). H1 is walked first; when it meets neither
// target the pair holds no triplet, and when it meets one target only one
// intersection of H2 is still needed. S1 (Walk false) keeps the original
// four smaller-side intersections.
template <bool Wide, bool Walk>
__device__ __forceinline__ typename Arithmetic<Wide>::Acc compact_part_value(
    const CompactView &view, CompactBip c, CompactPart part) {
    using Op = Arithmetic<Wide>;
    if (!Walk) {
        CompactBip p = part.bip;
        U64 a0 = compact_intersection(view, c.left_tree, c.left_lo, c.left_hi,
                                      p.left_tree, p.left_lo, p.left_hi);
        U64 b1 = compact_intersection(view, c.right_tree, c.right_lo, c.right_hi,
                                      p.right_tree, p.right_lo, p.right_hi);
        U64 a1 = compact_intersection(view, c.left_tree, c.left_lo, c.left_hi,
                                      p.right_tree, p.right_lo, p.right_hi);
        U64 b0 = compact_intersection(view, c.right_tree, c.right_lo, c.right_hi,
                                      p.left_tree, p.left_lo, p.left_hi);
        auto value = Op::zero();
        if (a0 && b1)
            value = Op::add(value, Op::triple(a0, b1, a0 + b1 - 2));
        if (a1 && b0)
            value = Op::add(value, Op::triple(a1, b0, a1 + b0 - 2));
        return Op::scale(value, part.frequency);
    }
    const PairPlan q = plan_pair(c, part.bip);
    uint32_t u0 = 0, u1 = 0;
    compact_classify(view, q.h1_tree, q.h1_lo, q.h1_hi, q.t0_tree, q.t0_lo, q.t0_hi,
                     q.t1_tree, q.t1_lo, q.t1_hi, u0, u1);
    auto value = Op::zero();
    if (!u0 && !u1)
        return value;
    U64 w0 = 0, w1 = 0;
    if (!u0)
        w0 = compact_intersection(view, q.h2_tree, q.h2_lo, q.h2_hi, q.t0_tree, q.t0_lo,
                                  q.t0_hi);
    else if (!u1)
        w1 = compact_intersection(view, q.h2_tree, q.h2_lo, q.h2_hi, q.t1_tree, q.t1_lo,
                                  q.t1_hi);
    else {
        uint32_t n0 = 0, n1 = 0;
        compact_classify(view, q.h2_tree, q.h2_lo, q.h2_hi, q.t0_tree, q.t0_lo, q.t0_hi,
                         q.t1_tree, q.t1_lo, q.t1_hi, n0, n1);
        w0 = n0;
        w1 = n1;
    }
    if (u0 && w1)
        value = Op::add(value, Op::triple(u0, w1, u0 + w1 - 2));
    if (u1 && w0)
        value = Op::add(value, Op::triple(u1, w0, u1 + w0 - 2));
    return Op::scale(value, part.frequency);
}
template <bool Wide, bool Walk>
__global__ void compact_weight_kernel(CompactView view, const CompactBip *candidates,
                                      size_t candidate_count, const CompactPart *parts,
                                      size_t part_count, typename Arithmetic<Wide>::Acc *output) {
    using Op = Arithmetic<Wide>;
    size_t candidate_id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (candidate_id >= candidate_count)
        return;
    CompactBip c = candidates[candidate_id];
    auto sum = Op::zero();
    for (size_t i = 0; i < part_count; ++i)
        sum = Op::add(sum, compact_part_value<Wide, Walk>(view, c, parts[i]));
    output[candidate_id] = sum;
}
// With few candidate splits, distribute the observation partitions across a
// block. The same compact inverse-vector lookup is used by both work layouts.
template <bool Wide, bool Walk>
__global__ void compact_weight_block_kernel(CompactView view, const CompactBip *candidates,
    size_t candidate_count, const CompactPart *parts, size_t part_count,
    typename Arithmetic<Wide>::Acc *output) {
    using Op = Arithmetic<Wide>;
    using Acc = typename Op::Acc;
    __shared__ Acc sums[block_size];
    size_t candidate_id = blockIdx.x;
    if (candidate_id >= candidate_count)
        return;
    CompactBip c = candidates[candidate_id];
    Acc sum = Op::zero();
    for (size_t i = threadIdx.x; i < part_count; i += blockDim.x)
        sum = Op::add(sum, compact_part_value<Wide, Walk>(view, c, parts[i]));
    sums[threadIdx.x] = sum;
    __syncthreads();
    for (unsigned stride = blockDim.x / 2; stride; stride >>= 1) {
        if (threadIdx.x < stride)
            sums[threadIdx.x] = Op::add(sums[threadIdx.x], sums[threadIdx.x + stride]);
        __syncthreads();
    }
    if (!threadIdx.x)
        output[candidate_id] = sums[0];
}
// Flat single-copy layout for S2, as in STELAR-X's smaller-side traversal:
// every packed tree has a leaf-order row and an inverse-position row of stride
// `taxa`, so an intersection reads one leaf and one inverse entry per step and
// no per-tree record. Bipartitions are 32-byte aligned for vector loads.
struct alignas(16) FlatBip {
    Id left_tree, left_lo, left_hi, right_tree, right_lo, right_hi, frequency, unused;
};
struct FlatView {
    const Id *__restrict__ order;
    const Id *__restrict__ inverse;
    size_t taxa;
};
__device__ __forceinline__ U64 flat_intersection(const FlatView &v, Id tree_a, Id lo_a,
                                                 Id hi_a, Id tree_b, Id lo_b, Id hi_b) {
    if (hi_a - lo_a > hi_b - lo_b) {
        Id tree = tree_a, lo = lo_a, hi = hi_a;
        tree_a = tree_b; lo_a = lo_b; hi_a = hi_b;
        tree_b = tree; lo_b = lo; hi_b = hi;
    }
    const Id *order = v.order + size_t(tree_a) * v.taxa;
    const Id *inverse = v.inverse + size_t(tree_b) * v.taxa;
    uint32_t count = 0;
    for (Id pos = lo_a; pos < hi_a; ++pos) {
        // An absent species reads none, which no range contains.
        const Id at = inverse[order[pos]];
        count += at >= lo_b && at < hi_b;
    }
    return count;
}
// One pass over [lo, hi) of `tree` counting the species in two target ranges.
__device__ __forceinline__ void flat_classify(const FlatView &v, Id tree, Id lo, Id hi,
                                              Id t0, Id lo0, Id hi0, Id t1, Id lo1, Id hi1,
                                              uint32_t &n0, uint32_t &n1) {
    const Id *order = v.order + size_t(tree) * v.taxa;
    const Id *inverse0 = v.inverse + size_t(t0) * v.taxa;
    // Unsigned at - lo < hi - lo tests lo <= at < hi; none (absent) fails it.
    const Id size0 = hi0 - lo0, size1 = hi1 - lo1;
    if (t0 == t1) {
        for (Id pos = lo; pos < hi; ++pos) {
            const Id at = inverse0[order[pos]];
            n0 += at - lo0 < size0;
            n1 += at - lo1 < size1;
        }
    } else {
        const Id *inverse1 = v.inverse + size_t(t1) * v.taxa;
        for (Id pos = lo; pos < hi; ++pos) {
            const Id taxon = order[pos];
            n0 += inverse0[taxon] - lo0 < size0;
            n1 += inverse1[taxon] - lo1 < size1;
        }
    }
}
// Twice the triplet weight of one observed partition, by the walk of
// compact_part_value. A zero count makes its product zero, so the unsigned
// a + b - 2 never matters when it wraps.
__device__ __forceinline__ U64 flat_part_value(const FlatView &v, const FlatBip &c,
                                               const FlatBip &p) {
    const PairPlan q = plan_pair(c, p);
    uint32_t u0 = 0, u1 = 0;
    flat_classify(v, q.h1_tree, q.h1_lo, q.h1_hi, q.t0_tree, q.t0_lo, q.t0_hi, q.t1_tree,
                  q.t1_lo, q.t1_hi, u0, u1);
    if (!u0 && !u1)
        return 0;
    U64 w0 = 0, w1 = 0;
    if (!u0)
        w0 = flat_intersection(v, q.h2_tree, q.h2_lo, q.h2_hi, q.t0_tree, q.t0_lo, q.t0_hi);
    else if (!u1)
        w1 = flat_intersection(v, q.h2_tree, q.h2_lo, q.h2_hi, q.t1_tree, q.t1_lo, q.t1_hi);
    else {
        uint32_t n0 = 0, n1 = 0;
        flat_classify(v, q.h2_tree, q.h2_lo, q.h2_hi, q.t0_tree, q.t0_lo, q.t0_hi, q.t1_tree,
                      q.t1_lo, q.t1_hi, n0, n1);
        w0 = n0;
        w1 = n1;
    }
    const U64 a = u0, b = u1;
    return (a * w1 * (a + w1 - 2) + b * w0 * (b + w0 - 2)) * U64(p.frequency);
}
__global__ void flat_weight_kernel(FlatView view, const FlatBip *__restrict__ candidates,
                                   size_t candidate_count, const FlatBip *__restrict__ parts,
                                   size_t part_count, U64 *output) {
    const size_t candidate_id = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (candidate_id >= candidate_count)
        return;
    const FlatBip c = candidates[candidate_id];
    U64 sum = 0;
    for (size_t i = 0; i < part_count; ++i)
        sum += flat_part_value(view, c, parts[i]);
    output[candidate_id] = sum;
}
__global__ void flat_weight_block_kernel(FlatView view, const FlatBip *__restrict__ candidates,
                                         size_t candidate_count,
                                         const FlatBip *__restrict__ parts, size_t part_count,
                                         U64 *output) {
    __shared__ U64 sums[block_size];
    const size_t candidate_id = blockIdx.x;
    if (candidate_id >= candidate_count)
        return;
    const FlatBip c = candidates[candidate_id];
    U64 sum = 0;
    for (size_t i = threadIdx.x; i < part_count; i += blockDim.x)
        sum += flat_part_value(view, c, parts[i]);
    sums[threadIdx.x] = sum;
    __syncthreads();
    for (unsigned stride = blockDim.x / 2; stride; stride >>= 1) {
        if (threadIdx.x < stride)
            sums[threadIdx.x] += sums[threadIdx.x + stride];
        __syncthreads();
    }
    if (!threadIdx.x)
        output[candidate_id] = sums[0];
}
// One warp per split visits, in each width class, the partitions whose low
// end lies in [low - width + 1, high] (only these can meet the split's
// interval [low, high]) and scores those that meet it on both pairs of sides.
constexpr unsigned prune_warps = block_size / 32;
__device__ __forceinline__ bool ranges_meet(uint32_t lo1, uint32_t hi1, uint32_t lo2,
                                            uint32_t hi2) {
    return lo1 <= hi2 && lo2 <= hi1;
}
__device__ __forceinline__ uint32_t range_low(const SideRanges &r) {
    return min(r.alo, r.blo);
}
__device__ __forceinline__ U64 warp_down(U64 x, unsigned by) {
    return __shfl_down_sync(0xffffffffu, x, by);
}
__device__ __forceinline__ U128 warp_down(U128 x, unsigned by) {
    return {__shfl_down_sync(0xffffffffu, x.lo, by), __shfl_down_sync(0xffffffffu, x.hi, by)};
}
template <bool Wide, bool Walk>
__global__ void compact_pruned_kernel(CompactView view, const CompactBip *candidates,
    const SideRanges *candidate_ranges, size_t candidate_count, const CompactPart *parts,
    const SideRanges *part_ranges, const PruneClass *classes, unsigned class_count,
    typename Arithmetic<Wide>::Acc *output) {
    using Op = Arithmetic<Wide>;
    const size_t candidate_id = size_t(blockIdx.x) * prune_warps + threadIdx.x / 32;
    const unsigned lane = threadIdx.x % 32;
    if (candidate_id >= candidate_count)
        return; // the whole warp
    const CompactBip c = candidates[candidate_id];
    const SideRanges cr = candidate_ranges[candidate_id];
    const uint32_t low = min(cr.alo, cr.blo), high = max(cr.ahi, cr.bhi);
    auto sum = Op::zero();
    if (low <= high)
        for (unsigned k = 0; k < class_count; ++k) {
            const PruneClass pc = classes[k];
            const uint32_t from = low >= pc.width - 1 ? low - (pc.width - 1) : 0;
            uint32_t first = pc.begin, last = pc.end;
            while (first < last) {
                const uint32_t middle = first + (last - first) / 2;
                if (range_low(part_ranges[middle]) < from)
                    first = middle + 1;
                else
                    last = middle;
            }
            uint32_t end = pc.end;
            for (uint32_t lo = first; lo < end;) {
                const uint32_t middle = lo + (end - lo) / 2;
                if (range_low(part_ranges[middle]) <= high)
                    lo = middle + 1;
                else
                    end = middle;
            }
            for (uint32_t i = first + lane; i < end; i += 32) {
                const SideRanges pr = part_ranges[i];
                if ((ranges_meet(cr.alo, cr.ahi, pr.alo, pr.ahi) &&
                     ranges_meet(cr.blo, cr.bhi, pr.blo, pr.bhi)) ||
                    (ranges_meet(cr.alo, cr.ahi, pr.blo, pr.bhi) &&
                     ranges_meet(cr.blo, cr.bhi, pr.alo, pr.ahi)))
                    sum = Op::add(sum, compact_part_value<Wide, Walk>(view, c, parts[i]));
            }
        }
    for (unsigned by = 16; by; by >>= 1)
        sum = Op::add(sum, warp_down(sum, by));
    if (!lane)
        output[candidate_id] = sum;
}
template <bool Wide, bool Walk>
void launch_compact(const DeviceCompact &device, CompactKernel kernel, size_t count,
                    size_t part_count, typename Arithmetic<Wide>::Acc *scores) {
    if (kernel == CompactKernel::pruned)
        compact_pruned_kernel<Wide, Walk><<<unsigned((count + prune_warps - 1) / prune_warps),
                                            block_size>>>(
            device.view(), device.candidates.data(), device.candidate_ranges.data(), count,
            device.parts.data(), device.part_ranges.data(), device.classes.data(),
            device.class_count, scores);
    else if (kernel == CompactKernel::block)
        compact_weight_block_kernel<Wide, Walk><<<unsigned(count), block_size>>>(
            device.view(), device.candidates.data(), count, device.parts.data(), part_count,
            scores);
    else
        compact_weight_kernel<Wide, Walk><<<unsigned((count + block_size - 1) / block_size),
                                            block_size>>>(
            device.view(), device.candidates.data(), count, device.parts.data(), part_count,
            scores);
}
// The S2/S3 overflow test for the compact paths. A binary partition whose children
// hold x and y leaves resolves x*y*(x+y-2)/2 triplets, and no split draws more
// from it: f(p,q) = p*q*(p+q-2) is increasing and superadditive on the
// integers, so f(a0,b1) + f(b0,a1) <= f(a0+b0, a1+b1) <= f(x,y). The sum over
// partitions bounds every doubled weight; the general bound, total frequency
// times n(n-1)(n-2)/3, exceeds 64 bits already near 20,000 species.
bool compact_fits_64(const std::vector<CompactPart> &parts) {
    const Score limit = Score(LLONG_MAX);
    Score total = 0;
    for (const auto &p : parts) {
        const Score x = p.bip.left_hi - p.bip.left_lo, y = p.bip.right_hi - p.bip.right_lo;
        total += x * y * (x + y - 2) * p.frequency; // below 2^127 per partition
        if (total > limit)
            return false;
    }
    return true;
}
// Runs the flat kernel when every packed tree is single-copy and the sums fit
// 64 bits; returns false (nothing done) otherwise or when it does not fit the
// device budget, so that the compact kernels take the call.
bool flat_single_copy_weights(PackedCompact &packed, bool wide, const Config &cfg,
                              std::vector<Score> &result) {
    if (wide || !packed.previous.empty() || !packed.positions.empty())
        return false;
    const size_t taxa = packed.taxa, trees = packed.trees.size();
    const size_t rows = multiply_size(trees, taxa);
    const size_t bytes = multiply_size(rows, 2 * sizeof(Id)) +
        multiply_size(packed.candidates.size() + packed.parts.size(), sizeof(FlatBip));
    if (bytes > compact_limit(cfg))
        return false;
    std::vector<Id> order(rows, none);
    for (size_t t = 0; t < trees; ++t) {
        const size_t from = packed.trees[t].leaves;
        const size_t to = t + 1 < trees ? packed.trees[t + 1].leaves : packed.leaves.size();
        std::copy(packed.leaves.begin() + from, packed.leaves.begin() + to,
                  order.begin() + t * taxa);
    }
    std::vector<Id>().swap(packed.leaves);
    auto flat = [](const CompactBip &b, uint32_t frequency) {
        return FlatBip{b.left_tree, b.left_lo, b.left_hi, b.right_tree, b.right_lo, b.right_hi,
                       frequency, 0};
    };
    std::vector<FlatBip> candidates, parts;
    candidates.reserve(packed.candidates.size());
    for (const auto &c : packed.candidates)
        candidates.push_back(flat(c, 0));
    std::vector<CompactBip>().swap(packed.candidates);
    parts.reserve(packed.parts.size());
    for (const auto &p : packed.parts)
        parts.push_back(flat(p.bip, p.frequency));
    std::vector<CompactPart>().swap(packed.parts);
    // Sets are interned once, so the two sides of a split or partition often
    // point to different trees, and a walk then reads two inverse rows per
    // species. When one side's species fill a contiguous range of the other
    // side's tree (single-copy rows: span equals size), that range is the
    // same set and the side moves there. No set changes.
    auto relocate = [&](Id from, Id lo, Id hi, Id to, Id &new_lo, Id &new_hi) {
        const Id *row = order.data() + size_t(from) * taxa;
        const Id *inverse = packed.inverse.data() + size_t(to) * taxa;
        Id low = none, high = 0;
        for (Id pos = lo; pos < hi; ++pos) {
            const Id at = inverse[row[pos]];
            if (at == none)
                return false;
            low = std::min(low, at);
            high = std::max(high, at);
            if (high - low >= hi - lo)
                return false;
        }
        new_lo = low;
        new_hi = high + 1;
        return true;
    };
    auto unify = [&](FlatBip &b) {
        if (b.left_tree == b.right_tree)
            return 0;
        const bool left_first = b.left_hi - b.left_lo <= b.right_hi - b.right_lo;
        for (int attempt = 0; attempt < 2; ++attempt) {
            const bool move_left = left_first == (attempt == 0);
            Id lo, hi;
            if (move_left && relocate(b.left_tree, b.left_lo, b.left_hi, b.right_tree, lo, hi)) {
                b.left_tree = b.right_tree;
                b.left_lo = lo;
                b.left_hi = hi;
                return 1;
            }
            if (!move_left && relocate(b.right_tree, b.right_lo, b.right_hi, b.left_tree, lo, hi)) {
                b.right_tree = b.left_tree;
                b.right_lo = lo;
                b.right_hi = hi;
                return 1;
            }
        }
        return 0;
    };
    const auto unify_start = std::chrono::steady_clock::now();
    std::atomic<size_t> unified{0};
    const size_t chunk = 4096, total = candidates.size() + parts.size();
    parallel_for((total + chunk - 1) / chunk, cfg.threads, [&](size_t k) {
        size_t moved = 0;
        for (size_t i = k * chunk; i < std::min(total, (k + 1) * chunk); ++i)
            moved += unify(i < candidates.size() ? candidates[i] : parts[i - candidates.size()]);
        unified += moved;
    });
    size_t split_trees = 0;
    for (const auto &b : candidates)
        split_trees += b.left_tree != b.right_tree;
    for (const auto &b : parts)
        split_trees += b.left_tree != b.right_tree;
    log(cfg, "CUDA flat single-copy I2: " + std::to_string(unified.load()) +
                 " sides moved into their sibling's tree, " + std::to_string(split_trees) +
                 " of " + std::to_string(total) + " still across two trees (" +
                 std::to_string(std::chrono::duration<double>(
                                    std::chrono::steady_clock::now() - unify_start)
                                    .count()) +
                 " s)");
    DeviceArray<Id> device_order, device_inverse;
    DeviceArray<FlatBip> device_candidates, device_parts;
    device_order.upload(order);
    std::vector<Id>().swap(order);
    device_inverse.upload(packed.inverse);
    device_candidates.upload(candidates);
    device_parts.upload(parts);
    const size_t count = candidates.size();
    DeviceArray<U64> scores(count);
    const FlatView view{device_order.data(), device_inverse.data(), taxa};
    const bool by_block = compact_by_block(count);
    log(cfg, std::string("CUDA flat single-copy I2: ") + std::to_string(trees) +
                 " packed trees, " + std::to_string(parts.size()) + " partitions, " +
                 (by_block ? "one block per split" : "one thread per split"));
    if (by_block)
        flat_weight_block_kernel<<<static_cast<unsigned>(count), block_size>>>(
            view, device_candidates.data(), count, device_parts.data(), parts.size(),
            scores.data());
    else
        flat_weight_kernel<<<static_cast<unsigned>((count + block_size - 1) / block_size),
                             block_size>>>(view, device_candidates.data(), count,
                                           device_parts.data(), parts.size(), scores.data());
    check(cudaGetLastError(), "launch flat single-copy I2 weights");
    std::vector<U64> host(count);
    scores.download(host.data(), host.size());
    result.assign(host.begin(), host.end());
    return true;
}
std::vector<Score> compact_i2_cuda_weights(const CandidateSpace &space,
    const Observations &obs, const std::vector<Id> &ids, const Config &cfg) {
    // S2 and S3 (modes 2 and 3) share identical trees, drop partitions that
    // cannot hold a triplet, choose 64-bit sums by the tight per-partition
    // bound and, for single-copy forests, use the flat layout. All four leave
    // every weight exactly as it was; S1 keeps the original compact path.
    const bool s2_s3 = cfg.mode == 2 || cfg.mode == 3;
    PackedCompact packed(space.taxa, s2_s3);
    packed.candidates.reserve(ids.size());
    packed.parts.reserve(obs.partitions.size());
    // Both layouts below are refused when their size exceeds half the budget,
    // and both sizes only grow while packing. Give up as soon as neither can
    // fit, instead of after packing every tree (one inverse row of n species
    // per tree: about 100 GB of host memory for 100K species in S2).
    const size_t limit = compact_limit(cfg);
    auto cannot_fit = [&] {
        if (packed.bytes() <= limit)
            return false;
        if (!s2_s3 || !packed.previous.empty() || !packed.positions.empty())
            return true; // only the compact layout remains
        const size_t flat = multiply_size(multiply_size(packed.trees.size(), packed.taxa),
                                          2 * sizeof(Id)) +
            multiply_size(packed.candidates.size() + packed.parts.size(), sizeof(FlatBip));
        return flat > limit;
    };
    auto mib = [](size_t bytes) { return std::to_string(bytes >> 20) + " MiB"; };
    auto layout = [&] {
        return "limit " + mib(limit) + "; " + std::to_string(packed.trees.size()) +
            " trees, inverse rows " + mib(packed.inverse.size() * sizeof(Id)) + ", leaves " +
            mib(packed.leaves.size() * sizeof(Id)) + ", previous " +
            mib(packed.previous.size() * sizeof(Id)) + ", duplicate rows " +
            mib(packed.positions.size() * sizeof(Id)) + ", candidates " +
            mib(packed.candidates.size() * sizeof(CompactBip)) + ", partitions " +
            mib(packed.parts.size() * sizeof(CompactPart));
    };
    auto too_large = [&](const char *stage, size_t done, size_t total) {
        return CudaMemoryError(std::string("compact I2 forest exceeds CUDA budget at ") + stage +
                               " " + std::to_string(done) + "/" + std::to_string(total) +
                               " (" + layout() + ")");
    };
    for (size_t i = 0; i < ids.size(); ++i) {
        const auto &s = space.splits[ids[i]];
        packed.candidates.push_back(packed.bip(space.sets, s.left, s.right));
        if (cannot_fit())
            throw too_large("candidate", i + 1, ids.size());
    }
    for (size_t i = 0; i < obs.partitions.size(); ++i) {
        const auto &p = obs.partitions[i];
        const CompactBip bip =
            packed.bip(obs.sets, obs.child_sets[p.offset], obs.child_sets[p.offset + 1]);
        if (cannot_fit())
            throw too_large("partition", i + 1, obs.partitions.size());
        // Two children of at most one leaf each (a cherry) hold no triplet.
        if (s2_s3 && bip.left_hi - bip.left_lo < 2 && bip.right_hi - bip.right_lo < 2)
            continue;
        packed.parts.push_back({bip, p.frequency});
    }
    const bool wide = cfg.score_type == "int128" || cfg.score_type == "i128" ||
                      cfg.score_type == "exact" ||
                      (s2_s3 ? !compact_fits_64(packed.parts)
                          : maximum_two_score(obs, space.taxa) > Score(LLONG_MAX));
    std::vector<Score> result(ids.size());
    if (s2_s3 && flat_single_copy_weights(packed, wide, cfg, result)) {
        for (auto &score : result) {
            if (score & 1)
                throw std::runtime_error("nonintegral doubled flat CUDA triplet weight");
            score >>= 1;
        }
        return result;
    }
    CompactKernel kernel = compact_kernel(ids.size(), cfg);
    // The range-pruned kernel strides 32-bit partition indexes by a warp, so it
    // keeps a warp of headroom below 2^32 (far beyond any device's layout).
    if (kernel == CompactKernel::pruned && packed.parts.size() > UINT32_MAX - 32)
        kernel = compact_by_block(ids.size()) ? CompactKernel::block : CompactKernel::thread;
    const bool pruned = kernel == CompactKernel::pruned;
    if (packed.bytes() + (pruned ? prune_bytes(packed) : 0) > limit)
        throw too_large("upload", ids.size(), ids.size());
    if (std::getenv("STELAR_LOG_PACK"))
        log(cfg, "CUDA compact I2 layout: " + layout());
    DeviceCompact device;
    std::string ranges;
    if (pruned) {
        const auto started = std::chrono::steady_clock::now();
        const auto rank = prune_ranks(space);
        std::vector<SideRanges> part_ranges;
        const auto classes = sort_parts(packed, rank, cfg.threads, part_ranges);
        device.upload_ranges(candidate_ranges(packed, rank, cfg.threads), part_ranges, classes);
        ranges = " (" + std::to_string(classes.size()) + " width classes, ranges in " +
                 std::to_string(std::chrono::duration<double>(
                                    std::chrono::steady_clock::now() - started).count()) + " s)";
    }
    device.upload(packed);
    log(cfg, std::string("CUDA compact I2: inline singleton positions, binary-searched duplicate rows, ") +
        (pruned ? "one warp per split over range-pruned partitions" + ranges :
         kernel == CompactKernel::block ? std::string("one block per split")
                                        : std::string("one thread per split")) +
        (wide ? ", 128-bit sums" : ", 64-bit sums"));
    if (wide) {
        DeviceArray<U128> scores(ids.size());
        if (s2_s3)
            launch_compact<true, true>(device, kernel, ids.size(), packed.parts.size(),
                                       scores.data());
        else
            launch_compact<true, false>(device, kernel, ids.size(), packed.parts.size(),
                                        scores.data());
        check(cudaGetLastError(), "launch compact I2 exact 128-bit weights");
        std::vector<U128> host(ids.size());
        scores.download(host.data(), host.size());
        for (size_t i = 0; i < ids.size(); ++i)
            result[i] = (Score(host[i].hi) << 64) | host[i].lo;
    } else {
        DeviceArray<U64> scores(ids.size());
        if (s2_s3)
            launch_compact<false, true>(device, kernel, ids.size(), packed.parts.size(),
                                        scores.data());
        else
            launch_compact<false, false>(device, kernel, ids.size(), packed.parts.size(),
                                         scores.data());
        check(cudaGetLastError(), "launch compact I2 exact 64-bit weights");
        std::vector<U64> host(ids.size());
        scores.download(host.data(), host.size());
        for (size_t i = 0; i < ids.size(); ++i)
            result[i] = host[i];
    }
    for (auto &score : result) {
        if (score & 1)
            throw std::runtime_error("nonintegral doubled compact I2 CUDA triplet weight");
        score >>= 1;
    }
    return result;
}
// The one-piece compact layout holds an inverse row of n species for every
// tree it packs. With duplications, S2's candidate splits come from DISCO
// components, one tree each, so these rows grow with the square of n (about
// 65 GB at 100K species) although each candidate needs only the trees of its
// own two sides. When the layout does not fit, the candidates are scored in
// batches that pack only the trees they use, and when the gene trees alone do
// not fit, their partitions are batched as well (S3 above about 430K species
// on a 24 GB GPU: about 1,000 family trees with one n-wide row each, but few
// candidate trees). The partitions are grouped by the blocks of trees their
// children use first (compact_tiles.hpp). A weight is an integer sum of the
// same exact pair values over all partitions, so the batches add up to the
// one-piece weights exactly.
std::vector<Score> tiled_compact_i2_weights(const CandidateSpace &space,
    const Observations &obs, const std::vector<Id> &ids, const Config &cfg) {
    const auto started = std::chrono::steady_clock::now();
    const bool s2_s3 = cfg.mode == 2 || cfg.mode == 3;
    const size_t taxa = space.taxa, limit = compact_limit(cfg);
    const bool pruned = compact_kernel(ids.size(), cfg) == CompactKernel::pruned;
    const size_t range_bytes = pruned ? sizeof(SideRanges) : 0;
    const std::vector<uint32_t> rank = pruned ? prune_ranks(space) : std::vector<uint32_t>();
    // The partitions the one-piece path keeps, and its 64-bit decision.
    std::vector<uint32_t> kept;
    kept.reserve(obs.partitions.size());
    Score bound = 0;
    bool fits_64 = true;
    for (size_t i = 0; i < obs.partitions.size(); ++i) {
        const auto &p = obs.partitions[i];
        const auto &a = obs.sets.range_records[obs.child_sets[p.offset]];
        const auto &b = obs.sets.range_records[obs.child_sets[p.offset + 1]];
        if (s2_s3 && a.hi - a.lo < 2 && b.hi - b.lo < 2)
            continue; // a cherry holds no triplet
        kept.push_back(static_cast<uint32_t>(i));
        if (fits_64) {
            const Score x = a.hi - a.lo, y = b.hi - b.lo;
            bound += x * y * (x + y - 2) * p.frequency;
            fits_64 = bound <= Score(LLONG_MAX);
        }
    }
    const bool wide = cfg.score_type == "int128" || cfg.score_type == "i128" ||
                      cfg.score_type == "exact" ||
                      (s2_s3 ? !fits_64 : maximum_two_score(obs, space.taxa) > Score(LLONG_MAX));
    auto part_trees = [&](Id i) {
        const auto offset = obs.partitions[i].offset;
        return compact_tiles::Trees{obs.sets.range_records[obs.child_sets[offset]].tree,
                                    obs.sets.range_records[obs.child_sets[offset + 1]].tree};
    };
    auto candidate_trees = [&](Id i) {
        const auto &s = space.splits[ids[i]];
        return compact_tiles::Trees{space.sets.range_records[s.left].tree,
                                    space.sets.range_records[s.right].tree};
    };
    // Candidates ordered by their trees, so that a batch shares its trees.
    std::vector<Id> order(ids.size());
    {
        std::vector<uint64_t> key(ids.size());
        for (size_t i = 0; i < ids.size(); ++i) {
            const auto [a, b] = candidate_trees(i);
            key[i] = uint64_t(std::min(a, b)) << 32 | std::max(a, b);
        }
        std::iota(order.begin(), order.end(), 0u);
        std::stable_sort(order.begin(), order.end(),
                         [&](Id x, Id y) { return key[x] < key[y]; });
    }
    const compact_tiles::Side observations(
        obs.sets.indexed_trees.size(), kept, sizeof(CompactPart) + range_bytes, part_trees,
        [&](Id t) { return PackedCompact::tree_bytes(*obs.sets.indexed_trees[t], taxa); });
    const compact_tiles::Side candidates(
        space.sets.indexed_trees.size(), order, sizeof(CompactBip) + range_bytes, candidate_trees,
        [&](Id t) { return PackedCompact::tree_bytes(*space.sets.indexed_trees[t], taxa); });
    const size_t obs_total = observations.total, cand_total = candidates.total;
    // The gene-tree side stays in one piece whenever it leaves a quarter of the
    // budget to the candidates; otherwise the two sides share the budget.
    // The range-pruned kernel also uploads its class table.
    const size_t table = pruned ? prune_bytes(PackedCompact(taxa)) : 0;
    const size_t plan = limit - std::min(limit, table);
    size_t obs_share, cand_share;
    if (obs_total + std::min(cand_total, plan / 4) <= plan) {
        obs_share = obs_total;
        cand_share = plan - obs_total;
    } else {
        cand_share = std::min(cand_total, plan / 2);
        obs_share = plan - cand_share;
    }
    const size_t blocks = observations.group_partitions(kept, part_trees, obs_share);
    const auto obs_ends = observations.batches(kept, part_trees, obs_share, "partition");
    const auto cand_ends = candidates.batches(order, candidate_trees, cand_share, "candidate");
    auto mib = [](size_t bytes) { return std::to_string(bytes >> 20) + " MiB"; };
    log(cfg, "CUDA compact I2 in tiles: " + std::to_string(cand_ends.size()) +
                 " candidate batch(es) x " + std::to_string(obs_ends.size()) +
                 " partition batch(es) within " + mib(limit) + " (gene-tree side " +
                 mib(obs_total) + " in " + std::to_string(blocks) + " tree block(s), " +
                 std::to_string(kept.size()) + " partitions; candidate side " + mib(cand_total) +
                 "), " + (pruned ? "range-pruned, " : "") + (wide ? "128-bit sums" : "64-bit sums"));
    std::vector<Score> sums(ids.size(), 0);
    double kernels = 0;
    size_t tile = 0;
    const size_t tiles = obs_ends.size() * cand_ends.size();
    for (size_t ob = 0, ob_begin = 0; ob < obs_ends.size(); ob_begin = obs_ends[ob++]) {
        PackedCompact packed(taxa, s2_s3);
        packed.parts.reserve(obs_ends[ob] - ob_begin);
        for (size_t k = ob_begin; k < obs_ends[ob]; ++k) {
            const auto &p = obs.partitions[kept[k]];
            packed.parts.push_back(
                {packed.bip(obs.sets, obs.child_sets[p.offset], obs.child_sets[p.offset + 1]),
                 p.frequency});
        }
        std::vector<SideRanges> part_ranges;
        std::vector<PruneClass> classes;
        if (pruned)
            classes = sort_parts(packed, rank, cfg.threads, part_ranges);
        const auto gene_side = packed.mark();
        for (size_t cb = 0, cb_begin = 0; cb < cand_ends.size(); cb_begin = cand_ends[cb++]) {
            const size_t count = cand_ends[cb] - cb_begin;
            packed.candidates.reserve(count);
            for (size_t k = cb_begin; k < cand_ends[cb]; ++k) {
                const auto &s = space.splits[ids[order[k]]];
                packed.candidates.push_back(packed.bip(space.sets, s.left, s.right));
            }
            if (packed.bytes() + (pruned ? prune_bytes(packed) : 0) > limit)
                throw CudaMemoryError("compact I2 tile exceeds its planned budget");
            const auto launched = std::chrono::steady_clock::now();
            {
                DeviceCompact device;
                device.upload(packed);
                const CompactKernel kernel = pruned ? CompactKernel::pruned :
                    compact_by_block(count) ? CompactKernel::block : CompactKernel::thread;
                if (pruned)
                    device.upload_ranges(candidate_ranges(packed, rank, cfg.threads), part_ranges,
                                         classes);
                if (wide) {
                    DeviceArray<U128> scores(count);
                    if (s2_s3)
                        launch_compact<true, true>(device, kernel, count,
                                                   packed.parts.size(), scores.data());
                    else
                        launch_compact<true, false>(device, kernel, count,
                                                    packed.parts.size(), scores.data());
                    check(cudaGetLastError(), "launch tiled compact I2 128-bit weights");
                    std::vector<U128> host(count);
                    scores.download(host.data(), host.size());
                    for (size_t k = 0; k < count; ++k)
                        sums[order[cb_begin + k]] += (Score(host[k].hi) << 64) | host[k].lo;
                } else {
                    DeviceArray<U64> scores(count);
                    if (s2_s3)
                        launch_compact<false, true>(device, kernel, count,
                                                    packed.parts.size(), scores.data());
                    else
                        launch_compact<false, false>(device, kernel, count,
                                                     packed.parts.size(), scores.data());
                    check(cudaGetLastError(), "launch tiled compact I2 64-bit weights");
                    std::vector<U64> host(count);
                    scores.download(host.data(), host.size());
                    for (size_t k = 0; k < count; ++k)
                        sums[order[cb_begin + k]] += host[k];
                }
            }
            const double seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - launched).count();
            kernels += seconds;
            ++tile;
            if (tiles <= 64 || tile % 16 == 0 || tile == tiles)
                log(cfg, "CUDA compact I2 tile " + std::to_string(tile) + "/" +
                             std::to_string(tiles) + ": " + std::to_string(count) +
                             " candidates, " + std::to_string(packed.parts.size()) +
                             " partitions, " + mib(packed.bytes()) + ", " +
                             std::to_string(seconds) + " s");
            packed.rollback(gene_side);
        }
    }
    for (auto &score : sums) {
        if (score & 1)
            throw std::runtime_error("nonintegral doubled tiled compact I2 CUDA triplet weight");
        score >>= 1;
    }
    log(cfg, "CUDA compact I2 tiles: " + std::to_string(tiles) + " in " +
                 std::to_string(std::chrono::duration<double>(
                                    std::chrono::steady_clock::now() - started).count()) +
                 " s, device " + std::to_string(kernels) + " s");
    return sums;
}
std::vector<Score> indexed_cuda_weights(const CandidateSpace &space, const Observations &obs,
                                       const std::vector<Id> &ids, const Config &cfg) {
    std::vector<Score> result(ids.size());
    if (ids.empty() || obs.partitions.empty())
        return result;
    if (!space.sets.indexed() || !obs.sets.indexed())
        throw std::invalid_argument("I2 CUDA weights require indexed candidates and observations");
    if (compact_i2_eligible(space, obs, ids)) {
        try {
            return compact_i2_cuda_weights(space, obs, ids, cfg);
        } catch (const CudaMemoryError &e) {
            log(cfg, std::string("CUDA compact I2 does not fit in one piece; scoring it in tiles: ") +
                         e.what());
        }
        const bool pruned = compact_kernel(ids.size(), cfg) == CompactKernel::pruned;
        try {
            return tiled_compact_i2_weights(space, obs, ids, cfg);
        } catch (const CudaMemoryError &e) {
            log(cfg, std::string(pruned ? "CUDA range-pruned compact I2 tiles do not fit; "
                                          "scoring the tiles without pruning: "
                                        : "CUDA compact I2 tiles do not fit; "
                                          "using exact indexed CUDA path: ") + e.what());
        }
        // Pruning only skips pairs that contribute zero, so the unpruned
        // kernels give the same weights with less memory per partition.
        if (pruned) {
            const char *previous = kernel_override;
            kernel_override = "unpruned";
            try {
                auto weights = tiled_compact_i2_weights(space, obs, ids, cfg);
                kernel_override = previous;
                return weights;
            } catch (const CudaMemoryError &e) {
                kernel_override = previous;
                log(cfg, std::string("CUDA compact I2 tiles do not fit; using exact indexed CUDA path: ") +
                             e.what());
            } catch (...) {
                kernel_override = previous;
                throw;
            }
        }
    }
    Score bound = maximum_two_score(obs, space.taxa);
    bool wide = bound > Score(LLONG_MAX) || cfg.score_type == "int128" ||
                cfg.score_type == "i128" || cfg.score_type == "exact";
    const size_t available = budget(cfg), static_limit = available / 2;
    DeviceIndexed observation_device, candidate_device;
    DeviceArray<Id> sides_device;
    DeviceArray<U128> scores128;
    DeviceArray<U64> scores64;
    std::vector<U128> host128;
    std::vector<U64> host64;
    size_t observation_begin = 0, stages = 0, completed = 0;
    auto last = std::chrono::steady_clock::now();
    while (observation_begin < obs.partitions.size()) {
        PackedIndexed observations;
        size_t end = observation_begin;
        while (end < obs.partitions.size()) {
            size_t extra = observations.extra_part_bytes(obs, end);
            if (extra > static_limit)
                throw std::runtime_error("one I2 observation forest exceeds CUDA staging budget");
            if (!observations.parts.empty() && observations.bytes() + extra > static_limit)
                break;
            observations.append_part(obs, end++);
        }
        candidate_device.release();
        observation_device.release();
        observation_device.upload(observations);
        ++stages;
        // Device forest ownership is call-local; host staging buffers are not
        // retained beside the next stage after upload.
        const size_t part_count = observations.parts.size();
        observations = PackedIndexed();
        const size_t free = budget(cfg) + candidate_device.bytes() + sides_device.bytes() +
                            scores128.bytes() + scores64.bytes();
        const size_t minimum = 2 * sizeof(Id) + 2 * sizeof(IndexedRange) + sizeof(U128);
        size_t max_batch = choose_split_batch(ids.size(), minimum, free,
                                             observation_device.bytes(), cfg);
        for (size_t begin = 0; begin < ids.size();) {
            PackedIndexed candidates;
            std::vector<Id> sides;
            size_t end_split = begin;
            while (end_split < ids.size() && end_split - begin < max_batch) {
                const auto &s = space.splits.at(ids[end_split]);
                size_t extra = candidates.extra_set_bytes(space.sets, s.left) +
                               candidates.extra_set_bytes(space.sets, s.right) + 2 * sizeof(Id) +
                               (wide ? sizeof(U128) : sizeof(U64));
                size_t used = candidates.bytes() + sides.size() * sizeof(Id) +
                              (end_split - begin) * (wide ? sizeof(U128) : sizeof(U64));
                if (extra > free)
                    throw std::runtime_error("one I2 candidate forest exceeds CUDA staging budget");
                if (end_split > begin && used + extra > free)
                    break;
                sides.push_back(candidates.append_set(space.sets, s.left));
                sides.push_back(candidates.append_set(space.sets, s.right));
                ++end_split;
            }
            size_t count = end_split - begin;
            if (count < max_batch && end_split < ids.size() &&
                (cfg.no_gpu_batch || cfg.gpu_batch_size > 0 || cfg.gpu_batches > 0))
                throw std::runtime_error("explicit I2 candidate batch exceeds CUDA staging budget");
            // A different tuple batch can change the balance between leaf
            // arrays, sparse rows and set descriptors. Do not retain the
            // per-array maxima of previous forests beyond the joint budget.
            candidate_device.release();
            candidate_device.upload(candidates);
            sides_device.upload(sides);
            if (wide) {
                scores128.reserve(count);
                indexed_weight_kernel<true><<<static_cast<unsigned>(count), block_size>>>(
                    candidate_device.view(), sides_device.data(), count, observation_device.view(),
                    observation_device.children.data(), observation_device.parts.data(), part_count,
                    scores128.data());
                check(cudaGetLastError(), "launch I2 exact 128-bit weights");
                host128.resize(count);
                scores128.download(host128.data(), count);
                for (size_t i = 0; i < count; ++i)
                    result[begin + i] += (Score(host128[i].hi) << 64) | host128[i].lo;
            } else {
                scores64.reserve(count);
                indexed_weight_kernel<false><<<static_cast<unsigned>(count), block_size>>>(
                    candidate_device.view(), sides_device.data(), count, observation_device.view(),
                    observation_device.children.data(), observation_device.parts.data(), part_count,
                    scores64.data());
                check(cudaGetLastError(), "launch I2 exact 64-bit weights");
                host64.resize(count);
                scores64.download(host64.data(), count);
                for (size_t i = 0; i < count; ++i)
                    result[begin + i] += host64[i];
            }
            begin = end_split;
            completed += count;
            auto now = std::chrono::steady_clock::now();
            if (cfg.gpu_progress > 0 &&
                std::chrono::duration<double>(now - last).count() >= cfg.gpu_progress) {
                log(cfg, "CUDA I2 weight progress " + std::to_string(completed) +
                             " split-stages completed");
                last = now;
            }
        }
        observation_begin = end;
    }
    for (auto &score : result) {
        if (score & 1)
            throw std::runtime_error("nonintegral doubled I2 CUDA triplet weight");
        score >>= 1;
    }
    log(cfg, "CUDA I2 indexed/binary-search triplet weights: " + std::to_string(ids.size()) +
                 " splits, " + std::to_string(obs.partitions.size()) + " partitions, " +
                 (wide ? "128-bit" : "64-bit") + ", " + std::to_string(stages) +
                 " observation stage(s)");
    return result;
}

// Leaf-only pair queries use an Euler RMQ. The low 32 bits carry subtree size;
// the high 32 bits carry depth, making unsigned minimum return the LCA size.
struct SimTree {
    uint64_t leaf_offset, rmq_offset;
    uint32_t leaves, euler;
};
struct SimBatch {
    std::vector<SimTree> trees;
    std::vector<Id> taxa;
    std::vector<uint32_t> first;
    std::vector<U64> rmq;
    size_t bytes() const {
        return trees.size() * sizeof(SimTree) + taxa.size() * sizeof(Id) +
               first.size() * sizeof(uint32_t) + rmq.size() * sizeof(U64);
    }
};
void append_sim_tree(const Tree &t, SimBatch &batch) {
    auto post = t.postorder();
    if (t.root == none || t.leaves.size() < 3)
        return;
    std::vector<uint32_t> sizes(t.nodes.size());
    for (Id v : post) {
        if (t.nodes[v].taxon != none)
            sizes[v] = 1;
        else
            for (Id c = t.nodes[v].child; c != none; c = t.nodes[c].next)
                sizes[v] += sizes[c];
    }
    const uint32_t k = sizes[t.root];
    if (k < 3)
        return;
    std::vector<U64> euler;
    std::vector<std::pair<Id, uint32_t>> leaves;
    struct Frame {
        Id node, child;
        uint32_t depth;
    };
    std::vector<Frame> stack;
    auto enter = [&](Id v, uint32_t depth) {
        if (t.nodes[v].taxon != none)
            leaves.emplace_back(t.nodes[v].taxon, static_cast<uint32_t>(euler.size()));
        euler.push_back((U64(depth) << 32) | sizes[v]);
        stack.push_back({v, t.nodes[v].child, depth});
    };
    enter(t.root, 0);
    while (!stack.empty()) {
        Frame &f = stack.back();
        if (f.child != none) {
            Id c = f.child;
            f.child = t.nodes[c].next;
            uint32_t d = f.depth + 1;
            enter(c, d);
        } else {
            stack.pop_back();
            if (!stack.empty()) {
                const Frame &p = stack.back();
                euler.push_back((U64(p.depth) << 32) | sizes[p.node]);
            }
        }
    }
    if (euler.size() > UINT32_MAX)
        throw std::length_error("single CUDA similarity tree too large");
    std::sort(leaves.begin(), leaves.end());
    for (size_t i = 1; i < leaves.size(); ++i)
        if (leaves[i - 1].first == leaves[i].first)
            throw std::invalid_argument("triplet similarity expects single-copy DISCO trees");
    SimTree desc{batch.taxa.size(), batch.rmq.size(), k, static_cast<uint32_t>(euler.size())};
    for (const auto &l : leaves) {
        batch.taxa.push_back(l.first);
        batch.first.push_back(l.second);
    }
    batch.rmq.insert(batch.rmq.end(), euler.begin(), euler.end());
    size_t length = euler.size();
    for (size_t span = 2; span <= length; span *= 2) {
        size_t previous = batch.rmq.size() - length;
        for (size_t i = 0; i < length; ++i)
            batch.rmq.push_back(std::min(batch.rmq[previous + i],
                                         batch.rmq[previous + std::min(length - 1, i + span / 2)]));
        if (span > length / 2)
            break;
    }
    batch.trees.push_back(desc);
}
__device__ int leaf_position(Id x, SimTree t, const Id *taxa, const uint32_t *first) {
    uint32_t lo = 0, hi = t.leaves;
    while (lo < hi) {
        uint32_t mid = lo + (hi - lo) / 2;
        if (taxa[t.leaf_offset + mid] < x)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo < t.leaves && taxa[t.leaf_offset + lo] == x
               ? static_cast<int>(first[t.leaf_offset + lo])
               : -1;
}
__device__ void decode_pair(uint64_t p, uint32_t n, uint32_t &a, uint32_t &b) {
    // Match Matrix's row-major upper triangle exactly. Integer binary search
    // also avoids rounding near row boundaries for very large species counts.
    uint64_t lo = 0, hi = n - 1;
    while (lo + 1 < hi) {
        uint64_t mid = lo + (hi - lo) / 2, start = mid * n - mid * (mid + 1) / 2;
        if (start <= p)
            lo = mid;
        else
            hi = mid;
    }
    a = static_cast<uint32_t>(lo);
    b = static_cast<uint32_t>(lo + 1 + p - (lo * n - lo * (lo + 1) / 2));
}
__global__ void similarity_kernel(uint64_t start, size_t count, uint32_t n, const SimTree *trees,
                                  size_t tree_count, const Id *taxa, const uint32_t *first,
                                  const U64 *rmq, U64 *numerator, U64 *denominator) {
    size_t at = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (at >= count)
        return;
    uint32_t a, b;
    decode_pair(start + at, n, a, b);
    U64 num = 0, den = 0;
    for (size_t i = 0; i < tree_count; ++i) {
        SimTree t = trees[i];
        int p = leaf_position(a, t, taxa, first), q = leaf_position(b, t, taxa, first);
        if (p < 0 || q < 0)
            continue;
        if (p > q) {
            int tmp = p;
            p = q;
            q = tmp;
        }
        uint32_t length = q - p + 1, level = 31 - __clz(length), span = 1U << level;
        uint64_t off = t.rmq_offset + uint64_t(level) * t.euler;
        U64 lca = min(rmq[off + p], rmq[off + q - span + 1]);
        num += t.leaves - static_cast<uint32_t>(lca);
        den += t.leaves - 2;
    }
    numerator[at] = num;
    denominator[at] = den;
}

// A selected-set cache contains O(S ceil(m/64)) bits, not an n^3 tensor.
// The outgroup row convention mirrors the Java focus accessor exactly.
__global__ void select_sets_kernel(const GSet *sets, const U64 *bits, size_t count,
                                   const Id *selected, uint32_t m, uint32_t words, U64 *output) {
    size_t at = size_t(blockIdx.x) * blockDim.x + threadIdx.x, total = count * words;
    if (at >= total)
        return;
    size_t s = at / words;
    uint32_t w = at % words;
    U64 value = 0;
    for (uint32_t j = w * 64; j < min(m, (w + 1) * 64); ++j)
        if (has(bits, sets[s], selected[j]))
            value |= 1ULL << (j & 63);
    output[at] = value;
}
__device__ void add_focus_partition(const GPart p, const Id *children, const U64 *selected,
                                    const Id *selected_ids, uint32_t words, uint32_t m,
                                    uint32_t side, U64 *pair, U64 *sister) {
    const U64 *xb = selected + size_t(children[p.offset + side]) * words;
    for (uint32_t out = 0; out < p.children; ++out) {
        if (out == side)
            continue;
        const U64 *ob = selected + size_t(children[p.offset + out]) * words;
        for (uint32_t wa = 0; wa < words; ++wa) {
            U64 aa = ob[wa];
            while (aa) {
                unsigned bit = __ffsll(aa) - 1;
                aa &= aa - 1;
                uint32_t a = wa * 64 + bit;
                // Enumerate once and preserve Java's GLOBAL-ID upper orientation,
                // even when the selected backbone is in an unsorted DFS order.
                for (uint32_t wb = wa; wb < words; ++wb) {
                    U64 bb = ob[wb];
                    if (wb == wa)
                        bb &= (bit == 63 ? 0ULL : (~0ULL << (bit + 1)));
                    while (bb) {
                        unsigned bbit = __ffsll(bb) - 1;
                        bb &= bb - 1;
                        uint32_t b = wb * 64 + bbit;
                        size_t cell = selected_ids[a] < selected_ids[b] ? size_t(a) * m + b
                                                                        : size_t(b) * m + a;
                        atomicAdd(pair + cell, U64(p.frequency));
                    }
                }
                for (uint32_t wb = 0; wb < words; ++wb) {
                    U64 bb = xb[wb];
                    while (bb) {
                        unsigned bbit = __ffsll(bb) - 1;
                        bb &= bb - 1;
                        uint32_t b = wb * 64 + bbit;
                        if (a != b)
                            atomicAdd(sister + size_t(a) * m + b, U64(p.frequency));
                    }
                }
            }
        }
    }
}
__global__ void focus_kernel(const GSet *sets, const U64 *bits, const Id *children,
                             const GPart *parts, size_t count, const U64 *selected,
                             const Id *selected_ids, uint32_t words, uint32_t m, const Id *queries,
                             const U64 *query_masks,
                             U64 *output) {
    size_t at = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (at >= count)
        return;
    if (query_masks && !(query_masks[at] & (1ULL << blockIdx.y)))
        return;
    Id x = queries[blockIdx.y];
    output += size_t(blockIdx.y) * 2 * size_t(m) * m;
    GPart p = parts[at];
    for (uint32_t side = 0; side < p.children; ++side)
        if (has(bits, sets[children[p.offset + side]], x))
            add_focus_partition(p, children, selected, selected_ids, words, m, side, output,
                                output + size_t(m) * m);
}
} // namespace

bool cuda_available(std::string *reason) {
    int count = 0;
    cudaError_t e = cudaGetDeviceCount(&count);
    if (e != cudaSuccess || count == 0) {
        if (reason)
            *reason = e == cudaSuccess ? "no CUDA device" : cudaGetErrorString(e);
        cudaGetLastError();
        return false;
    }
    if (reason) {
        cudaDeviceProp properties{};
        int device = 0;
        if (cudaGetDevice(&device) == cudaSuccess &&
            cudaGetDeviceProperties(&properties, device) == cudaSuccess)
            *reason = std::string(properties.name) + " (compute " +
                      std::to_string(properties.major) + "." + std::to_string(properties.minor) +
                      ")";
        else
            *reason = "CUDA device available";
    }
    return true;
}

// An exact shortcut in front of the I2 weights: a split whose two sides hold
// one species each (a cherry) covers no triplet, since f(a, b) = ab(a + b - 2)
// is 0 for a, b <= 1. Its weight is 0 without scoring, and in the thread
// kernel (one split per thread) the remaining splits fill fewer warps.
//
// Benchmark hooks (both give the same weights):
// - STELAR_I2_ORDER=desc|asc scores the remaining splits by decreasing or
//   increasing size instead of in the callers' order (warps of similar walks,
//   at the cost of uneven blocks);
// - STELAR_WEIGHT_BENCH=1 (or N) scores each call with at least 100,000 (or N)
//   splits three times, with the thread, block and range-pruned compact
//   kernels for every tile, logs the times, and checks that the weights agree.
std::vector<Score> ordered_indexed_cuda_weights(const CandidateSpace &space,
    const Observations &obs, const std::vector<Id> &ids, const Config &cfg) {
    std::vector<Score> result(ids.size(), 0);
    std::vector<std::pair<uint64_t, uint32_t>> keyed;
    keyed.reserve(ids.size());
    for (size_t i = 0; i < ids.size(); ++i) {
        const auto &s = space.splits[ids[i]];
        const uint64_t a = space.sets.count(s.left), b = space.sets.count(s.right);
        if (a <= 1 && b <= 1)
            continue;
        keyed.push_back({(a + b) << 32 | std::min(a, b), static_cast<uint32_t>(i)});
    }
    if (ids.size() >= 100000)
        log(cfg, "CUDA I2 weights: " + std::to_string(ids.size() - keyed.size()) + " of " +
                     std::to_string(ids.size()) + " splits are cherries (weight 0, not scored)");
    auto score = [&](const std::string &order) {
        auto sorted = keyed;
        if (order == "asc")
            std::sort(sorted.begin(), sorted.end());
        else if (order == "desc")
            std::sort(sorted.begin(), sorted.end(), [](const auto &x, const auto &y) {
                return x.first != y.first ? x.first > y.first : x.second < y.second;
            });
        std::vector<Id> scored(sorted.size());
        for (size_t k = 0; k < sorted.size(); ++k)
            scored[k] = ids[sorted[k].second];
        const auto weights = indexed_cuda_weights(space, obs, scored, cfg);
        std::vector<Score> out(ids.size(), 0);
        for (size_t k = 0; k < sorted.size(); ++k)
            out[sorted[k].second] = weights[k];
        return out;
    };
    const char *order = std::getenv("STELAR_I2_ORDER");
    const char *bench = std::getenv("STELAR_WEIGHT_BENCH");
    const unsigned long long bench_min = bench && *bench ? std::strtoull(bench, nullptr, 10) : 0;
    if (bench_min && ids.size() >= (bench_min == 1 ? 100000ULL : bench_min)) {
        const char *usual = kernel_name(compact_kernel(keyed.size(), cfg));
        // STELAR_WEIGHT_BENCH_KERNELS: the kernels to compare, comma-separated
        // (default thread,block,pruned); the first one's weights are returned.
        std::vector<std::string> variants;
        {
            const char *list = std::getenv("STELAR_WEIGHT_BENCH_KERNELS");
            std::stringstream in(list && *list ? list : "thread,block,pruned");
            for (std::string name; std::getline(in, name, ',');)
                if (name == "thread" || name == "block" || name == "pruned")
                    variants.push_back(name);
            if (variants.empty())
                throw std::invalid_argument("STELAR_WEIGHT_BENCH_KERNELS names no kernel");
        }
        for (const std::string &variant : variants) {
            const auto started = std::chrono::steady_clock::now();
            kernel_override = kernel_name(variant == "pruned" ? CompactKernel::pruned :
                                          variant == "block"  ? CompactKernel::block
                                                              : CompactKernel::thread);
            std::vector<Score> weights;
            try {
                weights = score(order ? order : "input");
            } catch (...) {
                kernel_override = nullptr;
                throw;
            }
            kernel_override = nullptr;
            log(cfg, "CUDA I2 weight bench: " + variant + " kernel" +
                         (variant == usual ? " (default)" : "") + " " +
                         std::to_string(std::chrono::duration<double>(
                                            std::chrono::steady_clock::now() - started).count()) +
                         " s");
            if (variant == variants.front())
                result = std::move(weights);
            else if (weights != result)
                throw std::runtime_error("CUDA I2 weight bench: the " + variant +
                                         " kernel changed a weight");
        }
        return result;
    }
    return score(order ? order : "input");
}

std::vector<Score> cuda_weights(const CandidateSpace &space, const Observations &obs,
                                const std::vector<Id> &ids, const Config &cfg) {
    if (space.sets.indexed() || obs.sets.indexed())
        return ordered_indexed_cuda_weights(space, obs, ids, cfg);
    std::vector<Score> result(ids.size(), 0);
    if (ids.empty() || obs.partitions.empty())
        return result;
    Score bound = maximum_two_score(obs, space.taxa);
    bool wide = bound > Score(LLONG_MAX) || cfg.score_type == "int128" ||
                cfg.score_type == "i128" || cfg.score_type == "exact";
    const size_t words = (space.taxa + 63) / 64, per_split = 2 * words * sizeof(U64) + sizeof(U128);
    const size_t available = budget(cfg), resident = resident_bytes(obs);
    bool full = resident < available * 2 / 3;
    // Oversized observations are staged by whole partitions. The only scores
    // retained across stages are one exact accumulator per candidate split.
    std::vector<std::pair<size_t, size_t>> stages;
    if (full)
        stages.emplace_back(0, obs.partitions.size());
    else {
        size_t start = 0, bytes = 0, limit = available / 2;
        for (size_t i = 0; i < obs.partitions.size(); ++i) {
            const auto &p = obs.partitions[i];
            size_t need = sizeof(GPart) + p.children * (sizeof(Id) + sizeof(GSet));
            for (uint32_t j = 0; j < p.children; ++j)
                need += obs.sets.records[obs.child_sets[p.offset + j]].words * sizeof(U64);
            if (need > limit)
                throw std::runtime_error("one observation exceeds CUDA staging budget");
            if (bytes && need > limit - bytes) {
                stages.emplace_back(start, i);
                start = i;
                bytes = 0;
            }
            bytes += need;
        }
        stages.emplace_back(start, obs.partitions.size());
    }
    log(cfg, "CUDA exact triplet weights: " + std::to_string(ids.size()) + " splits, " +
                 std::to_string(obs.partitions.size()) + " partitions, " +
                 (wide ? "128-bit" : "64-bit") + ", " + std::to_string(stages.size()) +
                 " observation stage(s)");
    DeviceObservations device;
    DeviceArray<U64> candidates;
    DeviceArray<U128> scores128;
    DeviceArray<U64> scores64;
    std::vector<U64> packed, host64;
    std::vector<U128> host128;
    auto last = std::chrono::steady_clock::now();
    size_t completed = 0, total = stages.size() * ids.size();
    for (const auto &stage : stages) {
        PackedObservations p;
        if (full)
            device.upload_whole(obs);
        else {
            p = pack_observations(obs, stage.first, stage.second, false);
            device.upload(p);
        }
        const size_t partition_count = stage.second - stage.first;
        size_t current = budget(cfg) + candidates.bytes() + scores128.bytes() + scores64.bytes();
        size_t batch = choose_split_batch(ids.size(), per_split, current, resident, cfg);
        candidates.reserve(2 * words * batch);
        if (wide)
            scores128.reserve(batch);
        else
            scores64.reserve(batch);
        for (size_t begin = 0; begin < ids.size(); begin += batch) {
            size_t count = std::min(batch, ids.size() - begin);
            pack_candidates(space, ids, begin, count, words, packed);
            candidates.upload(packed);
            if (wide) {
                weight_kernel<true><<<static_cast<unsigned>(count), block_size>>>(
                    candidates.data(), words, count, device.sets.data(), device.bits.data(),
                    device.children.data(), device.parts.data(), partition_count, scores128.data());
                check(cudaGetLastError(), "launch exact 128-bit weights");
                host128.resize(count);
                scores128.download(host128.data(), count);
                for (size_t i = 0; i < count; ++i)
                    result[begin + i] += (Score(host128[i].hi) << 64) | host128[i].lo;
            } else {
                weight_kernel<false><<<static_cast<unsigned>(count), block_size>>>(
                    candidates.data(), words, count, device.sets.data(), device.bits.data(),
                    device.children.data(), device.parts.data(), partition_count, scores64.data());
                check(cudaGetLastError(), "launch exact 64-bit weights");
                host64.resize(count);
                scores64.download(host64.data(), count);
                for (size_t i = 0; i < count; ++i)
                    result[begin + i] += host64[i];
            }
            completed += count;
            auto now = std::chrono::steady_clock::now();
            if (cfg.gpu_progress > 0 &&
                std::chrono::duration<double>(now - last).count() >= cfg.gpu_progress) {
                log(cfg, "CUDA weight progress " + std::to_string(completed) + "/" +
                             std::to_string(total));
                last = now;
            }
        }
    }
    for (auto &score : result) {
        if (score & 1)
            throw std::runtime_error("nonintegral doubled CUDA triplet weight");
        score >>= 1;
    }
    return result;
}

bool cuda_triplet_matrix(const std::vector<Tree> &trees, size_t n, const Config &cfg,
                         Matrix &output) {
    if (!cuda_available())
        return false;
    if (n > UINT32_MAX)
        throw std::length_error("too many CUDA taxa");
    // triplet_matrix normally passes an already allocated, zeroed Matrix(n).
    // Reuse that packed buffer instead of transiently allocating a second
    // O(n^2) matrix; direct callers may still pass an empty or reused matrix.
    const size_t pairs = n * (n ? n - 1 : 0) / 2;
    if (output.n != n || output.values.size() != pairs)
        output = Matrix(n);
    else
        std::fill(output.values.begin(), output.values.end(), 0.0);
    if (n < 2 || trees.empty())
        return true;
    size_t limit = similarity_budget(cfg);
    size_t tile = std::min(pairs, std::max(size_t(1), (limit / 3) / (2 * sizeof(U64))));
    // gpu_tile is the edge length of the pair output tile; zero selects budget.
    if (cfg.gpu_tile > 0)
        tile = std::min(tile, multiply_size(size_t(cfg.gpu_tile), size_t(cfg.gpu_tile)));
    DeviceArray<U64> num(tile), den(tile), rmq;
    DeviceArray<SimTree> desc;
    DeviceArray<Id> taxa;
    DeviceArray<uint32_t> first;
    std::vector<U64> hnum(tile), hden(tile), denominators(pairs, 0);
    auto consume = [&](const SimBatch &batch) {
        if (batch.trees.empty())
            return;
        desc.upload(batch.trees);
        taxa.upload(batch.taxa);
        first.upload(batch.first);
        rmq.upload(batch.rmq);
        for (size_t begin = 0; begin < pairs; begin += tile) {
            size_t count = std::min(tile, pairs - begin);
            similarity_kernel<<<static_cast<unsigned>((count + block_size - 1) / block_size),
                                block_size>>>(begin, count, n, desc.data(), batch.trees.size(),
                                              taxa.data(), first.data(), rmq.data(), num.data(),
                                              den.data());
            check(cudaGetLastError(), "launch triplet similarity");
            num.download(hnum.data(), count);
            den.download(hden.data(), count);
            for (size_t i = 0; i < count; ++i) {
                output.values[begin + i] += double(hnum[i]);
                denominators[begin + i] += hden[i];
            }
        }
    };
    SimBatch batch;
    for (const auto &tree : trees) {
        size_t k = tree.leaves.size();
        if (k < 3)
            continue;
        size_t length = tree.nodes.size() * 2, levels = 1;
        for (size_t v = length; v > 1; v >>= 1)
            ++levels;
        size_t estimate = sizeof(SimTree) + k * (sizeof(Id) + sizeof(uint32_t)) +
                          multiply_size(length, levels * sizeof(U64));
        if (estimate > limit * 2 / 3)
            throw CudaMemoryError("one similarity tree exceeds available CUDA staging memory");
        if (!batch.trees.empty() && batch.bytes() + estimate > limit * 2 / 3) {
            consume(batch);
            batch = SimBatch();
        }
        append_sim_tree(tree, batch);
    }
    consume(batch);
    for (size_t i = 0; i < pairs; ++i)
        output.values[i] = denominators[i] ? output.values[i] / double(denominators[i]) : 0;
    return true;
}

namespace {
// S2's triplet similarity from flat trees (SimForest, core.hpp). One thread
// takes one leaf whose species a has its row in the current tile and meets
// every other leaf of its tree: the running maximum of the gaps from its own
// leaf is the leaf count of the LCA with the leaf reached, whose species b
// gets k - |LCA| and k - 2 when b > a. All writes of a thread stay in row a,
// so a tile is a range of rows, and the sums are integers added with
// atomicAdd: their order does not matter.
//
// The additions are nearly all of the kernel's time, and what they cost
// depends on where they land. So every thread walks the positions j of its
// tree in the same order, first upwards (acting on j > its leaf), then
// downwards (j < its leaf), and the tile is stored by column: the threads of a
// block, which hold the tile's leaves of one tree, then add at the same moment
// to the same column, a strip of one cell per tile row.
//
// A tile of a very large matrix has few rows and so few threads that the
// device is not filled. A launch then cuts every tree into `parts` segments
// of positions and gives a leaf one thread per segment: the thread starts from
// the largest gap between its leaf and the segment, read from the per-block
// maxima of the forest, and walks only the segment, in the same order as the
// other threads of its tree.
struct SimDeviceTree {
    uint64_t start;  // leaf offset inside the uploaded batch
    uint64_t blocks; // offset of its block maxima inside the uploaded batch
    uint32_t leaves, unused;
};
// Largest of gap[lo .. hi - 1] (0 when empty); wide[b] is the largest of the
// 32 gaps of block b, for the first `full` blocks.
__device__ __forceinline__ uint32_t sim_gap_max(const uint32_t *gap, const uint32_t *wide,
                                                uint32_t full, uint32_t lo, uint32_t hi) {
    uint32_t size = 0;
    while (lo < hi && (lo & 31))
        size = max(size, gap[lo++]);
    while (lo + 32 <= hi && (lo >> 5) < full) {
        size = max(size, wide[lo >> 5]);
        lo += 32;
    }
    while (lo < hi)
        size = max(size, gap[lo++]);
    return size;
}
template <bool PACKED> struct SimAdd {
    U64 *cells, *denominators;
    __device__ __forceinline__ void operator()(uint64_t at, uint32_t numerator,
                                               uint32_t denominator) const {
        if (PACKED)
            atomicAdd(cells + at, U64(denominator) << 32 | numerator);
        else {
            atomicAdd(cells + at, U64(numerator));
            atomicAdd(denominators + at, U64(denominator));
        }
    }
};
// Tile cell of (a, b), b > a: column b - first_row - 1, row a - first_row.
// Thread `at` takes leaf at % count and segment at / count, so that a block
// holds the leaves of one tree for one segment.
template <bool PACKED>
__global__ void sim_accumulate_kernel(const SimOccurrence *occurrences, size_t count,
                                      uint32_t parts, uint32_t first_tree,
                                      const SimDeviceTree *trees, const Id *species,
                                      const uint32_t *gaps, const uint32_t *maxima,
                                      uint32_t first_row, uint32_t rows, U64 *cells,
                                      U64 *denominators) {
    const size_t at = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (at >= count * parts)
        return;
    const SimOccurrence occurrence = occurrences[at % count];
    const uint32_t part = uint32_t(at / count);
    const SimDeviceTree tree = trees[occurrence.tree - first_tree];
    const Id *taxa = species + tree.start;
    const uint32_t *gap = gaps + tree.start;
    const uint32_t k = tree.leaves, leaf = occurrence.leaf;
    const uint32_t from = uint32_t(uint64_t(k) * part / parts),
                   to = uint32_t(uint64_t(k) * (part + 1) / parts);
    if (from >= to)
        return;
    const uint32_t *wide = maxima + tree.blocks;
    const uint32_t full = k / 32;
    const Id a = taxa[leaf];
    const uint64_t row = a - first_row;
    const SimAdd<PACKED> add{cells, denominators};
    if (leaf + 1 < to) { // upwards: the positions of the segment above the leaf
        uint32_t size = leaf < from ? sim_gap_max(gap, wide, full, leaf, from - 1) : 0;
        for (uint32_t j = from; j < to; ++j)
            if (j > leaf) {
                size = max(size, gap[j - 1]);
                const Id b = taxa[j];
                if (b > a)
                    add(uint64_t(b - first_row - 1) * rows + row, k - size, k - 2);
            }
    }
    if (leaf > from) { // downwards: the positions of the segment below the leaf
        uint32_t size = leaf >= to ? sim_gap_max(gap, wide, full, to, leaf) : 0;
        for (uint32_t j = to; j-- > from;)
            if (j < leaf) {
                size = max(size, gap[j]);
                const Id b = taxa[j];
                if (b > a)
                    add(uint64_t(b - first_row - 1) * rows + row, k - size, k - 2);
            }
    }
}
// The integer sums of a tile become its similarities, written row by row in
// the order of the packed upper triangle (one block row per tile row). Both
// sums are below 2^53, so the conversions are exact and the IEEE division
// gives the double the CPU computes.
template <bool PACKED>
__global__ void sim_divide_kernel(const U64 *cells, const U64 *denominators, uint32_t first_row,
                                  uint32_t rows, uint32_t n, uint64_t tile_base, double *out) {
    const uint32_t a = first_row + blockIdx.y;
    const uint64_t column = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
    const uint64_t b = uint64_t(first_row) + 1 + column;
    if (b >= n || b <= a)
        return;
    const uint64_t at = column * rows + blockIdx.y;
    const U64 cell = cells[at];
    const U64 numerator = PACKED ? cell & 0xffffffffULL : cell;
    const U64 denominator = PACKED ? cell >> 32 : denominators[at];
    out[uint64_t(a) * n - uint64_t(a) * (uint64_t(a) + 1) / 2 - tile_base + (b - a - 1)] =
        denominator ? double(numerator) / double(denominator) : 0.0;
}
} // namespace

// Device memory, within similarity_budget (--gpu-sim-vram-cap-mb): the trees
// take 8 bytes per leaf and 16 per tree and stay on the device when they fit
// three quarters of the budget (else batches of a quarter of it are uploaded
// again for every tile); a tile is a range of R rows of the upper triangle,
// stored by column over all columns right of its first row (8 bytes per cell,
// 16 when a sum may pass 32 bits), plus its rows as doubles in packed order
// and 8 bytes per leaf of the tile's species; a tile has at most
// --gpu-dist-tile-size rows. The host holds the forest and the matrix; every
// tile is divided on the device and copied straight into the matrix, so no
// table of sums or denominators of the whole triangle exists anywhere.
bool cuda_sim_matrix(SimForest &forest, const Config &cfg, SimilarityMatrix &output) {
    if (!cuda_available())
        return false;
    const size_t n = forest.taxa;
    if (n > UINT32_MAX)
        throw std::length_error("too many CUDA taxa");
    if (!forest.exact())
        return false; // sums beyond 2^53: the reference path decides the rounding
    const auto started = std::chrono::steady_clock::now();
    auto since = [](std::chrono::steady_clock::time_point from) {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - from).count();
    };
    output = SimilarityMatrix(n);
    SimStats stats;
    stats.cuda = true;
    const size_t count = forest.trees();
    const bool packed = forest.packed() && !sim_hooks.wide;
    stats.packed = packed;
    stats.trees = count;
    stats.leaves = forest.species.size();
    stats.pairs = forest.pairs;
    stats.host_bytes = forest.bytes();
    if (n < 2 || !count) {
        sim_stats = stats;
        return true;
    }
    const size_t limit = sim_hooks.gpu_budget_bytes ? size_t(sim_hooks.gpu_budget_bytes)
                                                    : similarity_budget(cfg);
    const size_t cell = packed ? sizeof(U64) : 2 * sizeof(U64);
    auto tree_bytes = [&](size_t from, size_t to) {
        return size_t(forest.offsets[to] - forest.offsets[from]) * (sizeof(Id) + sizeof(uint32_t)) +
               size_t(forest.block_offsets[to] - forest.block_offsets[from]) * sizeof(uint32_t) +
               (to - from) * sizeof(SimDeviceTree);
    };
    auto row_offset = [n](size_t a) { return a * n - a * (a + 1) / 2; };
    // device bytes of the tile of rows [from, to): the sums by column, the
    // doubles in packed order, the leaves of its species
    auto sum_bytes = [&](size_t from, size_t to) { return (to - from) * (n - 1 - from) * cell; };
    auto tile_cost = [&](size_t from, size_t to) {
        return sum_bytes(from, to) + (row_offset(to) - row_offset(from)) * sizeof(double) +
               size_t(forest.rows[to] - forest.rows[from]) * sizeof(SimOccurrence);
    };
    size_t longest_row = 0;
    for (size_t a = 0; a + 1 < n; ++a)
        longest_row = std::max(longest_row, tile_cost(a, a + 1));
    // Tree batches: everything stays on the device when it leaves a quarter
    // of the budget (and at least one row) to the tiles.
    std::vector<size_t> batch_start{0};
    size_t batch_bytes = tree_bytes(0, count);
    if (batch_bytes <= limit / 4 * 3 && batch_bytes + longest_row <= limit)
        batch_start.push_back(count);
    else {
        if (tree_bytes(0, 1) > limit / 2) // the first tree is the largest
            throw CudaMemoryError("one similarity tree exceeds CUDA staging cap; use CPU or "
                                  "raise --gpu-sim-vram-cap-mb");
        batch_bytes = 0;
        for (size_t from = 0; from < count;) {
            size_t to = from + 1;
            while (to < count && tree_bytes(from, to + 1) <= limit / 4)
                ++to;
            batch_bytes = std::max(batch_bytes, tree_bytes(from, to));
            batch_start.push_back(to);
            from = to;
        }
    }
    // Row tiles in what the trees leave of the budget.
    const size_t room = limit - batch_bytes;
    if (longest_row > room)
        throw CudaMemoryError("one similarity row exceeds the CUDA budget; use CPU or raise "
                              "--gpu-sim-vram-cap-mb");
    // The sums of a tile stay near the device's cache: the atomic additions
    // are most of the kernel's time, and on an RTX 4090 at 20,000 species
    // tiles of 8 / 16 / 32 / 64 / 128 MiB of sums take 1.80 / 1.69 / 1.61 /
    // 2.22 / 6.04 s in all. When the trees are uploaded again for every tile,
    // few large tiles cost less.
    const size_t sum_target = sim_hooks.gpu_tile_bytes ? size_t(sim_hooks.gpu_tile_bytes)
                              : batch_start.size() == 2 ? size_t(32) << 20
                                                        : room;
    const size_t row_cap = cfg.gpu_tile > 0 ? size_t(cfg.gpu_tile) : n;
    std::vector<size_t> tile_start{0};
    size_t largest_cells = 0, largest_sums = 0, largest_occurrences = 0;
    for (size_t from = 0; from + 1 < n;) {
        size_t to = from + 1; // one row always fits (checked above)
        while (to + 1 < n && to - from < row_cap && to - from < 65535 &&
               sum_bytes(from, to + 1) <= sum_target && tile_cost(from, to + 1) <= room)
            ++to;
        largest_cells = std::max(largest_cells, row_offset(to) - row_offset(from));
        largest_sums = std::max(largest_sums, (to - from) * (n - 1 - from));
        largest_occurrences =
            std::max(largest_occurrences, size_t(forest.rows[to] - forest.rows[from]));
        stats.tile_rows = std::max<uint64_t>(stats.tile_rows, to - from);
        tile_start.push_back(to);
        from = to;
    }
    const size_t tiles = tile_start.size() - 1, batches = batch_start.size() - 1;
    stats.tiles = tiles;
    stats.batches = batches;
    // The leaves of a tile's species, tree by tree, so that a thread block
    // reads one tree (or a few) and the trees of a batch are contiguous; and
    // by species inside a tree: the threads of a warp then add to
    // neighbouring rows of the column they have reached, a few cache sectors
    // instead of one per thread.
    const auto prepare_from = std::chrono::steady_clock::now();
    parallel_for(tiles, cfg.threads, [&](size_t tile) {
        std::sort(forest.occurrences.begin() + forest.rows[tile_start[tile]],
                  forest.occurrences.begin() + forest.rows[tile_start[tile + 1]],
                  [&](const SimOccurrence &x, const SimOccurrence &y) {
                      if (x.tree != y.tree)
                          return x.tree < y.tree;
                      return forest.species[forest.offsets[x.tree] + x.leaf] <
                             forest.species[forest.offsets[y.tree] + y.leaf];
                  });
    });
    // Threads a launch should have, and the most segments per tree.
    const size_t fill_threads = size_t(1) << 20, max_parts = 64;
    DeviceArray<Id> species;
    DeviceArray<uint32_t> gaps, maxima;
    DeviceArray<SimDeviceTree> device_trees;
    // The leaf lists of all tiles go to the device at once when they fit
    // beside the trees and the largest tile; the host then holds nothing of
    // the forest while the matrix's pages come in. Otherwise a tile's list is
    // uploaded when its turn comes.
    const size_t all_leaves = forest.occurrences.size();
    const bool leaves_resident =
        batches == 1 &&
        batch_bytes + all_leaves * sizeof(SimOccurrence) + largest_sums * cell +
                largest_cells * sizeof(double) <=
            limit;
    DeviceArray<SimOccurrence> occurrences(leaves_resident ? all_leaves : largest_occurrences);
    DeviceArray<U64> cells(largest_sums), denominators(packed ? 0 : largest_sums);
    DeviceArray<double> doubles(largest_cells);
    std::vector<SimDeviceTree> host_trees;
    double transfer = 0, kernel = 0;
    auto upload_batch = [&](size_t batch) {
        const auto from_time = std::chrono::steady_clock::now();
        const size_t from = batch_start[batch], to = batch_start[batch + 1];
        const uint64_t base = forest.offsets[from], leaves = forest.offsets[to] - base;
        const uint64_t block_base = forest.block_offsets[from];
        host_trees.resize(to - from);
        for (size_t t = from; t < to; ++t)
            host_trees[t - from] = {forest.offsets[t] - base, forest.block_offsets[t] - block_base,
                                    uint32_t(forest.offsets[t + 1] - forest.offsets[t]), 0};
        species.upload(forest.species.data() + base, leaves);
        gaps.upload(forest.gaps.data() + base, leaves);
        maxima.upload(forest.block_gaps.data() + block_base,
                      forest.block_offsets[to] - block_base);
        device_trees.upload(host_trees);
        transfer += since(from_time);
    };
    if (batches == 1) {
        upload_batch(0);
        // The trees stay on the device: their host copy is not read again.
        // The caller builds the forest anew should it need the CPU after a
        // failure here.
        std::vector<Id>().swap(forest.species);
        std::vector<uint32_t>().swap(forest.gaps);
        std::vector<Id>().swap(forest.block_species);
        std::vector<uint32_t>().swap(forest.block_gaps);
        if (leaves_resident) {
            const auto from_time = std::chrono::steady_clock::now();
            occurrences.upload(forest.occurrences.data(), all_leaves);
            transfer += since(from_time);
            std::vector<SimOccurrence>().swap(forest.occurrences);
        }
    }
    stats.prepare_seconds = since(prepare_from);
    stats.device_bytes = batch_bytes + occurrences.bytes() + cells.bytes() +
                         denominators.bytes() + doubles.bytes();
    // The matrix is untouched zero pages. Another thread makes them resident,
    // first pages first, so that the downloads do not take every fault. The
    // pass starts only now: while it runs, a call that changes the address
    // space (an allocation, a device buffer) waits for it.
    bool populated = false;
    double populate_seconds = 0;
    uint64_t huge_bytes = 0;
    auto populate = [&] {
        const auto from = std::chrono::steady_clock::now();
        populated = output.values.populate(cfg.threads);
        populate_seconds = since(from);
#if defined(__linux__)
        if (std::FILE *rollup = std::fopen("/proc/self/smaps_rollup", "r")) {
            char line[256];
            unsigned long long kib = 0;
            while (std::fgets(line, sizeof line, rollup))
                if (std::sscanf(line, "AnonHugePages: %llu kB", &kib) == 1)
                    huge_bytes = uint64_t(kib) << 10;
            std::fclose(rollup);
        }
#endif
    };
    struct Joined {
        std::thread thread;
        ~Joined() {
            if (thread.joinable())
                thread.join();
        }
    } warm;
    warm.thread = std::thread(populate);
    for (size_t tile = 0; tile < tiles; ++tile) {
        const size_t first = tile_start[tile], last = tile_start[tile + 1];
        const size_t base = row_offset(first), tile_cells = row_offset(last) - base;
        if (forest.rows[first] == forest.rows[last] || !tile_cells)
            continue; // no leaf of these species: the cells stay 0
        const SimOccurrence *begin = leaves_resident ? nullptr
                                                     : forest.occurrences.data() + forest.rows[first],
                            *end = leaves_resident ? nullptr
                                                   : forest.occurrences.data() + forest.rows[last];
        const size_t rows = last - first, columns = n - 1 - first;
        auto tile_time = std::chrono::steady_clock::now();
        cells.clear(rows * columns);
        if (!packed)
            denominators.clear(rows * columns);
        transfer += since(tile_time);
        for (size_t batch = 0; batch < batches; ++batch) {
            const uint32_t from = uint32_t(batch_start[batch]), to = uint32_t(batch_start[batch + 1]);
            // the tile's leaves of this batch of trees, on the device
            const SimOccurrence *leaves = occurrences.data();
            size_t active = 0;
            if (leaves_resident) { // one batch: the whole tile
                leaves += forest.rows[first];
                active = forest.rows[last] - forest.rows[first];
            } else {
                auto before = [](const SimOccurrence &o, uint32_t tree) { return o.tree < tree; };
                const SimOccurrence *lo = std::lower_bound(begin, end, from, before),
                                    *hi = std::lower_bound(lo, end, to, before);
                if (lo == hi)
                    continue;
                if (batches > 1)
                    upload_batch(batch);
                tile_time = std::chrono::steady_clock::now();
                active = hi - lo;
                occurrences.upload(lo, active);
                transfer += since(tile_time);
            }
            tile_time = std::chrono::steady_clock::now();
            // enough threads to fill the device, whatever the rows of the tile
            const uint32_t parts = uint32_t(std::min<size_t>(
                max_parts, std::max<size_t>(1, (fill_threads + active - 1) / active)));
            stats.parts = std::max<uint64_t>(stats.parts, parts);
            const unsigned blocks =
                static_cast<unsigned>((active * parts + block_size - 1) / block_size);
            if (packed)
                sim_accumulate_kernel<true><<<blocks, block_size>>>(
                    leaves, active, parts, from, device_trees.data(), species.data(),
                    gaps.data(), maxima.data(), uint32_t(first), uint32_t(rows), cells.data(),
                    nullptr);
            else
                sim_accumulate_kernel<false><<<blocks, block_size>>>(
                    leaves, active, parts, from, device_trees.data(), species.data(),
                    gaps.data(), maxima.data(), uint32_t(first), uint32_t(rows), cells.data(),
                    denominators.data());
            check(cudaGetLastError(), "launch triplet similarity");
            check(cudaDeviceSynchronize(), "triplet similarity");
            kernel += since(tile_time);
            ++stats.launches;
        }
        tile_time = std::chrono::steady_clock::now();
        const dim3 grid(static_cast<unsigned>((columns + block_size - 1) / block_size),
                        static_cast<unsigned>(rows));
        if (packed)
            sim_divide_kernel<true><<<grid, block_size>>>(cells.data(), nullptr, uint32_t(first),
                                                          uint32_t(rows), uint32_t(n), base,
                                                          doubles.data());
        else
            sim_divide_kernel<false><<<grid, block_size>>>(cells.data(), denominators.data(),
                                                           uint32_t(first), uint32_t(rows),
                                                           uint32_t(n), base, doubles.data());
        check(cudaGetLastError(), "launch similarity division");
        check(cudaDeviceSynchronize(), "similarity division");
        kernel += since(tile_time);
        tile_time = std::chrono::steady_clock::now();
        check(cudaMemcpy(output.values.data() + base, doubles.data(), tile_cells * sizeof(double),
                         cudaMemcpyDeviceToHost),
              "download similarity tile");
        transfer += since(tile_time);
    }
    const auto tail = std::chrono::steady_clock::now();
    if (warm.thread.joinable())
        warm.thread.join();
    stats.finish_seconds = since(tail);
    stats.populated = populated;
    stats.populate_seconds = populate_seconds;
    stats.huge_bytes = huge_bytes;
    stats.kernel_seconds = kernel;
    stats.transfer_seconds = transfer;
    stats.seconds = since(started);
    sim_stats = stats;
    return true;
}

namespace {
// I2's focus cache contains one byte per (observed set, selected species), not
// one global species bitset per set. The source index stays in range/CSR form.
__global__ void indexed_select_kernel(IndexedView v, size_t sets, const Id *selected,
                                      uint32_t m, uint8_t *membership) {
    size_t at = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (at < sets * m)
        membership[at] = indexed_first(v, v.sets[at / m], selected[at % m]) != none;
}
__global__ void indexed_focus_kernel(IndexedView v, const Id *children, const GPart *parts,
                                     size_t count, const uint8_t *membership,
                                     const Id *selected, uint32_t m, const Id *queries,
                                     const U64 *query_masks, U64 *output) {
    size_t at = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (at >= count)
        return;
    if (query_masks && !(query_masks[at] & (1ULL << blockIdx.y)))
        return;
    Id x = queries[blockIdx.y];
    output += size_t(blockIdx.y) * 2 * size_t(m) * m;
    GPart p = parts[at];
    for (uint32_t side = 0; side < p.children; ++side) {
        Id xs = children[p.offset + side];
        if (indexed_first(v, v.sets[xs], x) == none)
            continue;
        const uint8_t *inside = membership + size_t(xs) * m;
        for (uint32_t out = 0; out < p.children; ++out) {
            if (out == side)
                continue;
            const uint8_t *outside = membership + size_t(children[p.offset + out]) * m;
            for (uint32_t a = 0; a < m; ++a) {
                if (!outside[a])
                    continue;
                for (uint32_t b = a + 1; b < m; ++b)
                    if (outside[b]) {
                        size_t cell = selected[a] < selected[b] ? size_t(a) * m + b
                                                               : size_t(b) * m + a;
                        atomicAdd(output + cell, U64(p.frequency));
                    }
                for (uint32_t b = 0; b < m; ++b)
                    if (a != b && inside[b])
                        atomicAdd(output + size_t(m) * m + size_t(a) * m + b, U64(p.frequency));
            }
        }
    }
}
// Only queried species have posting rows. Cached postings use at most 16 MiB;
// one batch's union uses at most 8 MiB, leaving growth/metadata room inside a
// 32 MiB host-index quota. No O(n * partitions) index is built.
// A missing row is populated by one shared partition pass for the entire batch.
// If its postings cannot fit, the batch still makes just one partition pass
// while packing relevant stages. Complete cached rows survive backbone rounds.
class FocusPartitionRows {
    static constexpr size_t cache_limit = size_t(16) << 20;
    static constexpr size_t union_limit = size_t(8) << 20;
    static constexpr size_t row_overhead = 128;
    std::unordered_map<Id, std::vector<Id>> rows_;
    size_t bytes_ = 0;

  public:
    size_t scans = 0, hits = 0;
    bool gather(const Observations &obs, const std::vector<Id> &queries,
                std::vector<Id> &parts, std::vector<U64> &masks) {
        parts.clear();
        masks.clear();
        if (obs.partitions.size() >= none)
            return false;
        std::vector<Id> missing;
        for (Id x : queries) {
            if (rows_.count(x))
                ++hits;
            else if (std::find(missing.begin(), missing.end(), x) == missing.end())
                missing.push_back(x);
        }
        if (!missing.empty()) {
            std::vector<std::vector<Id>> pending(missing.size());
            size_t working = add_size(bytes_, multiply_size(missing.size(), row_overhead));
            if (working > cache_limit)
                return false;
            ++scans;
            for (size_t i = 0; i < obs.partitions.size(); ++i) {
                const auto &p = obs.partitions[i];
                for (size_t row = 0; row < missing.size(); ++row) {
                    bool relevant = false;
                    for (uint32_t j = 0; j < p.children && !relevant; ++j)
                        relevant = obs.sets.contains(obs.child_sets[p.offset + j], missing[row]);
                    if (!relevant)
                        continue;
                    auto &values = pending[row];
                    if (values.size() == values.capacity()) {
                        size_t target = std::max(size_t(16), values.capacity() * 2);
                        size_t extra = multiply_size(target - values.capacity(), sizeof(Id));
                        if (extra > cache_limit - working)
                            return false;
                        values.reserve(target);
                        working += extra;
                    }
                    values.push_back(static_cast<Id>(i));
                }
            }
            for (size_t row = 0; row < missing.size(); ++row)
                rows_.emplace(missing[row], std::move(pending[row]));
            bytes_ = working;
        }
        // Sorted postings merge without concatenating duplicate memberships.
        using Entry = std::pair<Id, size_t>;
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> heap;
        std::vector<const std::vector<Id> *> lists;
        std::vector<U64> query_masks;
        for (size_t q = 0; q < queries.size(); ++q) {
            Id x = queries[q];
            const auto *row = &rows_.at(x);
            auto found = std::find(lists.begin(), lists.end(), row);
            if (found == lists.end()) {
                lists.push_back(row);
                query_masks.push_back(U64(1) << q);
            } else
                query_masks[size_t(found - lists.begin())] |= U64(1) << q;
        }
        std::vector<size_t> positions(lists.size(), 0);
        for (size_t row = 0; row < lists.size(); ++row)
            if (!lists[row]->empty())
                heap.emplace((*lists[row])[0], row);
        while (!heap.empty()) {
            const auto entry = heap.top();
            heap.pop();
            if (parts.empty() || parts.back() != entry.first) {
                if (parts.size() == parts.capacity()) {
                    size_t target = std::max(size_t(16), parts.capacity() * 2);
                    if (multiply_size(target, sizeof(Id) + sizeof(U64)) > union_limit) {
                        std::vector<Id>().swap(parts);
                        std::vector<U64>().swap(masks);
                        return false;
                    }
                    parts.reserve(target);
                    masks.reserve(target);
                }
                parts.push_back(entry.first);
                masks.push_back(query_masks[entry.second]);
            } else {
                masks.back() |= query_masks[entry.second];
            }
            size_t row = entry.second;
            if (++positions[row] < lists[row]->size())
                heap.emplace((*lists[row])[positions[row]], row);
        }
        return true;
    }
};
void validate_focus_batch(size_t n, const std::vector<Id> &queries,
                          const std::vector<Id> &selected) {
    if (selected.size() > UINT32_MAX)
        throw std::length_error("too many selected focus species");
    std::vector<Id> sorted = selected;
    std::sort(sorted.begin(), sorted.end());
    if ((!sorted.empty() && sorted.back() >= n) ||
        std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
        throw std::invalid_argument("invalid or repeated selected focus species");
    for (Id x : queries) {
        if (x >= n)
            throw std::out_of_range("focused taxon outside registry");
        if (std::binary_search(sorted.begin(), sorted.end(), x))
            throw std::invalid_argument("focused species is also selected");
    }
}
size_t focus_tile_size(size_t queries, size_t bytes, size_t allowed) {
    if (bytes > allowed / 2)
        throw std::runtime_error("focused support exceeds CUDA cap; reduce backbone size or raise cap");
    // Bound both device output and its temporary download. The API caller also
    // bounds the returned slices; arbitrarily long input is tiled internally.
    size_t quota = std::min(size_t(16) << 20, allowed / 4);
    return std::min(queries, std::min(size_t(64), std::max(size_t(1), quota / bytes)));
}
std::vector<Focus> empty_focus_batch(size_t n, const std::vector<Id> &queries,
                                    const std::vector<Id> &selected) {
    std::vector<Focus> result(queries.size());
    for (auto &f : result) {
        f.n = n;
        f.selected = selected;
    }
    return result;
}
void append_focus_answers(std::vector<Focus> &answers, size_t n,
                           const std::vector<Id> &selected, const std::vector<U64> &host,
                           size_t count, size_t cells) {
    for (size_t i = 0; i < count; ++i) {
        Focus f;
        f.n = n;
        f.selected = selected;
        const auto *begin = host.data() + i * 2 * cells;
        f.pair.assign(begin, begin + cells);
        f.sister.assign(begin + cells, begin + 2 * cells);
        answers.push_back(std::move(f));
    }
}
class IndexedCudaFocus final : public CudaFocus {
    const Observations &observations_;
    size_t n_;
    Config config_;
    DeviceIndexed device_;
    DeviceArray<Id> selected_ids_;
    DeviceArray<Id> queries_;
    DeviceArray<uint8_t> membership_;
    DeviceArray<U64> output_, query_masks_;
    std::vector<Id> selected_cache_, selected_ids_cache_;
    std::vector<U64> host_;
    bool resident_ = false;
    size_t resident_sets_ = 0;
    size_t capacity_ = 0;
    FocusPartitionRows rows_;
    std::mutex mutex_;
    void prepare_selected(const std::vector<Id> &selected, size_t count) {
        size_t total = multiply_size(count, selected.size());
        membership_.reserve(total);
        if (total) {
            size_t blocks = (total + block_size - 1) / block_size;
            if (blocks > UINT32_MAX)
                throw std::length_error("I2 selected-species cache exceeds CUDA launch range");
            indexed_select_kernel<<<static_cast<unsigned>(blocks), block_size>>>(
                device_.view(), count, selected_ids_.data(), selected.size(), membership_.data());
            check(cudaGetLastError(), "prepare I2 selected species membership");
        }
    }
    void launch(size_t count, size_t queries, uint32_t m, bool masks = false) {
        if (!count)
            return;
        size_t blocks = (count + block_size - 1) / block_size;
        if (blocks > UINT32_MAX)
            throw std::length_error("I2 focus exceeds CUDA launch range");
        indexed_focus_kernel<<<dim3(static_cast<unsigned>(blocks), unsigned(queries)),
                               block_size>>>(device_.view(), device_.children.data(),
                                             device_.parts.data(), count, membership_.data(),
                                             selected_ids_.data(), m, queries_.data(),
                                             masks ? query_masks_.data() : nullptr, output_.data());
        check(cudaGetLastError(), "launch batched I2 focused triplet support");
    }

  public:
    IndexedCudaFocus(const Observations &o, size_t n, const Config &cfg)
        : observations_(o), n_(n), config_(cfg) {
        // Packing is bounded even on large forests. Only a small enough entire
        // source forest becomes resident; otherwise each query stages the
        // relevant original partitions, without converting their set tuples.
        capacity_ = placement_budget(cfg);
        size_t limit = capacity_ / 3;
        PackedIndexed p;
        for (size_t i = 0; i < o.partitions.size(); ++i) {
            size_t extra = p.extra_part_bytes(o, i);
            if (p.bytes() + extra > limit)
                return;
            p.append_part(o, i);
        }
        resident_sets_ = p.sets.size();
        device_.upload(p);
        resident_ = true;
    }
    Focus focus(Id x, const std::vector<Id> &selected) override {
        return std::move(focus_batch({x}, selected).front());
    }
    std::vector<Focus> focus_batch(const std::vector<Id> &queries,
                                  const std::vector<Id> &selected) override {
        std::lock_guard<std::mutex> guard(mutex_);
        if (queries.empty())
            return {};
        validate_focus_batch(n_, queries, selected);
        size_t m = selected.size(), cells = multiply_size(m, m);
        if (!m)
            return empty_focus_batch(n_, queries, selected);
        size_t allowed = std::min(capacity_, budget(config_) + output_.bytes() +
                                               membership_.bytes() + selected_ids_.bytes() +
                                               device_.bytes() + queries_.bytes() + query_masks_.bytes());
        size_t one_output = multiply_size(cells, 2 * sizeof(U64));
        size_t tile = focus_tile_size(queries.size(), one_output, allowed);
        size_t output_bytes = multiply_size(tile, one_output);
        size_t selected_bytes = multiply_size(m, sizeof(Id));
        size_t query_bytes = multiply_size(tile, sizeof(Id));
        if (selected_cache_ != selected)
            membership_.release();
        if (selected_ids_cache_ != selected) {
            if (selected_ids_.bytes() != selected_bytes)
                selected_ids_.release();
            selected_ids_.upload(selected);
            selected_ids_cache_ = selected;
        }
        if (queries_.bytes() != query_bytes)
            queries_.release();
        queries_.reserve(tile);
        if (output_.bytes() != output_bytes)
            output_.release();
        bool full = resident_ && add_size(add_size(device_.bytes(), output_bytes),
                             add_size(add_size(selected_bytes, query_bytes),
                                      multiply_size(resident_sets_, m))) <= allowed;
        if (full) {
            if (selected_cache_ != selected) {
                prepare_selected(selected, resident_sets_);
                selected_cache_ = selected;
            }
        } else {
            resident_ = false;
            selected_cache_.clear();
            device_.release();
            membership_.release();
        }
        std::vector<Focus> answers;
        answers.reserve(queries.size());
        for (size_t begin = 0; begin < queries.size(); begin += tile) {
            size_t count = std::min(tile, queries.size() - begin);
            queries_.upload(queries.data() + begin, count);
            output_.clear(multiply_size(count, 2 * cells));
            if (full) {
                launch(observations_.partitions.size(), count, m);
            } else {
            size_t fixed = add_size(output_bytes, add_size(selected_bytes, query_bytes));
            if (fixed >= allowed)
                throw std::runtime_error("I2 focused output exceeds available CUDA cap");
            size_t stage_limit = (allowed - fixed) * 2 / 3;
            PackedIndexed p;
            std::vector<U64> stage_masks;
            auto consume = [&] {
                if (p.parts.empty())
                    return;
                // A later stage can have a different forest/cache balance.
                // Releasing the prior stage avoids retaining maxima of every
                // separate device array beyond the combined memory quota.
                device_.release();
                membership_.release();
                query_masks_.release();
                device_.upload(p);
                prepare_selected(selected, p.sets.size());
                query_masks_.upload(stage_masks);
                launch(p.parts.size(), count, m, true);
                // Kernel reads the uploaded device data; host storage can be
                // discarded before the next upload synchronizes that stream.
                p = PackedIndexed();
                stage_masks.clear();
            };
            std::vector<Id> batch(queries.begin() + begin, queries.begin() + begin + count), parts;
            std::vector<U64> masks;
            bool indexed = rows_.gather(observations_, batch, parts, masks);
            auto append = [&](size_t i, U64 mask) {
                const auto &part = observations_.partitions[i];
                size_t extra = add_size(p.extra_part_bytes(observations_, i),
                                       add_size(multiply_size(part.children, m), sizeof(U64)));
                if (extra > stage_limit)
                    throw std::runtime_error("one I2 focused partition exceeds staging cap");
                if (!p.parts.empty() && add_size(add_size(p.bytes(),
                                       add_size(multiply_size(p.sets.size(), m),
                                                multiply_size(stage_masks.size(), sizeof(U64)))), extra) > stage_limit) {
                    consume();
                    extra = add_size(p.extra_part_bytes(observations_, i),
                                     add_size(multiply_size(part.children, m), sizeof(U64)));
                    if (extra > stage_limit)
                        throw std::runtime_error("one I2 focused partition exceeds staging cap");
                }
                p.append_part(observations_, i);
                stage_masks.push_back(mask);
            };
            if (indexed) {
                for (size_t i = 0; i < parts.size(); ++i)
                    append(parts[i], masks[i]);
            } else {
                for (size_t i = 0; i < observations_.partitions.size(); ++i) {
                    const auto &part = observations_.partitions[i];
                    U64 mask = 0;
                    for (size_t q = 0; q < batch.size(); ++q) {
                        bool relevant = false;
                        for (uint32_t j = 0; j < part.children && !relevant; ++j)
                            relevant = observations_.sets.contains(
                                observations_.child_sets[part.offset + j], batch[q]);
                        if (relevant)
                            mask |= U64(1) << q;
                    }
                    if (mask)
                        append(i, mask);
                }
            }
            consume();
            if (config_.verbosity > 1)
                log(config_, "CUDA I2 focus batch: " + std::to_string(count) +
                             " species, posting scans=" + std::to_string(rows_.scans) +
                             ", cache hits=" + std::to_string(rows_.hits) +
                             (indexed ? ", indexed union" : ", bounded shared scan"));
            }
            host_.resize(multiply_size(count, 2 * cells));
            output_.download(host_.data(), host_.size());
            append_focus_answers(answers, n_, selected, host_, count, cells);
        }
        return answers;
    }
};
class CudaFocusImpl final : public CudaFocus {
    const Observations &observations_;
    size_t n_;
    Config config_;
    bool resident_;
    DeviceObservations device_;
    DeviceArray<Id> selected_ids_, queries_;
    DeviceArray<U64> selected_bits_, output_, query_masks_;
    std::vector<Id> selected_cache_, selected_ids_cache_;
    std::vector<U64> host_;
    size_t capacity_ = 0;
    FocusPartitionRows rows_;
    std::mutex mutex_;
    void prepare_selected(const std::vector<Id> &selected, size_t set_count, uint32_t words) {
        selected_bits_.reserve(multiply_size(set_count, words));
        size_t total = multiply_size(set_count, words);
        if (total) {
            select_sets_kernel<<<static_cast<unsigned>((total + block_size - 1) / block_size),
                                 block_size>>>(device_.sets.data(), device_.bits.data(), set_count,
                                               selected_ids_.data(), selected.size(), words,
                                               selected_bits_.data());
            check(cudaGetLastError(), "prepare selected species bitsets");
        }
    }
    void launch(size_t partitions, size_t queries, uint32_t words, uint32_t m, bool masks = false) {
        if (!partitions)
            return;
        size_t blocks = (partitions + block_size - 1) / block_size;
        if (blocks > UINT32_MAX)
            throw std::length_error("focus exceeds CUDA launch range");
        focus_kernel<<<dim3(static_cast<unsigned>(blocks), unsigned(queries)),
                       block_size>>>(
            device_.sets.data(), device_.bits.data(), device_.children.data(), device_.parts.data(),
            partitions, selected_bits_.data(), selected_ids_.data(), words, m, queries_.data(),
            masks ? query_masks_.data() : nullptr, output_.data());
        check(cudaGetLastError(), "launch batched focused triplet support");
    }

  public:
    CudaFocusImpl(const Observations &o, size_t n, const Config &c)
        : observations_(o), n_(n), config_(c), resident_(false) {
        // Keep space for a selected backbone and focused output when deciding
        // whether the original packed observations can remain on the device.
        capacity_ = placement_budget(c);
        resident_ = resident_bytes(o) < capacity_ / 2;
        if (resident_)
            device_.upload_whole(o);
    }
    Focus focus(Id x, const std::vector<Id> &selected) override {
        return std::move(focus_batch({x}, selected).front());
    }
    std::vector<Focus> focus_batch(const std::vector<Id> &queries,
                                  const std::vector<Id> &selected) override {
        std::lock_guard<std::mutex> guard(mutex_);
        if (queries.empty())
            return {};
        validate_focus_batch(n_, queries, selected);
        size_t m = selected.size();
        size_t cells = multiply_size(m, m);
        if (!m)
            return empty_focus_batch(n_, queries, selected);
        size_t allowed = std::min(capacity_, budget(config_) + output_.bytes() +
                                      selected_bits_.bytes() + selected_ids_.bytes() +
                                      queries_.bytes() + device_.bytes() + query_masks_.bytes());
        size_t one_output = multiply_size(cells, 2 * sizeof(U64));
        size_t tile = focus_tile_size(queries.size(), one_output, allowed);
        size_t output_bytes = multiply_size(tile, one_output);
        size_t selected_bytes = multiply_size(m, sizeof(Id));
        size_t query_bytes = multiply_size(tile, sizeof(Id));
        uint32_t words = (m + 63) / 64;
        if (selected_cache_ != selected)
            selected_bits_.release();
        if (selected_ids_cache_ != selected) {
            if (selected_ids_.bytes() != selected_bytes)
                selected_ids_.release();
            selected_ids_.upload(selected);
            selected_ids_cache_ = selected;
        }
        if (queries_.bytes() != query_bytes)
            queries_.release();
        queries_.reserve(tile);
        if (output_.bytes() != output_bytes)
            output_.release();
        size_t cache = multiply_size(observations_.sets.records.size(), words * sizeof(U64));
        bool full = resident_ && add_size(add_size(device_.bytes(), output_bytes),
                                   add_size(cache, add_size(selected_bytes, query_bytes))) <= allowed;
        if (full) {
            if (selected_cache_ != selected) {
                prepare_selected(selected, observations_.sets.records.size(), words);
                selected_cache_ = selected;
            }
        } else {
            resident_ = false;
            selected_cache_.clear();
            device_.release();
            selected_bits_.release();
        }
        std::vector<Focus> answers;
        answers.reserve(queries.size());
        for (size_t begin = 0; begin < queries.size(); begin += tile) {
            size_t count = std::min(tile, queries.size() - begin);
            queries_.upload(queries.data() + begin, count);
            output_.clear(multiply_size(count, 2 * cells));
            if (full) {
                launch(observations_.partitions.size(), count, words, m);
            } else {
            size_t fixed = add_size(output_bytes, add_size(selected_bytes, query_bytes));
            if (fixed >= allowed)
                throw std::runtime_error("focused output exceeds available CUDA cap");
            size_t stage_limit = (allowed - fixed) * 2 / 3;
            PackedObservations p;
            std::vector<U64> stage_masks;
            std::unordered_map<Id, Id> mapping;
            size_t used = 0;
            auto consume = [&] {
                if (p.parts.empty())
                    return;
                device_.release();
                selected_bits_.release();
                query_masks_.release();
                device_.upload(p);
                prepare_selected(selected, p.sets.size(), words);
                query_masks_.upload(stage_masks);
                launch(p.parts.size(), count, words, m, true);
                p = PackedObservations();
                mapping.clear();
                stage_masks.clear();
                used = 0;
            };
            std::vector<Id> batch(queries.begin() + begin, queries.begin() + begin + count), parts;
            std::vector<U64> masks;
            bool indexed = rows_.gather(observations_, batch, parts, masks);
            auto append = [&](size_t i, U64 mask) {
                const auto &part = observations_.partitions[i];
                // Conservative size accounting also includes the selected-set
                // cache; canonical source sets are packed just once per stage.
                size_t need = add_size(sizeof(GPart) + sizeof(U64), multiply_size(part.children,
                                   sizeof(Id) + sizeof(GSet) + words * sizeof(U64)));
                for (uint32_t j = 0; j < part.children; ++j)
                    need = add_size(need, multiply_size(
                        observations_.sets.records[observations_.child_sets[part.offset + j]].words,
                        sizeof(U64)));
                if (need > stage_limit)
                    throw std::runtime_error("one focused partition exceeds CUDA staging budget");
                if (used && need > stage_limit - used)
                    consume();
                used += need;
                p.parts.push_back({p.children.size(), part.children, part.frequency});
                stage_masks.push_back(mask);
                for (uint32_t j = 0; j < part.children; ++j) {
                    Id id = observations_.child_sets[part.offset + j];
                    auto found = mapping.find(id);
                    if (found == mapping.end()) {
                        if (p.sets.size() >= none)
                            throw std::length_error("too many focused CUDA sets");
                        Id local = static_cast<Id>(p.sets.size());
                        mapping.emplace(id, local);
                        const auto &r = observations_.sets.records[id];
                        p.sets.push_back({p.bits.size(), r.words, r.count});
                        const auto *bits = observations_.sets.data(id);
                        p.bits.insert(p.bits.end(), bits, bits + r.words);
                        p.children.push_back(local);
                    } else
                        p.children.push_back(found->second);
                }
            };
            if (indexed) {
                for (size_t i = 0; i < parts.size(); ++i)
                    append(parts[i], masks[i]);
            } else {
                for (size_t i = 0; i < observations_.partitions.size(); ++i) {
                    const auto &part = observations_.partitions[i];
                    U64 mask = 0;
                    for (size_t q = 0; q < batch.size(); ++q) {
                        bool relevant = false;
                        for (uint32_t j = 0; j < part.children && !relevant; ++j)
                            relevant = observations_.sets.contains(
                                observations_.child_sets[part.offset + j], batch[q]);
                        if (relevant)
                            mask |= U64(1) << q;
                    }
                    if (mask)
                        append(i, mask);
                }
            }
            consume();
            if (config_.verbosity > 1)
                log(config_, "CUDA I1 focus batch: " + std::to_string(count) +
                             " species, posting scans=" + std::to_string(rows_.scans) +
                             ", cache hits=" + std::to_string(rows_.hits) +
                             (indexed ? ", indexed union" : ", bounded shared scan"));
            }
            host_.resize(multiply_size(count, 2 * cells));
            output_.download(host_.data(), host_.size());
            append_focus_answers(answers, n_, selected, host_, count, cells);
        }
        return answers;
    }
};
#include "placement.cuh"
#include "dense_placement.cuh"
} // namespace
std::unique_ptr<CudaPlacement> make_cuda_placement(
    const PlacementIndexView &index, const std::vector<Id> &backbone,
    const std::vector<PlacementBranch> &branches, const Config &cfg) {
    if (!cuda_available())
        return nullptr;
    try {
        // On the measured 200-taxon runs, the ~26-species backbone is so
        // small that constructing coefficients costs more than dense CUDA
        // aggregates. Preserve that fast path without adding another CLI flag.
        if (backbone.size() < 64)
            return std::make_unique<CudaPlacementImpl>(index, backbone, branches, cfg);
        try {
            const auto start = std::chrono::steady_clock::now();
            auto plan = make_sparse_placement_plan(index, backbone, branches);
            log(cfg, "CUDA sparse placement plan construction: " + std::to_string(
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()) + " s");
            if (auto narrow = std::dynamic_pointer_cast<const SparsePlacementData<uint32_t>>(plan))
                return std::make_unique<CudaSparsePlacement<uint32_t>>(std::move(narrow), cfg);
            if (auto wide = std::dynamic_pointer_cast<const SparsePlacementData<uint64_t>>(plan))
                return std::make_unique<CudaSparsePlacement<uint64_t>>(std::move(wide), cfg);
        } catch (const std::length_error &error) {
            log(cfg, std::string("CUDA sparse placement quota; bounded aggregate fallback: ") + error.what());
        }
        return std::make_unique<CudaPlacementImpl>(index, backbone, branches, cfg);
    } catch (const std::exception &e) {
        if (cfg.gpu_strict)
            throw;
        log(cfg, std::string("CUDA aggregate placement unavailable; exact CPU placement: ") + e.what());
        return nullptr;
    }
}
std::unique_ptr<CudaPlacement> make_cuda_dense_placement(
    const DenseForest &forest, const std::vector<Id> &backbone,
    const std::vector<PlacementBranch> &branches, const std::vector<Id> &queries,
    const Config &cfg) {
    if (!cuda_available())
        return nullptr;
    return std::make_unique<CudaDensePlacement>(forest, backbone, branches, queries, cfg);
}
std::unique_ptr<CudaFocus> make_cuda_focus(const Observations &obs, size_t n, const Config &cfg) {
    if (!cuda_available())
        return nullptr;
    maximum_two_score(obs, n);
    if (obs.sets.indexed())
        return std::make_unique<IndexedCudaFocus>(obs, n, cfg);
    return std::make_unique<CudaFocusImpl>(obs, n, cfg);
}

namespace {
struct CrossHash {
    U64 sum;
    Id id;
    uint32_t count;
};
struct CrossResult {
    Id parent, left, right;
};
struct IndexedCrossFingerprint {
    U64 sums[2], xors[2];
    uint32_t count;
};
__global__ void indexed_cross_kernel(IndexedView sets, const IndexedCrossFingerprint *fp,
                                     const CrossHash *hashes, size_t hash_count,
                                     const Id *parents, size_t parent_begin, size_t parent_count,
                                     const Id *sides, size_t side_begin, size_t side_end,
                                     CrossResult *result, size_t capacity, U64 *emitted) {
    size_t pi = blockIdx.x;
    if (pi >= parent_count)
        return;
    Id parent = parents[parent_begin + pi];
    IndexedCrossFingerprint a = fp[parent];
    for (size_t k = side_begin + threadIdx.x; k < side_end; k += blockDim.x) {
        Id left = sides[k];
        IndexedCrossFingerprint b = fp[left];
        if (b.count > a.count / 2)
            break;
        uint32_t residual_count = a.count - b.count;
        U64 target = a.sums[0] - b.sums[0];
        size_t lo = 0, hi = hash_count;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            if (hashes[mid].sum < target)
                lo = mid + 1;
            else
                hi = mid;
        }
        // Hash discovery precedes all occurrence-vector work. Most parent /
        // left pairs have no residual key and never scan an indexed range.
        bool left_checked = false, left_contained = false;
        for (size_t j = lo; j < hash_count && hashes[j].sum == target; ++j) {
            Id right = hashes[j].id;
            IndexedCrossFingerprint r = fp[right];
            if (r.count != residual_count || r.sums[1] != a.sums[1] - b.sums[1] ||
                r.xors[0] != (a.xors[0] ^ b.xors[0]) ||
                r.xors[1] != (a.xors[1] ^ b.xors[1]))
                continue;
            if (!left_checked) {
                left_contained = indexed_intersection(sets, left, sets, parent) == b.count;
                left_checked = true;
            }
            if (!left_contained)
                break;
            if (indexed_intersection(sets, right, sets, parent) != r.count ||
                indexed_intersection(sets, right, sets, left) != 0)
                continue;
            // |left|+|right|=|parent| plus these exact subset/disjoint checks
            // proves right = parent\\left, even under adversarial hash collisions.
            U64 slot = atomicAdd(emitted, 1ULL);
            if (slot < capacity)
                result[slot] = {parent, left, right};
            // At most one emitted result per parent/left pair. The host checks
            // the counter as well as the proven tile bound before reading it.
            break;
        }
    }
}
size_t indexed_cross_static_bytes(const PackedIndexed &p, size_t fingerprints,
                                  size_t parents, size_t sides, size_t hashes) {
    size_t bytes = p.bytes();
    auto add = [&](size_t count, size_t element) {
        size_t extra = multiply_size(count, element);
        if (extra > std::numeric_limits<size_t>::max() - bytes)
            throw std::length_error("CUDA indexed cross-tree static index size overflow");
        bytes += extra;
    };
    add(fingerprints, sizeof(IndexedCrossFingerprint));
    add(parents, sizeof(Id));
    add(sides, sizeof(Id));
    add(hashes, sizeof(CrossHash));
    add(1, sizeof(U64));
    return bytes;
}
std::vector<Split> indexed_cuda_cross_candidates(const CandidateSpace &space, const Config &cfg) {
    std::string reason;
    if (!cuda_available(&reason))
        throw std::runtime_error(reason);
    PackedIndexed packed;
    std::vector<IndexedCrossFingerprint> fingerprints;
    std::vector<Id> canonical, parents, sides;
    std::vector<CrossHash> hashes;
    auto append = [&](Id global) {
        Id local = packed.append_set(space.sets, global);
        if (local == fingerprints.size()) {
            const auto &fp = space.sets.fingerprints.at(global);
            fingerprints.push_back({{fp.sums[0], fp.sums[1]}, {fp.xors[0], fp.xors[1]},
                                    space.sets.count(global)});
            canonical.push_back(global);
        }
        return local;
    };
    for (Id i = 0; i < space.eligible.size(); ++i)
        if (space.eligible[i]) {
            Id local = append(i);
            parents.push_back(local);
            const auto &fp = fingerprints[local];
            if (fp.count) {
                sides.push_back(local);
                hashes.push_back({fp.sums[0], local, fp.count});
            }
        }
    if (sides.empty()) {
        log(cfg, "CUDA I2 indexed cross-tree construction: 0 candidate transitions (no eligible sides)");
        return {};
    }
    parents.push_back(append(space.root));
    std::sort(sides.begin(), sides.end(), [&](Id a, Id b) {
        return fingerprints[a].count != fingerprints[b].count
                   ? fingerprints[a].count < fingerprints[b].count
                   : canonical[a] < canonical[b];
    });
    std::sort(hashes.begin(), hashes.end(), [&](const auto &a, const auto &b) {
        return a.sum != b.sum ? a.sum < b.sum : canonical[a.id] < canonical[b.id];
    });
    size_t available = budget(cfg);
    size_t static_bytes = indexed_cross_static_bytes(packed, fingerprints.size(), parents.size(),
                                                    sides.size(), hashes.size());
    // As with I1 and the Java GPU search, canonical keys stay resident. I2 also
    // retains a shared sparse occurrence index for exact positive-hit checking.
    // The output, unlike the full transition collection, is always bounded.
    if (static_bytes > available * 3 / 4)
        throw std::runtime_error("I2 cross-tree static indexed forest exceeds CUDA memory budget");
    if (cfg.gpu_dp_cap < 1)
        throw std::invalid_argument("I2 cross-tree output capacity must be positive");
    size_t capacity = std::min<size_t>(static_cast<size_t>(cfg.gpu_dp_cap),
                                     (available - static_bytes) / sizeof(CrossResult) / 2);
    if (!capacity)
        throw std::runtime_error("I2 cross-tree CUDA budget cannot hold one output transition");
    const size_t parent_batch = std::min<size_t>(64, capacity);
    const size_t side_batch = std::max<size_t>(1, std::min<size_t>(8192, capacity / parent_batch));
    const size_t tile_capacity = multiply_size(parent_batch, side_batch);
    if (tile_capacity > capacity)
        throw std::logic_error("I2 cross-tree output tile exceeds its declared capacity");
    DeviceIndexed device;
    DeviceArray<IndexedCrossFingerprint> df;
    DeviceArray<CrossHash> dh;
    DeviceArray<Id> dp, ds;
    DeviceArray<CrossResult> output;
    DeviceArray<U64> counter;
    device.upload(packed);
    df.upload(fingerprints);
    dh.upload(hashes);
    dp.upload(parents);
    ds.upload(sides);
    output.reserve(tile_capacity);
    counter.reserve(1);
    // The host packing forest is not kept alongside the final transition list.
    packed = PackedIndexed();
    std::vector<CrossResult> host(tile_capacity);
    std::vector<Split> result;
    auto started = std::chrono::steady_clock::now();
    double last = 0;
    int progress_steps = 0;
    for (size_t pb = 0; pb < parents.size(); pb += parent_batch) {
        size_t pc = std::min(parent_batch, parents.size() - pb);
        for (size_t sb = 0; sb < sides.size(); sb += side_batch) {
            size_t se = sb + std::min(side_batch, sides.size() - sb);
            counter.clear(1);
            indexed_cross_kernel<<<static_cast<unsigned>(pc), block_size>>>(
                device.view(), df.data(), dh.data(), hashes.size(), dp.data(), pb, pc, ds.data(),
                sb, se, output.data(), tile_capacity, counter.data());
            check(cudaGetLastError(), "launch I2 indexed cross-tree candidates");
            U64 found = 0;
            counter.download(&found, 1);
            size_t pair_bound = multiply_size(pc, se - sb);
            if (found > pair_bound || found > host.size())
                throw std::runtime_error("I2 cross-tree append exceeded proven output tile bound");
            output.download(host.data(), static_cast<size_t>(found));
            if (found > result.max_size() - result.size())
                throw std::length_error("I2 cross-tree host transition collection overflow");
            for (size_t j = 0; j < found; ++j)
                result.push_back({canonical.at(host[j].parent), canonical.at(host[j].left),
                                  canonical.at(host[j].right)});
        }
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        if (cfg.gpu_dp_progress > 0 && elapsed - last >= cfg.gpu_dp_progress &&
            progress_steps < cfg.gpu_dp_steps) {
            log(cfg, "CUDA I2 indexed cross-tree parents: " +
                         std::to_string(std::min(parents.size(), pb + pc)) + "/" +
                         std::to_string(parents.size()));
            last = elapsed;
            ++progress_steps;
        }
    }
    std::sort(result.begin(), result.end(), [&](const Split &a, const Split &b) {
        if (a.parent != b.parent) {
            if (a.parent == space.root)
                return false;
            if (b.parent == space.root)
                return true;
            return a.parent < b.parent;
        }
        if (space.sets.count(a.left) != space.sets.count(b.left))
            return space.sets.count(a.left) < space.sets.count(b.left);
        return a.left < b.left;
    });
    log(cfg, "CUDA I2 indexed cross-tree construction: " + std::to_string(result.size()) +
                 " candidate transitions");
    return result;
}
__global__ void cross_kernel(const GSet *sets, const U64 *words, const CrossHash *hashes,
                             size_t hash_count, const Id *parents, size_t parent_begin,
                             size_t parent_count, const Id *sides, const uint32_t *counts,
                             const U64 *sums, size_t side_begin, size_t side_end,
                             CrossResult *result, U64 *emitted) {
    size_t pi = blockIdx.x;
    if (pi >= parent_count)
        return;
    Id parent = parents[parent_begin + pi];
    GSet a = sets[parent];
    for (size_t k = side_begin + threadIdx.x; k < side_end; k += blockDim.x) {
        Id left = sides[k];
        if (counts[left] > counts[parent] / 2)
            break;
        GSet b = sets[left];
        bool contained = true;
        for (uint32_t w = 0; w < b.words; ++w)
            if (words[b.offset + w] & ~(w < a.words ? words[a.offset + w] : 0ULL)) {
                contained = false;
                break;
            }
        if (!contained)
            continue;
        U64 target = sums[parent] - sums[left];
        size_t lo = 0, hi = hash_count;
        while (lo < hi) {
            size_t mid = (lo + hi) / 2;
            if (hashes[mid].sum < target)
                lo = mid + 1;
            else
                hi = mid;
        }
        for (size_t j = lo; j < hash_count && hashes[j].sum == target; ++j) {
            Id right = hashes[j].id;
            if (hashes[j].count != counts[parent] - counts[left])
                continue;
            GSet c = sets[right];
            bool exact = true;
            uint32_t end = max(a.words, c.words);
            for (uint32_t w = 0; w < end; ++w) {
                U64 residual = (w < a.words ? words[a.offset + w] : 0ULL) &
                               ~(w < b.words ? words[b.offset + w] : 0ULL);
                if (residual != (w < c.words ? words[c.offset + w] : 0ULL)) {
                    exact = false;
                    break;
                }
            }
            if (exact) {
                U64 slot = atomicAdd(emitted, 1ULL);
                result[slot] = {parent, left, right};
                break;
            }
        }
    }
}
U64 cross_mix(U64 x) {
    x ^= x >> 30;
    x *= 0xBF58476D1CE4E5B9ULL;
    x ^= x >> 27;
    x *= 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
} // namespace
std::vector<Split> cuda_cross_candidates(const CandidateSpace &space, const Config &cfg) {
    if (space.sets.indexed())
        return indexed_cuda_cross_candidates(space, cfg);
    std::string reason;
    if (!cuda_available(&reason))
        throw std::runtime_error(reason);
    std::vector<GSet> sets;
    std::vector<U64> words(space.sets.arena.begin(), space.sets.arena.end());
    std::vector<uint32_t> counts;
    std::vector<U64> sums;
    std::vector<Id> parents, sides;
    std::vector<CrossHash> hashes;
    const U64 seed = cross_mix(0xDEADBEEFCAFEULL);
    for (Id i = 0; i < space.sets.records.size(); ++i) {
        const auto &r = space.sets.records[i];
        sets.push_back({r.offset, r.words});
        counts.push_back(r.count);
        U64 sum = 0;
        for (Id tax : members(space.sets.bits(i))) {
            U64 value = cross_mix(tax + seed);
            sum += value ? value : 1;
        }
        sums.push_back(sum);
        if (i < space.eligible.size() && space.eligible[i]) {
            parents.push_back(i);
            sides.push_back(i);
            hashes.push_back({sum, i, r.count});
        }
    }
    if (sides.empty())
        return {};
    parents.push_back(space.root);
    std::sort(sides.begin(), sides.end(),
              [&](Id a, Id b) { return counts[a] != counts[b] ? counts[a] < counts[b] : a < b; });
    std::sort(hashes.begin(), hashes.end(),
              [](auto &a, auto &b) { return a.sum != b.sum ? a.sum < b.sum : a.id < b.id; });
    size_t static_bytes = sets.size() * sizeof(GSet) + words.size() * sizeof(U64) +
                          counts.size() * sizeof(uint32_t) + sums.size() * sizeof(U64) +
                          parents.size() * sizeof(Id) + sides.size() * sizeof(Id) +
                          hashes.size() * sizeof(CrossHash);
    size_t available = budget(cfg);
    if (static_bytes > available * 3 / 4)
        throw std::runtime_error("cross-tree static species index exceeds CUDA memory budget");
    DeviceArray<GSet> ds;
    DeviceArray<U64> dw, dh_sums, counter;
    DeviceArray<uint32_t> dc;
    DeviceArray<Id> dp, db;
    DeviceArray<CrossHash> dh;
    ds.upload(sets);
    dw.upload(words);
    dc.upload(counts);
    dh_sums.upload(sums);
    dp.upload(parents);
    db.upload(sides);
    dh.upload(hashes);
    size_t capacity = std::max<size_t>(
        1, std::min<size_t>(cfg.gpu_dp_cap, (available - static_bytes) / sizeof(CrossResult) / 2));
    const size_t parent_batch = std::min<size_t>(64, capacity);
    const size_t side_batch = std::max<size_t>(1, std::min<size_t>(8192, capacity / parent_batch));
    DeviceArray<CrossResult> output(parent_batch * side_batch);
    counter.reserve(1);
    std::vector<CrossResult> host(parent_batch * side_batch);
    std::vector<Split> result;
    auto started = std::chrono::steady_clock::now();
    double last = 0;
    int progress_steps = 0;
    for (size_t pb = 0; pb < parents.size(); pb += parent_batch) {
        size_t pc = std::min(parent_batch, parents.size() - pb);
        for (size_t sb = 0; sb < sides.size(); sb += side_batch) {
            size_t se = std::min(sides.size(), sb + side_batch);
            counter.clear(1);
            cross_kernel<<<static_cast<unsigned>(pc), block_size>>>(
                ds.data(), dw.data(), dh.data(), hashes.size(), dp.data(), pb, pc, db.data(),
                dc.data(), dh_sums.data(), sb, se, output.data(), counter.data());
            check(cudaGetLastError(), "launch cross-tree candidates");
            U64 found = 0;
            counter.download(&found, 1);
            if (found > host.size())
                throw std::runtime_error("cross-tree append exceeded proven tile bound");
            output.download(host.data(), found);
            for (size_t j = 0; j < found; ++j)
                result.push_back({host[j].parent, host[j].left, host[j].right});
        }
        double elapsed =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        if (cfg.gpu_dp_progress > 0 && elapsed - last >= cfg.gpu_dp_progress &&
            progress_steps < cfg.gpu_dp_steps) {
            log(cfg,
                "CUDA cross-tree parents: " + std::to_string(std::min(parents.size(), pb + pc)) +
                    "/" + std::to_string(parents.size()));
            last = elapsed;
            ++progress_steps;
        }
    }
    std::sort(result.begin(), result.end(), [&](const Split &a, const Split &b) {
        if (a.parent != b.parent) {
            if (a.parent == space.root)
                return false;
            if (b.parent == space.root)
                return true;
            return a.parent < b.parent;
        }
        if (counts[a.left] != counts[b.left])
            return counts[a.left] < counts[b.left];
        return a.left < b.left;
    });
    log(cfg, "CUDA cross-tree construction: " + std::to_string(result.size()) +
                 " candidate transitions");
    return result;
}
} // namespace stelar
