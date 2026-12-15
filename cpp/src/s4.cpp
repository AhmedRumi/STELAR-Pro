#include "stelar/core.hpp"
#include "stelar/compact.hpp"
#if defined(__GLIBC__)
#include <malloc.h>
#endif

#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <numeric>
#include <sstream>
#if defined(__linux__)
#include <sys/mman.h>
#endif

namespace stelar {
namespace {

size_t packed(size_t n, size_t a, size_t b) {
    if (a > b)
        std::swap(a, b);
    return a * n - a * (a + 1) / 2 + b - a - 1;
}
// First cell of row a of the packed upper triangle.
inline size_t row_offset(size_t n, size_t a) {
    return a * n - a * (a + 1) / 2;
}
// Cell (a, b), a != b, of the packed upper triangle.
inline size_t cell_index(size_t n, size_t a, size_t b) {
    return a < b ? row_offset(n, a) + (b - a - 1) : row_offset(n, b) + (a - b - 1);
}

// Temporary integer sets use flat open-addressed tables instead of one heap
// allocation per species. Small bags need only their contiguous member list.
struct TaxaBag {
    std::vector<Id> ids, slots;
    static size_t hash(Id x) {
        uint32_t h = x * 0x9e3779b9U;
        h ^= h >> 16;
        return h;
    }
    void rehash(size_t size) {
        std::vector<Id> replacement(size, none);
        for (Id x : ids) {
            size_t p = hash(x) & (size - 1);
            while (replacement[p] != none)
                p = (p + 1) & (size - 1);
            replacement[p] = x;
        }
        slots.swap(replacement);
    }
    void insert(Id x) {
        if (slots.empty()) {
            if (std::find(ids.begin(), ids.end(), x) != ids.end())
                return;
            ids.push_back(x);
            if (ids.size() == 9)
                rehash(32);
            return;
        }
        if ((ids.size() + 1) * 3 >= slots.size() * 2)
            rehash(slots.size() * 2);
        size_t p = hash(x) & (slots.size() - 1);
        while (slots[p] != none && slots[p] != x)
            p = (p + 1) & (slots.size() - 1);
        if (slots[p] == none) {
            slots[p] = x;
            ids.push_back(x);
        }
    }
};

// Sparse species sets exist only on the active postorder frontier.
// The persistent scope is one trimmed missing-species mask per component.
DiscoResult decompose_family(const Tree &gene, size_t n, Scope scope) {
    if (!gene.binary())
        throw std::invalid_argument("DISCO requires binary rooted/tagged gene trees");
    const auto order = gene.postorder();
    std::vector<TaxaBag> frontier(gene.nodes.size());
    std::vector<Id> detached(gene.nodes.size(), none), roots;
    std::vector<Bits> scopes;
    roots.reserve(order.size() / 2);
    scopes.reserve(order.size() / 2);
    for (Id u : order) {
        const auto &node = gene.nodes[u];
        if (node.child == none) {
            frontier[u].insert(node.taxon);
            continue;
        }
        const auto children = gene.children(u);
        const Id a = children[0], b = children[1];
        auto &left = frontier[a];
        auto &right = frontier[b];
        if (node.event == DUPLICATION) {
            // DISCO cuts the right child when distinct-species counts tie.
            const bool cut_left = left.ids.size() < right.ids.size();
            detached[u] = cut_left ? a : b;
            roots.push_back(detached[u]);
            if (scope != Scope::GLOBAL) {
                Bits saved;
                const auto &source = cut_left ? left : right;
                for (Id x : source.ids) {
                    if (saved.size() <= x / 64)
                        saved.resize(x / 64 + 1);
                    saved[x / 64] |= uint64_t(1) << (x % 64);
                }
                if (scope == Scope::DUPLICATION) {
                    for (Id x : (cut_left ? right : left).ids) {
                        if (saved.size() <= x / 64)
                            saved.resize(x / 64 + 1);
                        saved[x / 64] |= uint64_t(1) << (x % 64);
                    }
                }
                scopes.push_back(std::move(saved));
            }
        }
        if (left.ids.size() < right.ids.size())
            std::swap(left, right);
        for (Id x : right.ids)
            left.insert(x);
        frontier[u] = std::move(left);
        right = TaxaBag{};
    }
    roots.push_back(gene.root);
    if (scope != Scope::GLOBAL) {
        Bits top;
        for (Id x : frontier[gene.root].ids) {
            if (top.size() <= x / 64)
                top.resize(x / 64 + 1);
            top[x / 64] |= uint64_t(1) << (x % 64);
        }
        scopes.push_back(std::move(top));
    }
    std::vector<TaxaBag>().swap(frontier);
    DiscoResult out;
    out.cuts = roots.size() - 1;
    std::vector<Id> translated(gene.nodes.size(), none);
    for (size_t ri = 0; ri < roots.size(); ++ri) {
        Tree component;
        // Iterative reconstruction also suppresses unary cut vertices; the
        // original family and its event tags remain untouched for scoring.
        std::vector<std::pair<Id, bool>> todo{{roots[ri], false}};
        while (!todo.empty()) {
            const auto entry = todo.back();
            todo.pop_back();
            const Id u = entry.first;
            if (gene.nodes[u].child == none) {
                translated[u] = component.add_leaf(gene.nodes[u].taxon);
                continue;
            }
            if (!entry.second) {
                todo.emplace_back(u, true);
                const auto ch = gene.children(u);
                for (auto it = ch.rbegin(); it != ch.rend(); ++it)
                    if (*it != detached[u])
                        todo.emplace_back(*it, false);
            } else {
                std::vector<Id> kept;
                for (Id c : gene.children(u))
                    if (c != detached[u])
                        kept.push_back(translated[c]);
                translated[u] =
                    kept.size() == 1 ? kept[0] : component.add_internal(kept, gene.nodes[u].event);
            }
        }
        component.root = translated[roots[ri]];
        component.nodes[component.root].parent = none;
        component.index();
        if (component.leaves.size() < 4) {
            ++out.discarded;
            continue;
        }
        auto present = component.taxa();
        if (cardinality(present) != component.leaves.size())
            throw std::runtime_error("DISCO component still contains duplicate species");
        component.scoped = scope != Scope::GLOBAL;
        if (component.scoped)
            component.missing = set_difference(scopes[ri], present);
        out.trees.push_back(std::move(component));
    }
    (void)n;
    return out;
}

struct Occurrence {
    uint32_t tree;
    Id node;
};

} // namespace

double Matrix::get(size_t a, size_t b) const {
    if (a >= n || b >= n)
        throw std::out_of_range("similarity species index");
    return a == b ? 1.0 : values[packed(n, a, b)];
}
void Matrix::set(size_t a, size_t b, double value) {
    if (a >= n || b >= n)
        throw std::out_of_range("similarity species index");
    if (a != b)
        values[packed(n, a, b)] = value;
}

DiscoResult decompose(const std::vector<Tree> &genes, size_t n, Scope scope, const Config &cfg) {
    DiscoResult result;
    // Bound live copies/frontier sets while retaining deterministic family and
    // within-family component order regardless of worker scheduling.
    const size_t batch_size = std::max<size_t>(1, std::min<size_t>(32, std::max(1, cfg.threads)));
    for (size_t from = 0; from < genes.size(); from += batch_size) {
        const size_t count = std::min(batch_size, genes.size() - from);
        std::vector<DiscoResult> families(count);
        parallel_for(count, cfg.threads,
                     [&](size_t i) { families[i] = decompose_family(genes[from + i], n, scope); });
        for (auto &family : families) {
            result.cuts += family.cuts;
            result.discarded += family.discarded;
            for (auto &t : family.trees)
                result.trees.push_back(std::move(t));
        }
    }
    log(cfg, "DISCO: " + std::to_string(genes.size()) + " families -> " +
                 std::to_string(result.trees.size()) + " retained components; " +
                 std::to_string(result.cuts) + " duplication cuts; " +
                 std::to_string(result.discarded) + " components below four leaves discarded");
    return result;
}

Matrix triplet_matrix(const std::vector<Tree> &trees, size_t n, const Config &cfg, bool allow_gpu) {
    Matrix result(n);
    if (allow_gpu && cfg.compute != Config::CPU) {
        std::string reason;
        if (cuda_available(&reason)) {
            try {
                if (cuda_triplet_matrix(trees, n, cfg, result))
                    return result;
            } catch (const CudaMemoryError &) {
                // An exhausted GPU is not a request to silently score on CPU.
                throw;
            } catch (const std::exception &error) {
                if (cfg.gpu_strict)
                    throw;
                log(cfg, std::string("CUDA triplet similarity failed; using CPU: ") + error.what());
                // A failed device call may have partially filled the output.
                std::fill(result.values.begin(), result.values.end(), 0.0);
            }
            if (cfg.gpu_strict)
                throw std::runtime_error("CUDA triplet similarity failed in strict GPU mode");
            log(cfg, "CUDA triplet similarity unavailable for this input; using CPU");
        } else if (cfg.gpu_strict)
            throw std::runtime_error("CUDA triplet similarity unavailable: " + reason);
    }
    std::vector<uint64_t> denominator(result.values.size(), 0);
    // Each species owns its upper-triangle row. Occurrences are sparse CSR;
    // no component allocates an n-species position map or an Euler/RMQ table.
    // For a leaf a, siblings along the a-to-root path partition all other
    // leaves b. Their common parent is exactly LCA(a,b), giving k-|LCA|.
    constexpr size_t occurrence_cap = 1 << 20;
    for (size_t from = 0; from < trees.size();) {
        size_t to = from, total = 0;
        while (to < trees.size() &&
               (to == from || total + trees[to].leaves.size() <= occurrence_cap)) {
            total += trees[to].leaves.size();
            ++to;
        }
        std::vector<size_t> offsets(n + 1, 0);
        for (size_t ti = from; ti < to; ++ti)
            for (Id u : trees[ti].postorder())
                if (trees[ti].nodes[u].child == none)
                    ++offsets[trees[ti].nodes[u].taxon + 1];
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        auto cursor = offsets;
        std::vector<Occurrence> occurrences(total);
        for (size_t ti = from; ti < to; ++ti)
            for (Id u : trees[ti].postorder()) {
                const auto &node = trees[ti].nodes[u];
                if (node.child == none)
                    occurrences[cursor[node.taxon]++] = {uint32_t(ti - from), u};
            }
        parallel_for(n, cfg.threads, [&](size_t a) {
            for (size_t oi = offsets[a]; oi < offsets[a + 1]; ++oi) {
                const auto &occurrence = occurrences[oi];
                const auto &tree = trees[from + occurrence.tree];
                const size_t k = tree.leaves.size();
                if (k < 3)
                    continue;
                Id child = occurrence.node;
                for (Id parent = tree.nodes[child].parent; parent != none;
                     child = parent, parent = tree.nodes[parent].parent) {
                    const auto &p = tree.nodes[parent];
                    const double contribution = double(k - (p.hi - p.lo));
                    for (Id sibling = p.child; sibling != none; sibling = tree.nodes[sibling].next)
                        if (sibling != child) {
                            for (uint32_t pos = tree.nodes[sibling].lo;
                                 pos < tree.nodes[sibling].hi; ++pos) {
                                const Id b = tree.leaves[pos];
                                if (b <= a)
                                    continue;
                                const size_t index = packed(n, a, b);
                                result.values[index] += contribution;
                                denominator[index] += k - 2;
                            }
                        }
                }
            }
        });
        from = to;
    }
    parallel_for(result.values.size(), cfg.threads, [&](size_t i) {
        result.values[i] = denominator[i] ? result.values[i] / double(denominator[i]) : 0.0;
    });
    return result;
}

std::vector<Id> sorted_rows(const Matrix &matrix, const Config &cfg) {
    if (matrix.n && matrix.n > std::numeric_limits<size_t>::max() / matrix.n)
        throw std::length_error("completion anchor table dimensions overflow");
    std::vector<Id> rows(matrix.n * matrix.n);
    parallel_for(matrix.n, cfg.threads, [&](size_t x) {
        auto first = rows.begin() + x * matrix.n;
        std::iota(first, first + matrix.n, Id(0));
        // Java explicitly sorts distance, rather than similarity: subtraction
        // can round distinct near-zero similarities to the same distance.
        std::sort(first, first + matrix.n, [&](Id a, Id b) {
            const double da = 1.0 - matrix.get(x, a), db = 1.0 - matrix.get(x, b);
            return da < db || (da == db && a > b);
        });
    });
    return rows;
}

void complete_tree(Tree &tree, const std::vector<Id> &rows, size_t n, bool scoped) {
    const Bits missing = scoped ? tree.missing : set_difference(full_set(n), tree.taxa());
    if (cardinality(missing) == 0)
        return;
    if (rows.size() != n * n)
        throw std::invalid_argument("completion requires nearest-neighbor rows");
    std::vector<Id> leaf_node(n, none);
    for (Id u : tree.postorder())
        if (tree.nodes[u].child == none)
            leaf_node[tree.nodes[u].taxon] = u;
    tree.nodes.reserve(tree.nodes.size() + 2 * cardinality(missing));
    for (Id x : members(missing)) {
        if (x >= n || leaf_node[x] != none)
            throw std::runtime_error("invalid missing species in DISCO scope");
        Id anchor = none;
        for (size_t rank = 0; rank < n; ++rank) {
            const Id a = rows[size_t(x) * n + rank];
            if (leaf_node[a] != none) {
                anchor = leaf_node[a];
                break;
            }
        }
        if (anchor == none)
            throw std::runtime_error("empty completion component has no anchor");
        const Id old_parent = tree.nodes[anchor].parent, old_next = tree.nodes[anchor].next;
        const Id fresh = tree.add_leaf(x);
        // A completion join is a proposal, not a biological event observation.
        // S2 and S3 both admit it explicitly when extracting proposal splits.
        const Id join = tree.add_internal({anchor, fresh}, LEAF);
        tree.nodes[join].parent = old_parent;
        tree.nodes[join].next = old_next;
        if (old_parent == none)
            tree.root = join;
        else {
            Id &first = tree.nodes[old_parent].child;
            if (first == anchor)
                first = join;
            else {
                Id prev = first;
                while (prev != none && tree.nodes[prev].next != anchor)
                    prev = tree.nodes[prev].next;
                if (prev == none)
                    throw std::runtime_error("broken DISCO parent link during completion");
                tree.nodes[prev].next = join;
            }
        }
        leaf_node[x] = fresh;
    }
    tree.missing.clear();
    tree.index();
}

Tree upgma(Matrix matrix, const Config &cfg) {
    const size_t n = matrix.n;
    Tree tree;
    if (!n)
        return tree;
    tree.nodes.reserve(2 * n - 1);
    std::vector<Id> active(n), position(n), roots(n), best_neighbor(n, none);
    std::vector<double> best(n, -std::numeric_limits<double>::infinity());
    std::vector<uint32_t> weight(n, 1);
    std::iota(active.begin(), active.end(), Id(0));
    position = active;
    for (Id a = 0; a < n; ++a)
        roots[a] = tree.add_leaf(a);
    auto recompute = [&](Id a) {
        double value = -std::numeric_limits<double>::infinity();
        Id neighbor = none;
        for (Id b : active)
            if (b != a && matrix.get(a, b) > value) {
                value = matrix.get(a, b);
                neighbor = b;
            }
        best[a] = value;
        best_neighbor[a] = neighbor;
    };
    parallel_for(n, n >= 256 ? cfg.threads : 1, [&](size_t a) { recompute(Id(a)); });
    while (active.size() > 1) {
        Id a = none;
        double value = -std::numeric_limits<double>::infinity();
        // Strict comparison, active-array order, and cached-neighbor repairs
        // are deliberate: recomputing all pairs changes Java's equal ties.
        for (Id candidate : active)
            if (best[candidate] > value) {
                value = best[candidate];
                a = candidate;
            }
        if (a == none || best_neighbor[a] == none)
            throw std::runtime_error("UPGMA has no finite pair");
        const Id b = best_neighbor[a];
        roots[a] = tree.add_internal({roots[a], roots[b]});
        const double wa = weight[a], wb = weight[b];
        weight[a] += weight[b];
        const size_t erase_at = position[b];
        const Id last = active.back();
        active[erase_at] = last;
        position[last] = Id(erase_at);
        active.pop_back();
        std::vector<uint8_t> stale(active.size(), 0);
        // These updates are only a handful of operations per active row;
        // avoid launching a worker team for a small UPGMA merge.
        parallel_for(active.size(), active.size() >= 8192 ? cfg.threads : 1, [&](size_t i) {
            const Id k = active[i];
            if (k == a)
                return;
            const double updated = (matrix.get(a, k) * wa + matrix.get(b, k) * wb) / (wa + wb);
            matrix.set(a, k, updated);
            if (best_neighbor[k] == b)
                stale[i] = 1;
            else if (updated > best[k]) {
                best_neighbor[k] = a;
                best[k] = updated;
            } else if (best_neighbor[k] == a && updated < best[k])
                stale[i] = 1;
        });
        const size_t stale_count = std::count(stale.begin(), stale.end(), uint8_t(1));
        parallel_for(active.size(), stale_count * active.size() >= 131072 ? cfg.threads : 1,
                     [&](size_t i) {
                         if (stale[i])
                             recompute(active[i]);
                     });
        recompute(a);
    }
    tree.root = roots[active[0]];
    tree.nodes[tree.root].parent = none;
    tree.index();
    return tree;
}

ZeroedDoubles::ZeroedDoubles(size_t count) : count_(count) {
    if (!count)
        return;
    if (count > SIZE_MAX / sizeof(double))
        throw std::bad_alloc();
    const size_t bytes = count * sizeof(double);
#if defined(__linux__)
    if (bytes >= (size_t(64) << 20)) {
        // Fresh anonymous pages read as zero. The mapping starts and ends on
        // a huge-page boundary, so that all of it can be huge pages.
        const size_t huge = size_t(1) << 21;
        const size_t length = (bytes + huge - 1) & ~(huge - 1);
        void *raw = mmap(nullptr, length + huge, PROT_READ | PROT_WRITE,
                         MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (raw == MAP_FAILED)
            throw std::bad_alloc();
        const uintptr_t start = reinterpret_cast<uintptr_t>(raw);
        const uintptr_t first = (start + huge - 1) & ~uintptr_t(huge - 1);
        if (first > start)
            munmap(raw, first - start);
        if (first + length < start + length + huge)
            munmap(reinterpret_cast<void *>(first + length), start + huge - first);
        cells_ = reinterpret_cast<double *>(first);
        mapped_ = length;
#if defined(MADV_HUGEPAGE)
        // Advisory: without huge pages the table is the same, only slower to
        // read by columns.
        (void)madvise(cells_, mapped_, MADV_HUGEPAGE);
#endif
        return;
    }
#endif
    cells_ = static_cast<double *>(std::calloc(count, sizeof(double)));
    if (!cells_)
        throw std::bad_alloc();
}
ZeroedDoubles::ZeroedDoubles(const ZeroedDoubles &other) : ZeroedDoubles(other.count_) {
    if (count_)
        std::memcpy(cells_, other.cells_, count_ * sizeof(double));
}
ZeroedDoubles::~ZeroedDoubles() {
#if defined(__linux__)
    if (mapped_) {
        munmap(cells_, mapped_);
        return;
    }
#endif
    std::free(cells_);
}
bool ZeroedDoubles::populate(int threads) {
#if defined(__linux__)
#ifndef MADV_POPULATE_WRITE
#define MADV_POPULATE_WRITE 23 // Linux 5.14
#endif
    if (!mapped_)
        return false;
    const size_t piece = size_t(32) << 20, pieces = (mapped_ + piece - 1) / piece;
    std::atomic<size_t> next{0};
    std::atomic<bool> refused{false};
    char *base = reinterpret_cast<char *>(cells_);
    auto work = [&] {
        for (size_t i; !refused.load() && (i = next.fetch_add(1)) < pieces;)
            if (madvise(base + i * piece, std::min(piece, mapped_ - i * piece),
                        MADV_POPULATE_WRITE) != 0)
                refused.store(true); // an older kernel: the writer takes the faults
    };
    std::vector<std::thread> workers;
    const size_t count = std::min<size_t>(std::max(1, threads), pieces);
    for (size_t w = 1; w < count; ++w)
        workers.emplace_back(work);
    work();
    for (std::thread &worker : workers)
        worker.join();
    return !refused.load();
#else
    (void)threads;
    return false;
#endif
}
SimilarityMatrix::SimilarityMatrix(size_t s) : n(s), values(s * (s ? s - 1 : 0) / 2) {}
double SimilarityMatrix::get(size_t a, size_t b) const {
    if (a >= n || b >= n)
        throw std::out_of_range("similarity species index");
    return a == b ? 1.0 : values[packed(n, a, b)];
}

thread_local SimStats sim_stats;
SimHooks sim_hooks;

std::string SimStats::summary() const {
    std::ostringstream out;
    out << "Triplet similarity: " << (cuda ? "CUDA" : "CPU") << ", " << trees << " components ("
        << leaves << " leaves, " << pairs << " leaf pairs), "
        << (packed ? "32-bit sums in one 64-bit cell" : "64-bit sums") << "; ";
    if (cuda)
        out << tiles << " row tiles of up to " << tile_rows << " rows, " << batches
            << " component batch" << (batches == 1 ? "" : "es") << ", " << launches
            << " launches (trees in up to " << parts << " segments), device "
            << device_bytes / 1048576.0 << " MiB; forest " << build_seconds << " s, kernels "
            << kernel_seconds << " s, transfers " << transfer_seconds
            << " s (tiles downloaded straight into the matrix), tile lists and buffers "
            << prepare_seconds << " s, matrix pages "
            << (populated ? "made resident beside the kernels in " +
                                std::to_string(populate_seconds) + " s"
                          : std::string("first touched by the downloads"))
            << " (" << huge_bytes / 1048576 << " MiB of the process in huge pages), waited "
            << finish_seconds << " s at the end";
    else
        out << tiles << " row blocks of up to " << tile_rows << " rows; forest " << build_seconds
            << " s";
    out << "; forest " << host_bytes / 1048576.0 << " MiB on the host; " << seconds << " s";
    return out.str();
}

SimilarityMatrix similarity_matrix_reference(const std::vector<Tree> &trees, size_t n,
                                             const Config &cfg) {
    SimilarityMatrix result(n);
    std::vector<uint64_t> denominator(result.values.size(), 0);
    // Each species owns its upper-triangle row. For a leaf a, siblings along
    // the a-to-root path partition all other leaves b. Their common parent is
    // exactly LCA(a,b), giving k-|LCA|.
    constexpr size_t occurrence_cap = 1 << 20;
    for (size_t from = 0; from < trees.size();) {
        size_t to = from, total = 0;
        while (to < trees.size() &&
               (to == from || total + trees[to].leaves.size() <= occurrence_cap)) {
            total += trees[to].leaves.size();
            ++to;
        }
        std::vector<size_t> offsets(n + 1, 0);
        for (size_t ti = from; ti < to; ++ti)
            for (Id u : trees[ti].postorder())
                if (trees[ti].nodes[u].child == none)
                    ++offsets[trees[ti].nodes[u].taxon + 1];
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        auto cursor = offsets;
        std::vector<Occurrence> occurrences(total);
        for (size_t ti = from; ti < to; ++ti)
            for (Id u : trees[ti].postorder()) {
                const auto &node = trees[ti].nodes[u];
                if (node.child == none)
                    occurrences[cursor[node.taxon]++] = {uint32_t(ti - from), u};
            }
        parallel_for(n, cfg.threads, [&](size_t a) {
            for (size_t oi = offsets[a]; oi < offsets[a + 1]; ++oi) {
                const auto &occurrence = occurrences[oi];
                const auto &tree = trees[from + occurrence.tree];
                const size_t k = tree.leaves.size();
                if (k < 3)
                    continue;
                Id child = occurrence.node;
                for (Id parent = tree.nodes[child].parent; parent != none;
                     child = parent, parent = tree.nodes[parent].parent) {
                    const auto &p = tree.nodes[parent];
                    const double contribution = double(k - (p.hi - p.lo));
                    for (Id sibling = p.child; sibling != none; sibling = tree.nodes[sibling].next)
                        if (sibling != child) {
                            for (uint32_t pos = tree.nodes[sibling].lo;
                                 pos < tree.nodes[sibling].hi; ++pos) {
                                const Id b = tree.leaves[pos];
                                if (b <= a)
                                    continue;
                                const size_t index = packed(n, a, b);
                                result.values[index] += contribution;
                                denominator[index] += k - 2;
                            }
                        }
                }
            }
        });
        from = to;
    }
    parallel_for(result.values.size(), cfg.threads, [&](size_t i) {
        result.values[i] = denominator[i] ? result.values[i] / double(denominator[i]) : 0.0;
    });
    return result;
}

namespace {
// Read access to DISCO components for the similarity forest, the completion
// anchors and the completion: kept as trees, or compact (a component rebuilt
// when it is read, its missing species taken from its scope interval).
struct TreeSource {
    const std::vector<Tree> &trees;
    size_t size() const {
        return trees.size();
    }
    size_t leaves(size_t c) const {
        return trees[c].leaves.size();
    }
    const Tree &tree(size_t c, Tree &) const {
        return trees[c];
    }
    Bits missing(size_t c) const {
        return trees[c].missing;
    }
    const std::vector<Tree> *list() const {
        return &trees;
    }
};
struct CompactSource {
    const CompactComponents &components;
    std::vector<Id> all;
    std::vector<int> identity;
    CompactSource(const CompactComponents &c, size_t n) : components(c), all(n), identity(n) {
        std::iota(all.begin(), all.end(), Id(0));
        std::iota(identity.begin(), identity.end(), 0);
    }
    size_t size() const {
        return components.size();
    }
    size_t leaves(size_t c) const {
        return components.leaves(c);
    }
    const Tree &tree(size_t c, Tree &t) const {
        return components.tree(c, t);
    }
    Bits missing(size_t c) const {
        Bits out;
        components.missing(c, all, identity, out);
        return out;
    }
    const std::vector<Tree> *list() const {
        return nullptr;
    }
};
} // namespace

template <class Source> SimForest sim_forest_from(const Source &trees, size_t n, int threads) {
    SimForest forest;
    forest.taxa = n;
    if (trees.size() >= none)
        throw std::length_error("too many similarity trees");
    // Largest first: neighbouring device threads then scan trees of similar
    // size, and the trees that hold most of the pairs share one batch.
    std::vector<Id> order;
    order.reserve(trees.size());
    for (size_t t = 0; t < trees.size(); ++t) {
        if (trees.leaves(t) >= none)
            throw std::length_error("similarity tree has too many leaves");
        if (trees.leaves(t) >= 3)
            order.push_back(Id(t));
    }
    std::stable_sort(order.begin(), order.end(), [&](Id a, Id b) {
        return trees.leaves(a) > trees.leaves(b);
    });
    const size_t count = order.size();
    forest.offsets.assign(count + 1, 0);
    for (size_t c = 0; c < count; ++c) {
        const uint64_t k = trees.leaves(order[c]);
        forest.offsets[c + 1] = forest.offsets[c] + k;
        forest.pairs += k * (k - 1) / 2;
    }
    const uint64_t total = forest.offsets.back();
    forest.species.resize(total);
    forest.gaps.assign(total, 0);
    forest.block_offsets.assign(count + 1, 0);
    for (size_t c = 0; c < count; ++c)
        forest.block_offsets[c + 1] = forest.block_offsets[c] +
                                      (forest.offsets[c + 1] - forest.offsets[c]) / SimForest::block;
    forest.block_species.resize(forest.block_offsets.back());
    forest.block_gaps.resize(forest.block_offsets.back());
    std::atomic<bool> invalid{false};
    parallel_for(count, threads, [&](size_t c) {
        thread_local Tree scratch;
        const Tree &tree = trees.tree(order[c], scratch);
        const uint64_t base = forest.offsets[c];
        const size_t k = tree.leaves.size();
        for (size_t p = 0; p < k; ++p) {
            if (tree.leaves[p] >= n)
                invalid = true;
            forest.species[base + p] = tree.leaves[p];
        }
        // The gap after the last leaf of every child but the last belongs to
        // the parent; a node with one child separates no leaves.
        std::vector<Id> stack{tree.root};
        while (!stack.empty()) {
            const Id u = stack.back();
            stack.pop_back();
            const Node &node = tree.nodes[u];
            for (Id child = node.child; child != none; child = tree.nodes[child].next) {
                if (tree.nodes[child].next != none) {
                    const uint32_t boundary = tree.nodes[child].hi;
                    if (boundary == 0 || boundary >= k || node.hi - node.lo > k)
                        invalid = true;
                    else
                        forest.gaps[base + boundary - 1] = node.hi - node.lo;
                }
                if (tree.nodes[child].child != none)
                    stack.push_back(child);
            }
        }
        // Two distinct leaves meet in a node of at least two leaves.
        for (size_t p = 0; p + 1 < k; ++p)
            if (forest.gaps[base + p] < 2)
                invalid = true;
        for (size_t b = 0; b < k / SimForest::block; ++b) {
            Id largest = 0;
            uint32_t widest = 0;
            for (size_t p = b * SimForest::block; p < (b + 1) * SimForest::block; ++p) {
                largest = std::max(largest, forest.species[base + p]);
                widest = std::max(widest, forest.gaps[base + p]);
            }
            forest.block_species[forest.block_offsets[c] + b] = largest;
            forest.block_gaps[forest.block_offsets[c] + b] = widest;
        }
    });
    if (invalid)
        throw std::invalid_argument("similarity tree is not indexed or names an unknown species");
    // Occurrences of every species, in tree order (largest tree first).
    forest.rows.assign(n + 1, 0);
    for (Id taxon : forest.species)
        ++forest.rows[size_t(taxon) + 1];
    std::partial_sum(forest.rows.begin(), forest.rows.end(), forest.rows.begin());
    forest.occurrences.resize(total);
    {
        std::vector<uint64_t> cursor(forest.rows.begin(), forest.rows.end() - 1);
        for (size_t c = 0; c < count; ++c) {
            const uint64_t base = forest.offsets[c], k = forest.offsets[c + 1] - base;
            for (uint64_t p = 0; p < k; ++p)
                forest.occurrences[cursor[forest.species[base + p]]++] = {uint32_t(c), uint32_t(p)};
        }
    }
    // A denominator of (a, b) is the sum of k - 2 over the leaf pairs with
    // these species: at most `copies` pairs per leaf of a, where copies is
    // the largest number of leaves of one species in one tree.
    uint64_t copies = 1;
    unsigned __int128 largest = 0;
    for (size_t a = 0; a < n; ++a) {
        unsigned __int128 sum = 0;
        uint64_t run = 0;
        for (uint64_t at = forest.rows[a]; at < forest.rows[a + 1]; ++at) {
            const auto &o = forest.occurrences[at];
            sum += forest.offsets[o.tree + 1] - forest.offsets[o.tree] - 2;
            run = at > forest.rows[a] && forest.occurrences[at - 1].tree == o.tree ? run + 1 : 1;
            copies = std::max(copies, run);
        }
        largest = std::max(largest, sum);
    }
    largest *= copies;
    forest.bound = largest > UINT64_MAX ? UINT64_MAX : uint64_t(largest);
    return forest;
}
SimForest build_sim_forest(const std::vector<Tree> &trees, size_t n, int threads) {
    return sim_forest_from(TreeSource{trees}, n, threads);
}

namespace {
struct SimScratch {
    std::vector<uint64_t> cells;
    std::vector<std::pair<uint64_t, uint32_t>> entries; // (tree << 32 | leaf, row)
};
} // namespace

// Every worker takes a block of consecutive rows of the upper triangle and one
// dense buffer of n cells per row (together about the size of its cache). The
// occurrences of the block's species are visited tree by tree, so a tree's
// arrays are read once per block; from a leaf of species a the scan runs to
// both ends of the tree with the running maximum of the gaps, which is the
// leaf count of the LCA, and adds to the cell of every other leaf's species
// without a test. Only the cells b > a are then written to the matrix, each
// exactly once and already divided.
SimilarityMatrix sim_forest_matrix(const SimForest &forest, const Config &cfg) {
    const size_t n = forest.taxa;
    SimilarityMatrix result(n);
    SimStats stats;
    stats.packed = forest.packed() && !sim_hooks.wide;
    stats.trees = forest.trees();
    stats.leaves = forest.species.size();
    stats.pairs = forest.pairs;
    stats.host_bytes = forest.bytes();
    if (n < 2 || !forest.trees()) {
        sim_stats = stats;
        return result;
    }
    const bool is_packed = stats.packed;
    const size_t width = is_packed ? 1 : 2;
    const size_t buffer =
        sim_hooks.cpu_buffer_bytes ? size_t(sim_hooks.cpu_buffer_bytes) : size_t(768) << 10;
    const size_t block = std::max<size_t>(1, std::min<size_t>(64, buffer / (n * width * 8)));
    const size_t blocks = (n - 1 + block - 1) / block; // the last species has no row
    stats.tiles = blocks;
    stats.tile_rows = block;
    parallel_for(blocks, cfg.threads, [&](size_t index) {
        thread_local SimScratch scratch;
        const size_t first = index * block, last = std::min(n - 1, first + block);
        auto &entries = scratch.entries;
        entries.clear();
        for (size_t a = first; a < last; ++a)
            for (uint64_t at = forest.rows[a]; at < forest.rows[a + 1]; ++at) {
                const auto &o = forest.occurrences[at];
                entries.emplace_back(uint64_t(o.tree) << 32 | o.leaf, uint32_t(a - first));
            }
        if (last - first > 1)
            std::sort(entries.begin(), entries.end());
        scratch.cells.assign((last - first) * n * width, 0);
        for (const auto &entry : entries) {
            const size_t tree = entry.first >> 32, leaf = uint32_t(entry.first);
            const uint64_t base = forest.offsets[tree];
            const size_t k = forest.offsets[tree + 1] - base;
            const Id *species = forest.species.data() + base;
            const uint32_t *gaps = forest.gaps.data() + base;
            uint64_t *cells = scratch.cells.data() + size_t(entry.second) * n * width;
            // Blocks of positions whose species are all <= a add nothing to
            // the cells that are read (b > a): step over them, keeping the
            // running maximum of the gaps exact.
            const Id a = species[leaf];
            const size_t step = SimForest::block, full = k / step;
            const Id *top = forest.block_species.data() + forest.block_offsets[tree];
            const uint32_t *wide = forest.block_gaps.data() + forest.block_offsets[tree];
            uint32_t size = 0;
            if (is_packed) {
                const uint64_t denominator = uint64_t(k - 2) << 32;
                for (size_t j = leaf + 1; j < k;) {
                    size = std::max(size, gaps[j - 1]);
                    if (j % step == 0 && j / step < full && top[j / step] <= a) {
                        size = std::max(size, wide[j / step]);
                        j += step;
                        continue;
                    }
                    cells[species[j]] += denominator | uint64_t(k - size);
                    ++j;
                }
                size = 0;
                for (size_t j = leaf; j > 0;) {
                    if (j % step == 0 && top[j / step - 1] <= a) {
                        size = std::max(size, wide[j / step - 1]);
                        j -= step;
                        continue;
                    }
                    --j;
                    size = std::max(size, gaps[j]);
                    cells[species[j]] += denominator | uint64_t(k - size);
                }
            } else {
                for (size_t j = leaf + 1; j < k;) {
                    size = std::max(size, gaps[j - 1]);
                    if (j % step == 0 && j / step < full && top[j / step] <= a) {
                        size = std::max(size, wide[j / step]);
                        j += step;
                        continue;
                    }
                    cells[2 * size_t(species[j])] += k - size;
                    cells[2 * size_t(species[j]) + 1] += k - 2;
                    ++j;
                }
                size = 0;
                for (size_t j = leaf; j > 0;) {
                    if (j % step == 0 && top[j / step - 1] <= a) {
                        size = std::max(size, wide[j / step - 1]);
                        j -= step;
                        continue;
                    }
                    --j;
                    size = std::max(size, gaps[j]);
                    cells[2 * size_t(species[j])] += k - size;
                    cells[2 * size_t(species[j]) + 1] += k - 2;
                }
            }
        }
        for (size_t a = first; a < last; ++a) {
            const uint64_t *cells = scratch.cells.data() + (a - first) * n * width;
            double *out = result.values.data() + row_offset(n, a);
            if (is_packed)
                for (size_t b = a + 1; b < n; ++b) {
                    const uint64_t cell = cells[b];
                    out[b - a - 1] =
                        cell >> 32 ? double(uint32_t(cell)) / double(cell >> 32) : 0.0;
                }
            else
                for (size_t b = a + 1; b < n; ++b)
                    out[b - a - 1] = cells[2 * b + 1]
                                         ? double(cells[2 * b]) / double(cells[2 * b + 1])
                                         : 0.0;
        }
    });
    sim_stats = stats;
    return result;
}

// similarity_matrix_reference on any source (components rebuilt as trees)
template <class Source>
SimilarityMatrix reference_from(const Source &trees, size_t n, const Config &cfg) {
    if (const std::vector<Tree> *list = trees.list())
        return similarity_matrix_reference(*list, n, cfg);
    std::vector<Tree> all(trees.size());
    for (size_t c = 0; c < all.size(); ++c)
        trees.tree(c, all[c]);
    return similarity_matrix_reference(all, n, cfg);
}
template <class Source>
SimilarityMatrix similarity_from(const Source &trees, size_t n, const Config &cfg,
                                 bool allow_gpu) {
    sim_stats = SimStats();
    const auto started = std::chrono::steady_clock::now();
    auto since = [&] {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    };
    SimForest forest = sim_forest_from(trees, n, cfg.threads);
    if (!forest.exact()) {
        forest = SimForest();
        SimilarityMatrix result = reference_from(trees, n, cfg);
        sim_stats.seconds = since();
        return result;
    }
    const double built = since();
    auto finish = [&](SimilarityMatrix result) {
        sim_stats.build_seconds = built;
        sim_stats.seconds = since();
        return result;
    };
    if (allow_gpu && cfg.compute != Config::CPU) {
        std::string reason;
        if (cuda_available(&reason)) {
            try {
                SimilarityMatrix result;
                if (cuda_sim_matrix(forest, cfg, result))
                    return finish(std::move(result));
            } catch (const CudaMemoryError &) {
                // An exhausted GPU is not a request to silently score on CPU.
                throw;
            } catch (const std::exception &error) {
                if (cfg.gpu_strict)
                    throw;
                log(cfg, std::string("CUDA triplet similarity failed; using CPU: ") + error.what());
            }
            if (cfg.gpu_strict)
                throw std::runtime_error("CUDA triplet similarity failed in strict GPU mode");
            log(cfg, "CUDA triplet similarity unavailable for this input; using CPU");
            // A CUDA attempt reorders the occurrences and releases the trees.
            forest = SimForest();
            forest = sim_forest_from(trees, n, cfg.threads);
        } else if (cfg.gpu_strict)
            throw std::runtime_error("CUDA triplet similarity unavailable: " + reason);
    }
    return finish(sim_forest_matrix(forest, cfg));
}
SimilarityMatrix similarity_matrix(const std::vector<Tree> &trees, size_t n, const Config &cfg,
                                   bool allow_gpu) {
    return similarity_from(TreeSource{trees}, n, cfg, allow_gpu);
}

namespace {
// Joins every missing species, in increasing id, to the leaf of its anchor
// species (the same joins as complete_tree).
void complete_with_anchors(Tree &tree, const std::vector<Id> &anchors, size_t n, bool scoped) {
    const Bits missing = scoped ? tree.missing : set_difference(full_set(n), tree.taxa());
    if (cardinality(missing) == 0)
        return;
    if (anchors.size() != cardinality(missing))
        throw std::invalid_argument("completion anchors do not match the missing species");
    std::vector<Id> leaf_node(n, none);
    for (Id u : tree.postorder())
        if (tree.nodes[u].child == none)
            leaf_node[tree.nodes[u].taxon] = u;
    tree.nodes.reserve(tree.nodes.size() + 2 * cardinality(missing));
    size_t index = 0;
    for (Id x : members(missing)) {
        if (x >= n || leaf_node[x] != none)
            throw std::runtime_error("invalid missing species in DISCO scope");
        const Id anchor = anchors[index] < n ? leaf_node[anchors[index]] : none;
        ++index;
        if (anchor == none)
            throw std::runtime_error("empty completion component has no anchor");
        const Id old_parent = tree.nodes[anchor].parent, old_next = tree.nodes[anchor].next;
        const Id fresh = tree.add_leaf(x);
        // A completion join is a proposal, not a biological event observation.
        const Id join = tree.add_internal({anchor, fresh}, LEAF);
        tree.nodes[join].parent = old_parent;
        tree.nodes[join].next = old_next;
        if (old_parent == none)
            tree.root = join;
        else {
            Id &first = tree.nodes[old_parent].child;
            if (first == anchor)
                first = join;
            else {
                Id prev = first;
                while (prev != none && tree.nodes[prev].next != anchor)
                    prev = tree.nodes[prev].next;
                if (prev == none)
                    throw std::runtime_error("broken DISCO parent link during completion");
                tree.nodes[prev].next = join;
            }
        }
        leaf_node[x] = fresh;
    }
    tree.missing.clear();
    tree.index();
}
} // namespace

void complete_tree_anchored(Tree &tree, const std::vector<Id> &anchors, size_t n, bool scoped) {
    complete_with_anchors(tree, anchors, n, scoped);
}

NearestLists nearest_lists(const SimilarityMatrix &matrix, const Config &cfg, size_t width) {
    NearestLists result;
    const size_t n = matrix.n;
    result.n = n;
    if (!n)
        return result;
    width = std::min(std::max<size_t>(width, 1), n);
    result.width = width;
    const double *values = matrix.values.data();
    // The first `width` entries of the row sorted_rows would give: Java sorts
    // distance, 1 - similarity, and among equal distances the larger id first
    // (a total order, so the nearest `width` are the same however they are
    // found). The matrix is read along its rows only: a worker owns a range
    // of species; it takes the candidates b > x of its own rows, then walks
    // every earlier row a once and offers a to the species of its range from
    // that row's cells (a, b), a short contiguous piece per row. A column of
    // the packed triangle, one cache and TLB miss per cell, is never walked.
    std::vector<Id> &lists = result.ids;
    lists.assign(n * width, 0);
    struct Near {
        double distance;
        Id id;
    };
    auto nearer = [](const Near &x, const Near &y) {
        return x.distance < y.distance || (x.distance == y.distance && x.id > y.id);
    };
    std::vector<Near> heaps(n * width); // per species: a heap with its farthest kept entry on top
    std::vector<uint32_t> kept(n, 0);
    // Per species: the distance of its farthest kept entry once `width` are
    // kept (before that every candidate is taken). Most candidates are
    // farther and are passed over from this array alone.
    std::vector<double> limit(n, std::numeric_limits<double>::infinity());
    auto offer = [&](size_t x, Near candidate) {
        Near *heap = heaps.data() + x * width;
        uint32_t &size = kept[x];
        if (size < width) {
            heap[size++] = candidate;
            std::push_heap(heap, heap + size, nearer);
        } else if (nearer(candidate, heap[0])) {
            std::pop_heap(heap, heap + width, nearer);
            heap[width - 1] = candidate;
            std::push_heap(heap, heap + width, nearer);
        } else
            return;
        if (size == width)
            limit[x] = heap[0].distance;
    };
    const size_t ranges = std::min<size_t>(n, size_t(std::max(1, cfg.threads)) * 4);
    parallel_for(ranges, cfg.threads, [&](size_t r) {
        const size_t first = n * r / ranges, last = n * (r + 1) / ranges;
        for (size_t x = first; x < last; ++x) {
            offer(x, {1.0 - 1.0, Id(x)}); // sorted_rows ranks x itself too
            const double *row = values + row_offset(n, x);
            for (size_t c = x + 1; c < n; ++c) {
                const double distance = 1.0 - row[c - x - 1];
                if (distance <= limit[x])
                    offer(x, {distance, Id(c)});
            }
        }
        // The pieces of the earlier rows lie far apart (one row of the
        // triangle each): the start of a piece is fetched a few rows ahead.
        constexpr size_t rows_ahead = 8;
        const double *bound = limit.data();
        for (size_t c = 0; c + 1 < last; ++c) {
            if (c + rows_ahead + 1 < last) {
                const size_t next = c + rows_ahead, from = std::max(first, next + 1);
                const double *piece = values + row_offset(n, next) + (from - next - 1);
                __builtin_prefetch(piece);
                __builtin_prefetch(piece + 8);
            }
            const double *row = values + row_offset(n, c);
            for (size_t x = std::max(first, c + 1); x < last; ++x) {
                const double distance = 1.0 - row[x - c - 1];
                if (distance <= bound[x])
                    offer(x, {distance, Id(c)});
            }
        }
        for (size_t x = first; x < last; ++x) {
            Near *heap = heaps.data() + x * width;
            std::sort(heap, heap + kept[x], nearer);
            for (size_t rank = 0; rank < width; ++rank)
                lists[x * width + rank] = heap[rank].id;
        }
    });
    return result;
}

Id nearest_present(const NearestLists &lists, const SimilarityMatrix &matrix, Id x,
                   const uint8_t *present, const std::vector<Id> &held, bool *searched,
                   uint64_t *reads) {
    const size_t n = matrix.n, width = lists.width;
    if (searched)
        *searched = false;
    if (x >= n || lists.n != n || !width)
        throw std::invalid_argument("nearest species lists do not match the matrix");
    const Id *list = lists.ids.data() + size_t(x) * width;
    for (size_t rank = 0; rank < width; ++rank)
        if (present[list[rank]])
            return list[rank];
    // None of the nearest `width` species is present: the nearest of the
    // present species, by the same order. The order is total, so the species
    // may be visited in any order. Many present species are visited by id:
    // the cells of x's column come at increasing addresses and are fetched
    // ahead, those of its row are contiguous.
    const double *values = matrix.values.data();
    Id anchor = none;
    double nearest = 0;
    auto take = [&](Id a, double d) {
        if (anchor == none || d < nearest || (d == nearest && a > anchor)) {
            anchor = a;
            nearest = d;
        }
    };
    if (held.size() * 8 < n)
        for (Id a : held)
            take(a, 1.0 - values[cell_index(n, x, a)]);
    else {
        constexpr size_t ahead = 16;
        for (size_t a = 0; a < x; ++a) {
            if (a + ahead < x && present[a + ahead])
                __builtin_prefetch(values + row_offset(n, a + ahead) + (x - (a + ahead) - 1));
            if (present[a])
                take(Id(a), 1.0 - values[row_offset(n, a) + (x - a - 1)]);
        }
        const double *row = values + row_offset(n, x);
        for (size_t a = size_t(x) + 1; a < n; ++a)
            if (present[a])
                take(Id(a), 1.0 - row[a - x - 1]);
    }
    if (searched)
        *searched = true;
    if (reads)
        *reads += held.size();
    return anchor;
}

namespace {
template <class Source>
std::vector<std::vector<Id>> anchors_of(const Source &trees, const SimilarityMatrix &matrix,
                                        bool scoped, const Config &cfg, CompletionStats *stats,
                                        const NearestLists *given, size_t width) {
    const size_t n = matrix.n, count = trees.size();
    auto missing_of = [&](size_t c, const Tree &tree) {
        return scoped ? trees.missing(c) : set_difference(full_set(n), tree.taxa());
    };
    std::vector<std::vector<Id>> anchors(count);
    std::vector<uint8_t> open(count, 0);
    parallel_for(count, cfg.threads, [&](size_t c) {
        thread_local Tree scratch;
        const Tree &tree = scoped ? scratch : trees.tree(c, scratch);
        open[c] = cardinality(missing_of(c, tree)) ? 1 : 0;
    });
    std::vector<Id> incomplete;
    for (size_t c = 0; c < count; ++c)
        if (open[c])
            incomplete.push_back(Id(c));
    std::vector<uint8_t>().swap(open);
    if (stats)
        *stats = CompletionStats();
    if (incomplete.empty() || !n)
        return anchors;
    NearestLists own;
    const NearestLists *lists = given;
    if (!lists) {
        own = nearest_lists(matrix, cfg, width);
        lists = &own;
    }
    std::atomic<uint64_t> insertions{0}, hits{0}, searches{0}, reads{0};
    parallel_for(incomplete.size(), cfg.threads, [&](size_t at) {
        thread_local std::vector<uint8_t> present; // all zero between trees
        thread_local std::vector<Id> held;
        present.resize(n, 0);
        held.clear();
        thread_local Tree scratch;
        const Tree &tree = trees.tree(incomplete[at], scratch);
        const Bits missing = missing_of(incomplete[at], tree);
        struct Reset {
            std::vector<uint8_t> &present;
            std::vector<Id> &held;
            ~Reset() {
                for (Id a : held)
                    present[a] = 0;
            }
        } reset{present, held};
        for (Id u : tree.postorder())
            if (tree.nodes[u].child == none) {
                const Id a = tree.nodes[u].taxon;
                if (a >= n)
                    throw std::runtime_error("completion tree names an unknown species");
                if (!present[a]) {
                    present[a] = 1;
                    held.push_back(a);
                }
            }
        auto &chosen = anchors[incomplete[at]];
        chosen.reserve(cardinality(missing));
        uint64_t from_list = 0, searched = 0, read = 0;
        // Missing species join in increasing id, and a later one may anchor
        // to an earlier one: each is present once placed.
        for (Id x : members(missing)) {
            if (x >= n || present[x])
                throw std::runtime_error("invalid missing species in DISCO scope");
            bool search = false;
            const Id anchor =
                nearest_present(*lists, matrix, x, present.data(), held, &search, &read);
            if (search)
                ++searched;
            else
                ++from_list;
            if (anchor == none)
                throw std::runtime_error("empty completion component has no anchor");
            chosen.push_back(anchor);
            present[x] = 1;
            held.push_back(x);
        }
        insertions += chosen.size();
        hits += from_list;
        searches += searched;
        reads += read;
    });
    if (stats) {
        stats->trees = incomplete.size();
        stats->insertions = insertions;
        stats->list_width = lists->width;
        stats->list_hits = hits;
        stats->searches = searches;
        stats->search_reads = reads;
    }
    return anchors;
}
} // namespace

std::vector<std::vector<Id>> completion_anchors(const std::vector<Tree> &trees,
                                                const SimilarityMatrix &matrix, bool scoped,
                                                const Config &cfg, CompletionStats *stats,
                                                size_t width) {
    return anchors_of(TreeSource{trees}, matrix, scoped, cfg, stats, nullptr, width);
}

std::vector<std::vector<Id>> completion_anchors(const std::vector<Tree> &trees,
                                                const SimilarityMatrix &matrix,
                                                const NearestLists &lists, bool scoped,
                                                const Config &cfg, CompletionStats *stats) {
    return anchors_of(TreeSource{trees}, matrix, scoped, cfg, stats, &lists, lists.width);
}

// Nearest species kept per species for the completion anchors: any width
// gives the same anchors; a wider list means fewer searches over a whole
// component and 20 more bytes per species and entry while the lists are made.
// STELAR_COMPLETION_LIST_WIDTH sets it.
size_t completion_list_width() {
    if (const char *text = std::getenv("STELAR_COMPLETION_LIST_WIDTH")) {
        char *end = nullptr;
        const unsigned long long width = std::strtoull(text, &end, 10);
        if (end == text || *end || width < 1 || width > 65536)
            throw std::invalid_argument("STELAR_COMPLETION_LIST_WIDTH expects 1 to 65536");
        return size_t(width);
    }
    return 64;
}

size_t upgma_split_rows = 1024;

namespace {
inline void spin_pause() {
#if defined(__x86_64__) || defined(__i386__)
    __builtin_ia32_pause();
#else
    std::this_thread::yield();
#endif
}
// Workers for the short passes of UPGMA. A merge works on a row for tens of
// microseconds, less than it takes to wake sleeping threads, so the workers
// of a team spin between passes and a pass starts at once; without a pass for
// about a millisecond they sleep. The blocks of a pass are handed out one by
// one, to whichever worker is free. The passes must not throw.
class SpinTeam {
  public:
    explicit SpinTeam(int threads) {
        for (int w = 1; w < threads; ++w)
            workers.emplace_back([this, w] { work(w); });
    }
    ~SpinTeam() {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stop.store(true);
        }
        wake.notify_all();
        for (std::thread &worker : workers)
            worker.join();
    }
    SpinTeam(const SpinTeam &) = delete;
    SpinTeam &operator=(const SpinTeam &) = delete;
    // fn(block, worker) once for every block below `blocks`; the caller is
    // worker 0 and the others are 1 .. threads - 1.
    template <class F> void run(size_t blocks, F &fn) {
        context = &fn;
        call = [](void *c, size_t block, int worker) { (*static_cast<F *>(c))(block, worker); };
        count = blocks;
        next.store(0);
        open.store(++generation); // the fields above are set: workers may enter
        if (sleepers.load()) {
            { std::lock_guard<std::mutex> lock(mutex); }
            wake.notify_all();
        }
        drain(0);
        // No worker enters after this store without seeing it, and none that
        // entered before is still at work when `inside` is 0.
        open.store(0);
        for (size_t spins = 0; inside.load() != 0; ++spins)
            if (spins < spin_limit)
                spin_pause();
            else
                std::this_thread::yield();
    }

  private:
    static constexpr size_t spin_limit = size_t(1) << 15;
    void drain(int worker) {
        for (size_t block; (block = next.fetch_add(1)) < count;)
            call(context, block, worker);
    }
    void work(int worker) {
        uint64_t seen = 0;
        for (;;) {
            uint64_t now;
            for (size_t spins = 0; (now = open.load()) == 0 || now == seen;) {
                if (stop.load())
                    return;
                if (++spins < spin_limit) {
                    spin_pause();
                    continue;
                }
                std::unique_lock<std::mutex> lock(mutex);
                sleepers.fetch_add(1);
                wake.wait(lock, [&] {
                    const uint64_t pass = open.load();
                    return stop.load() || (pass != 0 && pass != seen);
                });
                sleepers.fetch_sub(1);
                spins = 0;
            }
            inside.fetch_add(1);
            now = open.load();
            if (now != 0) { // still open (or the next pass): its fields are set
                seen = now;
                drain(worker);
            }
            inside.fetch_sub(1);
        }
    }
    std::vector<std::thread> workers;
    std::mutex mutex;
    std::condition_variable wake;
    std::atomic<bool> stop{false};
    std::atomic<uint64_t> open{0};
    std::atomic<int> inside{0}, sleepers{0};
    std::atomic<size_t> next{0};
    uint64_t generation = 0;
    size_t count = 0;
    void *context = nullptr;
    void (*call)(void *, size_t, int) = nullptr;
};
} // namespace

// Same merges, same arithmetic and the same choices among equal similarities
// as upgma(Matrix), the scan of `active` in array order with strict
// comparisons (Java's UPGMAClusterer): only the traversal differs. Rows are
// walked over the active species in increasing id, so that the cells of a
// row, which lie in many rows of the packed triangle, come at increasing
// addresses and can be prefetched; a row scan keeps the largest value and,
// among equal values, the species at the smallest position of `active`, which
// is the one the array scan meets first (no similarity is NaN).
Tree upgma(SimilarityMatrix matrix, const Config &cfg) {
    const size_t n = matrix.n;
    Tree tree;
    if (!n)
        return tree;
    tree.nodes.reserve(2 * n - 1);
    std::vector<Id> active(n), position(n), roots(n), best_neighbor(n, none), sorted(n);
    std::vector<double> best(n, -std::numeric_limits<double>::infinity());
    std::vector<uint32_t> weight(n, 1);
    std::iota(active.begin(), active.end(), Id(0));
    position = active;
    sorted = active;
    for (Id a = 0; a < n; ++a)
        roots[a] = tree.add_leaf(a);
    double *values = matrix.values.data();
    const int threads = std::max(1, cfg.threads);
    constexpr size_t ahead = 24; // prefetch distance, in species
    const size_t split_row = std::max<size_t>(1, upgma_split_rows);
    struct Found {
        double value = -std::numeric_limits<double>::infinity();
        Id place = none, neighbor = none;
        void take(double v, Id at, Id b) {
            if (v > value || (v == value && at < place)) {
                value = v;
                place = at;
                neighbor = b;
            }
        }
    };
    auto scan = [&](Id a, size_t lo, size_t hi) {
        Found found;
        const Id *s = sorted.data();
        const size_t mid = std::lower_bound(s + lo, s + hi, a) - s;
        for (size_t i = lo; i < mid; ++i) { // b < a: cell (b, a)
            if (i + ahead < mid) {
                const Id next = s[i + ahead];
                __builtin_prefetch(values + row_offset(n, next) + (a - next - 1));
            }
            const Id b = s[i];
            found.take(values[row_offset(n, b) + (a - b - 1)], position[b], b);
        }
        const double *row = values + row_offset(n, a);
        for (size_t i = mid; i < hi; ++i) { // b > a: row a itself
            const Id b = s[i];
            if (b != a)
                found.take(row[b - a - 1], position[b], b);
        }
        return found;
    };
    // A pass over the active species: in blocks on the team when the row is
    // long, else here. What a pass computes does not depend on the blocks or
    // on which worker takes them.
    const size_t block = std::max<size_t>(1, split_row / 4);
    std::unique_ptr<SpinTeam> team;
    auto pass = [&](size_t count, bool may_split, const auto &body) {
        if (!may_split || threads == 1 || count < split_row) {
            body(size_t(0), count, 0);
            return;
        }
        if (!team) // spinning workers must each have a processor
            team = std::make_unique<SpinTeam>(std::min<int>(
                threads, std::max(1u, std::thread::hardware_concurrency())));
        auto job = [&](size_t i, int worker) {
            body(i * block, std::min(count, (i + 1) * block), worker);
        };
        team->run((count + block - 1) / block, job);
    };
    std::vector<Found> parts(threads);
    auto recompute = [&](Id a, bool may_split) {
        if (!may_split) { // called from several threads at once
            const Found found = scan(a, 0, sorted.size());
            best[a] = found.value;
            best_neighbor[a] = found.neighbor;
            return;
        }
        for (Found &part : parts)
            part = Found();
        pass(sorted.size(), true, [&](size_t lo, size_t hi, int worker) {
            const Found found = scan(a, lo, hi);
            parts[worker].take(found.value, found.place, found.neighbor);
        });
        Found found;
        for (const Found &part : parts)
            found.take(part.value, part.place, part.neighbor);
        best[a] = found.value;
        best_neighbor[a] = found.neighbor;
    };
    parallel_for(n, n >= 256 ? threads : 1, [&](size_t a) { recompute(Id(a), false); });
    // The pair to merge is the first position of `active` holding the largest
    // cached similarity (the linear scan with a strict comparison). Positions
    // are grouped: a group keeps its largest value and is rescanned only
    // after one of its positions changed, so a merge reads the group maxima
    // and the groups it touched instead of every active species.
    constexpr size_t group = 64;
    std::vector<double> group_best((n + group - 1) / group);
    std::vector<uint8_t> group_stale(group_best.size(), 1);
    auto touch = [&](Id cluster) { group_stale[position[cluster] / group] = 1; };
    std::vector<std::vector<Id>> stale_parts(threads), raised_parts(threads);
    std::vector<Found> merged_parts(threads);
    std::vector<Id> stale;
    while (active.size() > 1) {
        const size_t groups = (active.size() + group - 1) / group;
        double value = -std::numeric_limits<double>::infinity();
        size_t first_group = groups;
        for (size_t g = 0; g < groups; ++g) {
            if (group_stale[g]) {
                double largest = -std::numeric_limits<double>::infinity();
                const size_t end = std::min(active.size(), (g + 1) * group);
                for (size_t p = g * group; p < end; ++p)
                    largest = std::max(largest, best[active[p]]);
                group_best[g] = largest;
                group_stale[g] = 0;
            }
            if (group_best[g] > value) {
                value = group_best[g];
                first_group = g;
            }
        }
        Id a = none;
        // Strict comparison, active-array order, and cached-neighbor repairs
        // are deliberate: recomputing all pairs changes Java's equal ties.
        if (first_group < groups) {
            const size_t end = std::min(active.size(), (first_group + 1) * group);
            for (size_t p = first_group * group; p < end && a == none; ++p)
                if (best[active[p]] == value)
                    a = active[p];
        }
        if (a == none || best_neighbor[a] == none)
            throw std::runtime_error("UPGMA has no finite pair");
        const Id b = best_neighbor[a];
        roots[a] = tree.add_internal({roots[a], roots[b]});
        const double wa = weight[a], wb = weight[b];
        weight[a] += weight[b];
        const size_t erase_at = position[b];
        const Id last = active.back();
        active[erase_at] = last;
        position[last] = Id(erase_at);
        active.pop_back();
        // the position that changed its species and the group that lost its last position
        group_stale[erase_at / group] = 1;
        group_stale[active.size() / group] = 1;
        sorted.erase(std::lower_bound(sorted.begin(), sorted.end(), b));
        const size_t count = sorted.size();
        // Every species k updates its own cell (a, k) and its own cached
        // neighbour: the order of the species does not matter. A chunk notes
        // the species whose row must be rescanned and those whose cached
        // similarity rose, and keeps the largest new cell: the new cells are
        // the whole row of a, so its rescan is this pass.
        for (int c = 0; c < threads; ++c) {
            stale_parts[c].clear();
            raised_parts[c].clear();
            merged_parts[c] = Found();
        }
        pass(count, true, [&](size_t lo, size_t hi, int worker) {
            std::vector<Id> &rescans = stale_parts[worker], &raised = raised_parts[worker];
            Found &merged = merged_parts[worker];
            const Id *s = sorted.data();
            for (size_t i = lo; i < hi; ++i) {
                if (i + ahead < hi) {
                    const Id next = s[i + ahead];
                    if (next != a) {
                        __builtin_prefetch(values + cell_index(n, a, next), 1);
                        __builtin_prefetch(values + cell_index(n, b, next));
                    }
                }
                const Id k = s[i];
                if (k == a)
                    continue;
                double &cell = values[cell_index(n, a, k)];
                const double updated = (cell * wa + values[cell_index(n, b, k)] * wb) / (wa + wb);
                cell = updated;
                merged.take(updated, position[k], k);
                if (best_neighbor[k] == b)
                    rescans.push_back(k);
                else if (updated > best[k]) {
                    best_neighbor[k] = a;
                    best[k] = updated;
                    raised.push_back(k);
                } else if (best_neighbor[k] == a && updated < best[k])
                    rescans.push_back(k);
            }
        });
        stale.clear();
        Found merged;
        for (int c = 0; c < threads; ++c) {
            stale.insert(stale.end(), stale_parts[c].begin(), stale_parts[c].end());
            for (Id k : raised_parts[c])
                touch(k);
            merged.take(merged_parts[c].value, merged_parts[c].place, merged_parts[c].neighbor);
        }
        best[a] = merged.value;
        best_neighbor[a] = merged.neighbor;
        for (Id k : stale)
            recompute(k, true);
        for (Id k : stale)
            touch(k);
        touch(a);
    }
    tree.root = roots[active[0]];
    tree.nodes[tree.root].parent = none;
    tree.index();
    return tree;
}

namespace {
// The S2 candidates of DISCO components read through `source` (TreeSource
// or CompactSource): similarity, completion anchors, UPGMA, then completion
// and insertion in batches, each component a tree only inside its batch.
template <class Source>
void add_components(CandidateSpace &candidates, const Source &source, const Registry &registry,
                    const Config &cfg, Scope scope, double disco_seconds,
                    std::chrono::steady_clock::time_point clock) {
    auto lap = [&] {
        const auto now = std::chrono::steady_clock::now();
        const double seconds = std::chrono::duration<double>(now - clock).count();
        clock = now;
        return seconds;
    };
    const bool scoped = scope != Scope::GLOBAL;
    // The packed half matrix is the only n x n table: the anchors of the
    // completion are chosen from it before UPGMA consumes it in place.
    auto matrix = similarity_from(source, registry.size(), cfg, true);
    const double matrix_seconds = lap();
    log(cfg, sim_stats.summary());
    CompletionStats completion;
    auto anchors = anchors_of(source, matrix, scoped, cfg, &completion, nullptr,
                              completion_list_width());
    const double anchor_seconds = lap();
    if (completion.trees) {
        std::ostringstream line;
        line << "Completion anchors: the " << completion.list_width << " nearest species of "
             << registry.size() << " species (no n x n rank table); " << completion.insertions
             << " insertions into " << completion.trees << " components: "
             << completion.list_hits << " anchors from the lists, " << completion.searches
             << " by a search over the component's species (" << completion.search_reads
             << " similarities read)";
        log(cfg, line.str());
    }
    auto guide = upgma(std::move(matrix), cfg);
    const double upgma_seconds = lap();
    std::ofstream dump;
    if (!cfg.dump_completed.empty()) {
        dump.open(cfg.dump_completed);
        if (!dump)
            throw std::runtime_error("cannot open completed-tree dump: " + cfg.dump_completed);
    }
    const size_t batch_size =
        std::max<size_t>(64, std::min<size_t>(256, size_t(std::max(1, cfg.threads)) * 8));
    size_t inserted = 0, excluded = 0, complete = 0;
    double complete_seconds = 0, insert_seconds = 0;
    const size_t before = candidates.sets.records.size();
    std::vector<Tree> batch;
    for (size_t from = 0; from < source.size(); from += batch_size) {
        const size_t count = std::min(batch_size, source.size() - from);
        batch.assign(count, Tree{});
        parallel_for(count, cfg.threads, [&](size_t i) {
            Tree &tree = batch[i];
            const Tree &read = source.tree(from + i, tree);
            if (&read != &tree)
                tree = read;
            if (scoped)
                tree.missing = source.missing(from + i);
        });
        for (size_t i = 0; i < count; ++i) {
            const auto &tree = batch[i];
            const size_t missing = scope == Scope::GLOBAL ? registry.size() - tree.leaves.size()
                                                          : cardinality(tree.missing);
            inserted += missing;
            excluded += registry.size() - tree.leaves.size() - missing;
            complete += missing == 0;
        }
        lap();
        parallel_for(count, cfg.threads, [&](size_t i) {
            complete_tree_anchored(batch[i], anchors[from + i], registry.size(), scoped);
            std::vector<Id>().swap(anchors[from + i]);
        });
        complete_seconds += lap();
        candidates.add_trees(batch, false, cfg.threads, 0, count);
        if (dump)
            for (size_t i = 0; i < count; ++i)
                dump << newick(batch[i], registry) << '\n';
        // Completed topologies die here. I1 retains interned masks; I2
        // retains only shared compact order/occurrence indexes needed by
        // novel tuples, never these node graphs or a global-sized index.
        batch.clear();
        insert_seconds += lap();
    }
    std::vector<Tree>().swap(batch);
    const size_t after_disco = candidates.sets.records.size();
    candidates.add_tree(guide, false);
    insert_seconds += lap();
    std::ostringstream statistics;
    statistics << "DISCO scopes: " << complete << " components already complete; " << inserted
               << " leaves inserted; " << excluded
               << " outside-scope insertions avoided. Candidates: +" << after_disco - before
               << " DISCO, +" << candidates.sets.records.size() - after_disco << " UPGMA; "
               << candidates.splits.size() << " unique local splits";
    log(cfg, statistics.str());
    std::ostringstream stages;
    stages << "Candidate stages: DISCO " << disco_seconds << " s, triplet similarity "
           << matrix_seconds << " s, completion anchors " << anchor_seconds << " s, UPGMA "
           << upgma_seconds << " s, completion " << complete_seconds
           << " s, candidate insertion " << insert_seconds << " s";
    log(cfg, stages.str());
}

void no_components(const Config &cfg) {
    if (!cfg.dump_completed.empty()) {
        std::ofstream empty(cfg.dump_completed);
        if (!empty)
            throw std::runtime_error("cannot open completed-tree dump: " + cfg.dump_completed);
    }
    log(cfg, "No DISCO component has four leaves; completion/UPGMA skipped");
}

void s4_candidates(CandidateSpace &candidates, const std::vector<Tree> &genes,
                   std::vector<Tree> *owned, const Registry &registry, const Config &cfg,
                   Scope requested_scope) {
    if (cfg.exhaustive)
        candidates.add_trees(genes, true, cfg.threads);
    const Scope scope = cfg.exhaustive ? Scope::GLOBAL : requested_scope;
    auto clock = std::chrono::steady_clock::now();
    auto seconds = [&] {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - clock).count();
    };
    if (scope == Scope::GLOBAL) {
        auto disco = decompose(genes, registry.size(), scope, cfg);
        const double disco_seconds = seconds();
        if (disco.trees.empty())
            return no_components(cfg);
        add_components(candidates, TreeSource{disco.trees}, registry, cfg, scope, disco_seconds,
                       std::chrono::steady_clock::now());
        return;
    }
    // Each component as its species in leaf order and its shape bits; its
    // missing species are read from its scope's leaf interval when needed.
    CompactComponents components = compact_disco(genes, registry.size(), scope, "S2", cfg);
    if (owned) {
        std::vector<Tree>().swap(*owned); // the gene trees are not read again
#if defined(__GLIBC__)
        malloc_trim(0);
#endif
    }
    const double disco_seconds = seconds();
    if (components.size() == 0)
        return no_components(cfg);
    add_components(candidates, CompactSource(components, registry.size()), registry, cfg, scope,
                   disco_seconds, std::chrono::steady_clock::now());
}
} // namespace

void add_s4_candidates(CandidateSpace &candidates, const std::vector<Tree> &genes,
                       const Registry &registry, const Config &cfg, Scope requested_scope) {
    s4_candidates(candidates, genes, nullptr, registry, cfg, requested_scope);
}
void add_s4_candidates(CandidateSpace &candidates, std::vector<Tree> &&genes,
                       const Registry &registry, const Config &cfg, Scope requested_scope) {
    s4_candidates(candidates, genes, &genes, registry, cfg, requested_scope);
}

} // namespace stelar
