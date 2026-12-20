#pragma once
#include "stelar/core.hpp"
#include <numeric>

// Batch planning for the tiled compact I2 weights (cuda/backend.cu). Header
// only and free of CUDA, so that the CPU tests can check the plans.
namespace stelar::compact_tiles {
using Trees = std::pair<Id, Id>;

// One side of the compact I2 weight product: items (candidate splits or
// gene-tree partitions), each with two sides that point into source trees, and
// the bytes each used tree adds when packed. A tree is charged once per batch,
// even when both sides of an item point to it. Measuring a multi-copy tree
// scans its taxa, so the sizes are measured once here and reused by every
// plan.
struct Side {
    std::vector<size_t> bytes; // per source tree; 0 for a tree no item uses
    size_t item_bytes, total;

    template <class TreesOf, class TreeBytes>
    Side(size_t trees, const std::vector<Id> &items, size_t item_bytes, TreesOf trees_of,
         TreeBytes tree_bytes)
        : bytes(trees), item_bytes(item_bytes), total(item_bytes * items.size()) {
        for (Id item : items) {
            const auto [a, b] = trees_of(item);
            for (Id tree : {a, b})
                if (!bytes[tree]) {
                    bytes[tree] = tree_bytes(tree);
                    total += bytes[tree];
                }
        }
    }

    // Orders the items so that greedy batches reload few trees. Sets are
    // interned once, so the two children of a gene-tree partition often point
    // to different trees: a single species lives in the first family that has
    // it, and a small clade in the first family that formed it. Most
    // partitions of family f therefore pair an early tree with f, and sorting
    // by one tree, or by the ordered pair, reloads most of the forest again
    // for every early tree (16,698 batches at 1M species).
    //
    // Instead, consecutive trees form blocks whose charge (their bytes plus
    // the items whose lower tree lies in them) stays within half the share,
    // and the items are ordered by their unordered pair of blocks. All items
    // of one block pair then fit one batch: their own bytes and the trees of
    // the lower block are within that block's charge, and the trees of the
    // upper block are within its own. Greedy batching therefore cuts at most
    // once per pair group (after a cut, the rest of the group fits), and b
    // blocks give at most b(b+1)/2 + 1 batches. A tree whose charge alone
    // exceeds half the share is a block by itself and may take more cuts;
    // the exact greedy pass below still handles it. Returns the number of
    // blocks (1 when the side fits whole and the order is left alone).
    template <class TreesOf>
    size_t group_partitions(std::vector<Id> &items, TreesOf trees_of, size_t share) const {
        if (total <= share)
            return 1;
        auto charge = bytes;
        for (Id item : items) {
            const auto [a, b] = trees_of(item);
            charge[std::min(a, b)] += item_bytes;
        }
        std::vector<Id> block(bytes.size());
        Id last = 0;
        size_t used = 0;
        for (size_t i = 0; i < bytes.size(); ++i) {
            if (!charge[i])
                continue;
            if (used && used + charge[i] > share / 2) {
                ++last;
                used = 0;
            }
            block[i] = last;
            used += charge[i];
        }
        // Stable counting passes, least significant key first, order the
        // items by block pair and, within a pair, by their own pair of trees.
        // The second key matters only when a block pair does not fit one
        // batch (a tree over half the share): items alternating between two
        // partner trees would otherwise cut a batch at nearly every item.
        // The passes need one extra ID per item and space linear in the
        // number of trees.
        std::vector<Id> scratch(items.size());
        for (int pass = 0; pass < 4; ++pass) {
            const bool blocks = pass >= 2, lower = pass % 2;
            auto key = [&](Id item) {
                auto [a, b] = trees_of(item);
                if (blocks) {
                    a = block[a];
                    b = block[b];
                }
                return lower ? std::min(a, b) : std::max(a, b);
            };
            std::vector<size_t> offset((blocks ? size_t(last) + 1 : bytes.size()) + 1);
            for (Id item : items)
                ++offset[key(item) + 1];
            std::partial_sum(offset.begin(), offset.end(), offset.begin());
            for (Id item : items)
                scratch[offset[key(item)]++] = item;
            items.swap(scratch);
        }
        return size_t(last) + 1;
    }

    // Greedy batches in the given item order within `share` bytes; returns
    // the end of each batch. A batch packs each tree its items use once.
    template <class TreesOf>
    std::vector<size_t> batches(const std::vector<Id> &items, TreesOf trees_of, size_t share,
                                const char *what) const {
        if (total <= share)
            return {items.size()};
        std::vector<size_t> ends;
        std::vector<size_t> seen(bytes.size(), SIZE_MAX); // batch that last packed the tree
        size_t used = 0;
        for (size_t k = 0; k < items.size(); ++k) {
            const auto [a, b] = trees_of(items[k]);
            size_t extra = item_bytes;
            if (seen[a] != ends.size())
                extra += bytes[a];
            if (a != b && seen[b] != ends.size())
                extra += bytes[b];
            if (used && used + extra > share) {
                ends.push_back(k);
                used = 0;
                extra = item_bytes + bytes[a] + (a == b ? 0 : bytes[b]);
            }
            if (extra > share)
                throw CudaMemoryError(std::string("one ") + what +
                                      " exceeds its share of the compact I2 tile budget");
            used += extra;
            seen[a] = seen[b] = ends.size();
        }
        ends.push_back(items.size());
        return ends;
    }
};
} // namespace stelar::compact_tiles
