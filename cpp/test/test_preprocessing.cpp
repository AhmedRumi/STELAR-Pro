#include "stelar/preprocessing.hpp"
#include <cassert>
#include <functional>
#include <iostream>
#include <random>

int main(int argc, char **argv) {
    using namespace stelar::preprocessing;
    static_assert(family_work_admission_bytes == (256ULL << 20));
    for (auto [requested, expected] : std::vector<std::pair<int, int>>{
             {0, 1}, {1, 1}, {8, 8}, {28, 28}, {32, 32}, {64, 32}})
        assert(worker_limit(requested) == expected);
    if (argc == 4) {
        std::ifstream input(argv[1]);
        std::ofstream resolved(argv[2]), tagged(argv[3]);
        struct random_data state{};
        std::array<char, 128> seed{};
        initstate_r(233, seed.data(), seed.size(), &state);
        auto random = [&]() { int32_t value; random_r(&state, &value); return value; };
        std::string text;
        while (next_family(input, text)) {
            Family family(text);
            resolved << family.resolved();
            tagged << RootTagFamily(std::move(family)).tagged(random);
        }
        return 0;
    }
    assert(Family("[&R] (a,b,c,d);").resolved() == "((a,b):0.0,(c,d):0.0);\n");
    assert(Family("((a,b,c):2,d,e);").resolved() == "(e,((c,(a,b):0.0):2,d):0.0);\n");
    assert(Family("('a,b':1,'c''d':2,a[foo[bar]]:3);").resolved() ==
        "(a[foo[bar]]:3,('a,b':1,'c''d':2):0.0);\n");
    for (const char *bad : {"((a,b);", "(a);", "(a,'b);", "(a,[x);", "(a,b));"}) {
        bool failed = false;
        try { std::istringstream input(bad); std::string text; next_family(input, text); Family f(text); }
        catch (const std::invalid_argument &) { failed = true; }
        assert(failed);
    }
    // Rooting scores from distinct-species counts equal the species-set
    // scores on every directed node, and the printed rootings are the same.
    {
        std::mt19937 gen(7);
        size_t trees = 0, nodes = 0;
        for (int round = 0; round < 3000; ++round) {
            const int leaves = 2 + int(gen() % (round < 2000 ? 40 : 400));
            const int species = 1 + int(gen() % (round % 3 == 0 ? 3 : leaves + 2));
            const bool polytomies = round % 5 == 0;
            std::function<std::string(int)> build = [&](int count) -> std::string {
                std::string length = ":" + std::to_string(gen() % 1000) + "." +
                                     std::to_string(gen() % 1000);
                if (count == 1)
                    return "s" + std::to_string(gen() % species) + "_" +
                           std::to_string(gen() % 5) + length;
                int parts = polytomies && count > 2 && gen() % 4 == 0 ? 3 : 2;
                std::string text = "(";
                int left = count;
                for (int p = 0; p < parts; ++p) {
                    int take = p + 1 == parts ? left : 1 + int(gen() % (left - (parts - p - 1)));
                    left -= take;
                    text += (p ? "," : "") + build(take);
                }
                return text + ")" + length;
            };
            std::string tree = build(leaves) + ";";
            // the labels name species: strip the copy suffix
            std::string text;
            for (size_t i = 0; i < tree.size(); ++i) {
                if (tree[i] == '_') { i += 1; continue; }
                text += tree[i];
            }
            RootTagFamily counts(Family(text), RootTagFamily::Scorer::COUNTS);
            RootTagFamily sets(Family(text), RootTagFamily::Scorer::BITSETS);
            RootTagFamily verified(Family(text), RootTagFamily::Scorer::VERIFY);
            assert(counts.nodes.size() == sets.nodes.size());
            for (size_t i = 0; i < counts.nodes.size(); ++i) {
                assert(counts.nodes[i].score == sets.nodes[i].score);
                assert(counts.nodes[i].duplication == sets.nodes[i].duplication);
            }
            struct random_data a{}, b{};
            std::array<char, 128> sa{}, sb{};
            initstate_r(233 + round, sa.data(), sa.size(), &a);
            initstate_r(233 + round, sb.data(), sb.size(), &b);
            auto ra = [&]() { int32_t v; random_r(&a, &v); return v; };
            auto rb = [&]() { int32_t v; random_r(&b, &v); return v; };
            assert(counts.tagged(ra) == sets.tagged(rb));
            ++trees;
            nodes += counts.nodes.size();
        }
        std::cout << "Rooting scores from distinct-species counts equal species sets: " << trees
                  << " trees, " << nodes << " directed nodes\n";
    }
    struct random_data state{};
    std::array<char, 128> seed{};
    initstate_r(233, seed.data(), seed.size(), &state);
    std::srand(233);
    for (int i = 0; i < 100000; ++i) {
        int32_t value; random_r(&state, &value);
        assert(value == std::rand());
    }
    std::cout << "Preprocessing resolver/stream/RNG checks passed\n";
}
