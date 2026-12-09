#include "stelar/preprocessing.hpp"
#include <cassert>
#include <iostream>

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
