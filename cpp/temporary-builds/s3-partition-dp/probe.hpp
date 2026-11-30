#pragma once
#include "stelar/core.hpp"
namespace stelar {
struct PreparedRound {
    Tree backbone;
    std::vector<Id> selected;
    std::vector<std::vector<Id>> groups;
};
PreparedRound production_prepared_round(const std::vector<Tree> &, const Registry &,
                                        const Config &);
}
