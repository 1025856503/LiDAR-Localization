#pragma once
#include "baseline.hpp"
#include "risk_selection.hpp"

struct Chosen {
    NormalEquations obs;
    std::vector<size_t> indices;
};
Chosen choose(const std::vector<PlaneMatch>& pool, size_t k, SelectionMode mode,
              const Cov& scoring_prior, const localization::TaskProjection& task);
double projectedRisk(const Cov& p, const localization::TaskProjection& task);
void auditCommonPool(std::ostream& out, double time, size_t k, const std::vector<PlaneMatch>& pool,
                     const Cov& prior, const Cov& fixed, const localization::TaskProjection& task);
