#include "comparison.hpp"
#include <numeric>

Chosen choose(const std::vector<PlaneMatch>& pool, size_t k, SelectionMode mode,
              const Cov& prior, const localization::TaskProjection& task) {
    Chosen chosen;
    k=std::min(k,pool.size());
    chosen.indices.reserve(k);
    if(mode==SelectionMode::Uniform || k==pool.size()) {
        for(size_t j=0;j<k;++j)chosen.indices.push_back((2*j+1)*pool.size()/(2*k));
    } else {
        std::vector<localization::Candidate> candidates;
        candidates.reserve(pool.size());
        for(const auto& m:pool)candidates.push_back({m.h,m.variance});
        auto selection=localization::selectPoints(prior,task,candidates,k);
        for(const auto& point:selection.points)chosen.indices.push_back(point.candidate_index);
    }
    for(size_t i:chosen.indices){
        const auto& m=pool[i];
        chosen.obs.add(m.h,m.residual,m.variance);
    }
    return chosen;
}
double projectedRisk(const Cov& p,const localization::TaskProjection& task) {
    return (task*p*task.transpose()).trace();
}
void auditCommonPool(std::ostream& out,double t,size_t k,const std::vector<PlaneMatch>& pool,
                     const Cov& prior,const Cov& fixed,const localization::TaskProjection& task) {
    auto uniform=choose(pool,k,SelectionMode::Uniform,prior,task);
    auto frozen=choose(pool,k,SelectionMode::Fixed,fixed,task);
    auto live=choose(pool,k,SelectionMode::Live,prior,task);
    std::vector<bool> selected(pool.size(),false);
    for(auto i:frozen.indices)selected[i]=true;
    size_t overlap=0;for(auto i:live.indices)overlap+=selected[i];
    const Cov precision=prior.llt().solve(Cov::Identity());
    auto reduction=[&](const Chosen& c){
        const Cov post=(precision+c.obs.info).llt().solve(Cov::Identity());
        return projectedRisk(prior-post,task);
    };
    out<<t<<','<<pool.size()<<','<<live.indices.size()<<','<<overlap<<','<<projectedRisk(prior,task)
       <<','<<reduction(uniform)<<','<<reduction(frozen)<<','<<reduction(live)<<'\n';
}
