#pragma once
#include "comparison.hpp"
struct QueryResult {
    std::vector<PlaneMatch> matches;
    int queries=0, probes=0, directed=0, exploration=0, probe_matches=0;
    double score_ms=0;
    double probe_lambda_min=0;
    bool used_weak_task=false;
};
// Uses one shared 512-point universe and never queries a point twice.
QueryResult stagedQueries(const std::vector<V>& points,const LocalMap& map,const Filter& f,
                         const Cov& scoring_prior,const localization::TaskProjection& task,
int query_budget,int probe_budget,bool uniform_only,
                         std::ostream* audit=nullptr,double time=0,bool inspect_heads=false,bool local_proxy=false,bool geometry_only=false,bool logdet=false,
                         bool explore_only=false,bool stratified=false,
                         const localization::TaskProjection* weak_task=nullptr,std::vector<size_t>* query_ids=nullptr);
