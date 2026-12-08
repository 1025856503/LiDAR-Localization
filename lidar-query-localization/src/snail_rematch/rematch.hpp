#pragma once
#include "staged_matching.hpp"
#include <chrono>

namespace rematch {
enum class Policy { Off, Diagnose, Exhaustive, Threshold, Adaptive, QueryControl, TimeControl };
struct Settings {
    Policy policy=Policy::Off;
    double support_cut=8.0, gain_per_ms=0.0, expected_ms=1.0, busy_ms=1.0;
    int budget=64;
};
struct Allowance { int queries=0; double milliseconds=0; };
struct Result {
    int first=0,initial_hits=0,extra=0,probe_hits=0,fit_hits=0,check_hits=0,guided=0,accepted=0,degraded=0;
    double support=0,prior_risk=0,estimated_fraction=0,gain_fraction=0,actual_added_ms=0;
    double probe_ms=0,expected_tail_ms=0;
    double witness_base=-1,witness_trial=-1,delta_position=0,delta_angle=0;
    Eigen::Vector3d direction=Eigen::Vector3d::Zero();
    std::string action="keep";
};
double support(const std::vector<PlaneMatch>& matches);
Settings settingsFromEnvironment();
std::map<int,Allowance> readAllowances(const fs::path& path);
Result apply(const Settings& settings,const Allowance& allowance,const std::vector<V>& points,
             const std::vector<size_t>& first_ids,const LocalMap& map,const Filter& filter,
             const localization::TaskProjection& task,std::vector<PlaneMatch>& matches);
void header(std::ostream& out);
void write(std::ostream& out,double time,int frame,const Result& result);
}
