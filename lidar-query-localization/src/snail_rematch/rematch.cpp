#include "rematch.hpp"
#include <algorithm>
#include <cstdlib>
#include <limits>
#include <numeric>

namespace rematch {
namespace {
using Clock=std::chrono::steady_clock;
using Vector=Eigen::Matrix<double,15,1>;
double ms(Clock::time_point begin){return std::chrono::duration<double,std::milli>(Clock::now()-begin).count();}
struct Posterior { Cov covariance; Vector mean; };
Posterior solve(const NormalEquations& eq,const Filter& filter,const Cov& precision){
    if(eq.count<12)return {filter.P,Vector::Zero()};
    Eigen::LLT<Cov> fact(precision+eq.info);
    if(fact.info()!=Eigen::Success)throw std::runtime_error("Invalid rematch posterior");
    return {fact.solve(Cov::Identity()),fact.solve(eq.rhs.transpose())};
}
struct Hit { size_t id; PlaneMatch match; };
struct Search {
    const LocalMap& map;const Filter& filter;
    std::vector<V> candidates;
    std::vector<bool> used;
    std::vector<size_t> unused;
    Search(const LocalMap& m,const Filter& f,const std::vector<V>& points,const std::vector<size_t>& first):map(m),filter(f){
        const size_t n=std::min<size_t>(512,points.size());
        used.assign(n,false);candidates.reserve(n);unused.reserve(n);
        for(size_t id:first){
            if(id>=n || used[id])throw std::runtime_error("Invalid first-pass IDs");
            used[id]=true;
        }
        for(size_t i=0;i<n;++i){
            candidates.push_back(points[(2*i+1)*points.size()/(2*n)]);
            if(!used[i])unused.push_back(i);
        }
    }
    std::optional<PlaneMatch> query(size_t id,Result& report){
        if(used.at(id))throw std::runtime_error("Duplicate rematch query");
        used[id]=true;++report.extra;
        return map.matchPoint(candidates[id],filter);
    }
};
struct Forecast { size_t id; int sector; double gain; };
std::vector<size_t> directedOrder(const Search& s,const std::vector<Hit>& anchors,
                                 const Cov& cov,const Row& directional,const std::vector<bool>& reserved){
    std::vector<Forecast> rank;
    const M local_to_imu=s.filter.q.toRotationMatrix().transpose();
    for(size_t id:s.unused){
        if(s.used[id]||reserved[id])continue;
        double distance=25;const Hit* nearest=nullptr;
        for(const auto& a:anchors){
            const double d=(s.candidates[id]-s.candidates[a.id]).squaredNorm();
            if(d<distance){distance=d;nearest=&a;}
        }
        if(!nearest)continue;
        Row h=Row::Zero();const V normal=nearest->match.h.head<3>().transpose();
        h.head<3>()=normal.transpose();
        h.segment<3>(6)=s.candidates[id].cross(local_to_imu*normal).transpose();
        const Vector cross=cov*h.transpose();
        const double score=std::exp(-distance/25)*std::pow(directional.dot(cross),2)/(nearest->match.variance+h.dot(cross));
        const auto& q=s.candidates[id];
        int sector=std::clamp(int((std::atan2(q.y(),q.x())+pi)*12/(2*pi)),0,11);
        rank.push_back({id,sector,score});
    }
    std::stable_sort(rank.begin(),rank.end(),[](const Forecast& a,const Forecast& b){return a.gain>b.gain;});
    std::vector<size_t> order;std::array<int,12> counts{};
    for(const auto& item:rank)if(counts[item.sector]++<8)order.push_back(item.id);
    return order;
}
std::vector<size_t> spread(const std::vector<size_t>& ids,size_t count){
    std::vector<size_t> result;count=std::min(count,ids.size());result.reserve(count);
    for(size_t j=0;j<count;++j)result.push_back(ids[(2*j+1)*ids.size()/(2*count)]);
    return result;
}
std::vector<size_t> available(const Search& s,const std::vector<bool>& reserved){
    std::vector<size_t> remaining;
    for(size_t id:s.unused)if(!s.used[id]&&!reserved[id])remaining.push_back(id);
    return remaining;
}
double heldResidual(const std::vector<PlaneMatch>& check,const Vector& dx){
    double loss=0;
    for(const auto& m:check){
        const double u=(m.residual-m.h.dot(dx))/std::sqrt(m.variance);
        loss+=std::min(9.,u*u);
    }
    return std::sqrt(loss/check.size());
}
}
double support(const std::vector<PlaneMatch>& matches){
    double xx=0,yy=0,xy=0;
    for(const auto& m:matches){const double x=m.h(0),y=m.h(1);xx+=x*x;yy+=y*y;xy+=x*y;}
    return std::max(0.,.5*(xx+yy-std::hypot(xx-yy,2*xy)));
}
Settings settingsFromEnvironment(){
    Settings s;
    const std::map<std::string,Policy> policies={{"off",Policy::Off},{"diag",Policy::Diagnose},{"all",Policy::Exhaustive},
        {"fixed",Policy::Threshold},{"adaptive",Policy::Adaptive},{"yoked",Policy::QueryControl},{"timed",Policy::TimeControl}};
    if(auto p=std::getenv("B_POLICY"))s.policy=policies.at(p);
    if(auto p=std::getenv("B_SUPPORT"))s.support_cut=std::stod(p);
    if(auto p=std::getenv("B_RATE"))s.gain_per_ms=std::stod(p);
    if(auto p=std::getenv("B_EXPECT_MS"))s.expected_ms=std::stod(p);
    s.busy_ms=s.expected_ms;
    if(auto p=std::getenv("B_BUSY_MS"))s.busy_ms=std::stod(p);
    if(!std::isfinite(s.support_cut+s.gain_per_ms+s.expected_ms+s.busy_ms)||s.support_cut<0||s.gain_per_ms<0||s.expected_ms<=0||s.busy_ms<=0)
        throw std::runtime_error("Invalid rematch calibration");
    return s;
}
std::map<int,Allowance> readAllowances(const fs::path& path){
    std::map<int,Allowance> schedule;auto in=input(path);int frame,queries;double duration;
    while(in>>frame>>queries>>duration){
        if(frame<1 || queries<1 || queries>384 || !std::isfinite(duration) || duration<0 ||
           !schedule.emplace(frame,Allowance{queries,duration}).second)throw std::runtime_error("Invalid rematch control schedule");
    }
    if(!in.eof())throw std::runtime_error("Invalid schedule row");
    return schedule;
}
Result apply(const Settings& cfg,const Allowance& allowed,const std::vector<V>& points,
             const std::vector<size_t>& ids,const LocalMap& map,const Filter& filter,
             const localization::TaskProjection& task,std::vector<PlaneMatch>& matches){
    const auto begin=Clock::now();Result r;
    r.first=int(ids.size());r.initial_hits=int(matches.size());r.degraded=r.initial_hits<12;
    auto finish=[&](){r.actual_added_ms=ms(begin);return r;};
    r.support=support(matches);
    const bool control=cfg.policy==Policy::QueryControl || cfg.policy==Policy::TimeControl;
    if(cfg.policy==Policy::Off || (control && allowed.queries==0) ||
       ((cfg.policy==Policy::Adaptive || cfg.policy==Policy::Threshold) && r.support>cfg.support_cut))return finish();
    NormalEquations eq;
    for(const auto& m:matches)eq.add(m.h,m.residual,m.variance);
    const Cov precision=filter.P.llt().solve(Cov::Identity());
    const Posterior base=solve(eq,filter,precision);
    M projected=task*base.covariance*task.transpose();
    Eigen::SelfAdjointEigenSolver<M> eig(projected);
    if(eig.info()!=Eigen::Success || eig.eigenvalues()(2)<=0)throw std::runtime_error("Invalid weak direction");
    r.direction=eig.eigenvectors().col(2);Eigen::Index pivot;
    r.direction.cwiseAbs().maxCoeff(&pivot);if(r.direction(pivot)<0)r.direction=-r.direction;
    const Row direction=r.direction.transpose()*task;
    r.prior_risk=eig.eigenvalues()(2);
    auto fraction=[&](const Posterior& post){
        return std::clamp(1-direction.dot((post.covariance*direction.transpose()).eval())/r.prior_risk,0.,1.);
    };
    if(cfg.policy==Policy::Diagnose)return finish();
    Search pool(map,filter,points,ids);
    if(pool.unused.empty())return finish();
    std::vector<Hit> extra;
    auto fit=[&](size_t id){
        if(auto m=pool.query(id,r)){eq.add(m->h,m->residual,m->variance);extra.push_back({id,*m});++r.fit_hits;}
    };
    auto commit=[&](){
        for(const auto& h:extra)matches.push_back(h.match);
        r.accepted=1;r.degraded=matches.size()<12;
    };
    if(cfg.policy==Policy::Exhaustive){
        for(size_t id:pool.unused)fit(id);
        r.gain_fraction=fraction(solve(eq,filter,precision));
        r.action="exhaustive";if(!extra.empty()&&eq.count>=12)commit();return finish();
    }
    const int cap=std::min(int(pool.unused.size()),control?allowed.queries:cfg.budget);
    const int nprobe=std::min(8,cap);
    for(size_t id:spread(pool.unused,nprobe))fit(id);
    r.probe_hits=r.fit_hits;
    const Posterior probe=solve(eq,filter,precision);
    r.estimated_fraction=std::min(1.,fraction(probe)*double(cfg.budget-8)/nprobe);
    r.probe_ms=ms(begin);
    r.expected_tail_ms=r.probe_hits<=4?cfg.expected_ms:cfg.busy_ms;
    // The first eight lookups are already paid. A declined retry commits none.
    if(cap<=nprobe || (cfg.policy==Policy::Adaptive && (r.probe_hits<2 ||
        r.estimated_fraction<=cfg.gain_per_ms*r.expected_tail_ms))){
        r.action="probe_stop";return finish();
    }
    std::vector<bool> reserved(pool.candidates.size(),false);
    const auto check_ids=spread(available(pool,reserved),std::min(8,cap-nprobe));
    for(size_t id:check_ids)reserved[id]=true;
    const bool timed=cfg.policy==Policy::TimeControl;
    int fit_limit=timed?int(pool.unused.size())-nprobe-int(check_ids.size()):cap-nprobe-int(check_ids.size());
    const auto anchors=extra;
    int directed=0;
    if(cfg.policy==Policy::Adaptive){
        for(size_t id:directedOrder(pool,anchors,probe.covariance,direction,reserved)){
            if(directed>=fit_limit)break;
            fit(id);++directed;
        }
    }
    r.guided=directed;
    auto rest=available(pool,reserved);
    if(timed){
        // Nested dispersed ordering permits interruption without a dense spatial prefix.
        size_t power=1;while(power<rest.size())power*=2;
        size_t rev=0;
        for(size_t j=0;j<power;++j){
            if(ms(begin)+.025>=allowed.milliseconds)break;
            if(rev<rest.size())fit(rest[rev]);
            size_t bit=power>>1;while(bit && (rev&bit)){rev^=bit;bit>>=1;}rev^=bit;
        }
    }else{
        for(size_t id:spread(rest,fit_limit-directed))fit(id);
    }
    std::vector<PlaneMatch> check;
    for(size_t id:check_ids)if(auto m=pool.query(id,r))check.push_back(*m);
    r.check_hits=int(check.size());const Posterior trial=solve(eq,filter,precision);
    r.gain_fraction=fraction(trial);
    r.delta_position=(trial.mean-base.mean).head<3>().norm();
    r.delta_angle=(trial.mean-base.mean).segment<3>(6).norm();
    if(!check.empty()){
        r.witness_base=heldResidual(check,base.mean);r.witness_trial=heldResidual(check,trial.mean);
    }
    if(r.check_hits>=3 && r.fit_hits>=4 && eq.count>=12 && r.gain_fraction>0 &&
       r.witness_trial<=r.witness_base+.05 && r.delta_position<=.50 && r.delta_angle<=.05){
        r.action="accept";commit();
    }else r.action="revert";
    return finish();
}
void header(std::ostream& o){
    o<<"time,frame,first,initial_hits,support,wx,wy,wyaw,base_risk,estimated_fraction,actual_fraction,extra,probe_hits,fit_hits,check_hits,guided,accepted,degraded,witness_base,witness_trial,delta_p,delta_angle,added_ms,probe_ms,expected_tail_ms,action\n";
}
void write(std::ostream& o,double t,int frame,const Result& r){
    o<<t<<','<<frame<<','<<r.first<<','<<r.initial_hits<<','<<r.support<<','<<r.direction.x()<<','<<r.direction.y()<<','
     <<r.direction.z()<<','<<r.prior_risk<<','<<r.estimated_fraction<<','<<r.gain_fraction<<','<<r.extra<<','<<r.probe_hits
     <<','<<r.fit_hits<<','<<r.check_hits<<','<<r.guided<<','<<r.accepted<<','<<r.degraded<<','<<r.witness_base<<','
     <<r.witness_trial<<','<<r.delta_position<<','<<r.delta_angle<<','<<r.actual_added_ms<<','<<r.probe_ms<<','<<r.expected_tail_ms<<','<<r.action<<'\n';
}
}
