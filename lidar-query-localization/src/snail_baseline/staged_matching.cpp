#include "staged_matching.hpp"
#include <chrono>
#include <numeric>

QueryResult stagedQueries(const std::vector<V>& points,const LocalMap& map,const Filter& f,
                         const Cov& prior,const localization::TaskProjection& task,
int budget,int probes,bool uniform_only,std::ostream* audit,double time,bool inspect_heads,bool local_proxy,bool geometry_only,bool logdet,
bool explore_only,bool stratified,const localization::TaskProjection* weak_task,std::vector<size_t>* query_ids){
    using Clock=std::chrono::steady_clock;
    if(budget<1 || probes<1 || budget>512)throw std::invalid_argument("Query budget");
    QueryResult result;
    const size_t n=std::min<size_t>(512,points.size());
    budget=std::min<int>(budget,int(n));probes=std::min(probes,budget);
    std::vector<V> q;for(size_t j=0;j<n;++j)q.push_back(points[(2*j+1)*points.size()/(2*n)]);
    if(uniform_only){
        for(int j=0;j<budget;++j){
            size_t i=(2*size_t(j)+1)*n/(2*budget);
            if(query_ids)query_ids->push_back(i);
            auto match=map.matchPoint(q[i],f);
            ++result.queries;if(match)result.matches.push_back(*match);
        }
        return result;
    }
    std::vector<std::optional<PlaneMatch>> matched(n);
    std::vector<bool> visited(n,false);
    struct Sector {V normal=V::Zero();double variance=0.0625;bool known=false;V anchor=V::Zero();std::vector<size_t> ids;size_t cursor=0;};
    std::array<Sector,36> sectors;
    auto group=[&](size_t i){
        int az=std::clamp(int((std::atan2(q[i].y(),q[i].x())+pi)*12/(2*pi)),0,11);
        double range=q[i].norm();return az*3+(range<10?0:range<25?1:2);
    };
    // Bit-reversed order offers dispersed deterministic exploration.
    auto reverseBits=[](unsigned v){unsigned r=0;for(int b=0;b<9;++b){r=(r<<1)|(v&1);v>>=1;}return r;};
    std::vector<size_t> dispersed;
    for(unsigned j=0;j<512;++j){auto i=reverseBits(j);if(i<n)dispersed.push_back(i);}
    for(auto i:dispersed)sectors[group(i)].ids.push_back(i);
    struct Source {V point,normal;double variance;};
    std::vector<Source> sources;
    std::array<int,36> attempts{},hits{};
    struct Proxy {V normal,anchor;double variance=0,confidence=0;bool valid=false;};
    auto proxy=[&](size_t i){
        const auto& sector=sectors[group(i)];
        Proxy p{sector.normal,sector.anchor,sector.variance,1,sector.known};
        if(!local_proxy)return p;
        p.valid=false;
        std::array<double,3> distance{INFINITY,INFINITY,INFINITY};
        std::array<int,3> nearest{-1,-1,-1};
        for(size_t j=0;j<sources.size();++j){
            double d=(q[i]-sources[j].point).squaredNorm();
            for(int k=0;k<3;++k)if(d<distance[k]){
                for(int l=2;l>k;--l){distance[l]=distance[l-1];nearest[l]=nearest[l-1];}
                distance[k]=d;nearest[k]=int(j);break;
            }
        }
        if(nearest[1]<0 || distance[1]>25)return p;
        const auto& near=sources[nearest[0]];
        int support=0,consistent=0;
        for(int k=0;k<3;++k)if(nearest[k]>=0 && distance[k]<=25){
            ++support;
            consistent+=std::abs(near.normal.dot(sources[nearest[k]].normal))>=std::cos(pi/6);
        }
        double coherence=double(consistent)/support;
        p.normal=near.normal;p.anchor=near.point;p.variance=near.variance;
        p.confidence=std::exp(-distance[0]/25)*coherence*coherence*
                     (hits[group(i)]+1.)/(attempts[group(i)]+2.);
        p.valid=consistent>=2 && p.confidence>=0.25;
        return p;
    };
    Cov scoring=prior;
    const localization::TaskProjection* scoring_task=&task;
    Eigen::Matrix2d probe_gram=Eigen::Matrix2d::Zero();
    auto gain=[&](const Row& h,double variance){
        const Eigen::Matrix<double,15,1> cross=scoring*h.transpose();
        return ((*scoring_task)*cross).squaredNorm()/(variance+h.dot(cross));
    };
    auto record=[&](size_t i,int role,const std::optional<PlaneMatch>& real){
        if(!audit)return;
        const auto s=proxy(i);double predicted=NAN,angle=NAN,actual=0;
        if(s.valid){
            Row h=Row::Zero();h.head<3>()=s.normal.transpose();
            h.segment<3>(6)=q[i].cross(f.q.conjugate()*s.normal).transpose();
            predicted=geometry_only?s.confidence:logdet?s.confidence*std::log1p(h.dot(scoring*h.transpose())/s.variance):s.confidence*gain(h,s.variance);
            if(real)angle=acos(std::clamp(std::abs(s.normal.dot(real->h.head<3>().transpose())),0.,1.))*180/pi;
        }
        if(real)actual=gain(real->h,real->variance);
        *audit<<time<<','<<result.queries<<','<<i<<','<<role<<','<<group(i)<<','<<q[i].norm()<<','
              <<atan2(q[i].z(),q[i].head<2>().norm())*180/pi<<','<<s.valid<<','<<bool(real)<<','
              <<predicted<<','<<actual<<','<<angle<<','<<(s.valid?(q[i]-s.anchor).norm():NAN)<<'\n';
    };
    auto query=[&](size_t i,int role=0){
        if(visited[i])throw std::runtime_error("Duplicate query");
        if(query_ids)query_ids->push_back(i);
        visited[i]=true;++result.queries;matched[i]=map.matchPoint(q[i],f);
        record(i,role,matched[i]);
        ++attempts[group(i)];
        if(!matched[i])return;
        if(role==0 && (weak_task || query_ids)){
            Eigen::Vector2d normal=matched[i]->h.head<2>().transpose();
            probe_gram.noalias()+=normal*normal.transpose();
        }
        ++hits[group(i)];
        if(local_proxy)sources.push_back({q[i],matched[i]->h.head<3>().transpose(),matched[i]->variance});
        auto& sector=sectors[group(i)];sector.normal=matched[i]->h.head<3>().transpose();
        sector.variance=matched[i]->variance;sector.known=true;sector.anchor=q[i];
        if(geometry_only && !audit)return;
        const auto begin=Clock::now();
        const auto& m=*matched[i];
        Eigen::Matrix<double,15,1> cross=scoring*m.h.transpose();
        const double variance=m.variance+m.h.dot(cross);
        scoring.noalias()-=cross*cross.transpose()/variance;
        result.score_ms+=std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
    };
    const M local_from_imu=f.q.toRotationMatrix();
    auto finishProbes=[&](){
        result.probes=result.queries;
        for(const auto& m:matched)result.probe_matches+=m.has_value();
        if((weak_task || query_ids) && result.probe_matches){
            const double discriminant=std::hypot(probe_gram(0,0)-probe_gram(1,1),2*probe_gram(0,1));
            result.probe_lambda_min=std::max(0.,(probe_gram.trace()-discriminant)/(2*result.probe_matches));
            if(weak_task && result.probe_matches>=6 && result.probe_lambda_min<.10){
                scoring_task=weak_task;result.used_weak_task=true;
            }
        }
    };
    auto utility=[&](size_t i,const Proxy& estimated){
        if(geometry_only)return estimated.confidence;
        Row h=Row::Zero();h.head<3>()=estimated.normal.transpose();
        h.segment<3>(6)=q[i].cross(local_from_imu.transpose()*estimated.normal).transpose();
        const Eigen::Matrix<double,15,1> cross=scoring*h.transpose();
        const double projected=h.dot(cross);
        return estimated.confidence*(logdet?std::log1p(projected/estimated.variance):
            ((*scoring_task)*cross).squaredNorm()/(estimated.variance+projected));
    };
    if(stratified){
        // One query per contiguous acquisition-index stratum. The midpoint is
        // the uniform comparator. Probes are a subset of those same midpoints.
        std::vector<bool> sampled(budget,false);
        auto midpoint=[&](size_t slot){return (2*slot+1)*n/(2*budget);};
        for(int j=0;j<probes;++j){
            size_t slot=(2*size_t(j)+1)*budget/(2*probes);
            query(midpoint(slot));sampled[slot]=true;
        }
        finishProbes();
        for(int slot=0;slot<budget;++slot){
            if(sampled[slot])continue;
            const size_t middle=midpoint(slot);
            size_t chosen=middle;bool guided=false;
            if(!explore_only && (result.queries-probes)%2==0){
                const auto begin=Clock::now();
                double best=-1;
                const size_t first=slot==0?0:(midpoint(slot-1)+middle+1)/2;
                const size_t end=slot+1==budget?n:(midpoint(slot+1)+middle+1)/2;
                for(size_t i=first;i<end;++i){
                    auto p=proxy(i);
                    if(!p.valid)continue;
                    const double s=utility(i,p);
                    if(s>best || (s==best && i==middle)){best=s;chosen=i;guided=true;}
                }
                result.score_ms+=std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
            }
            if(guided)++result.directed;else ++result.exploration;
            query(chosen,guided?1:2);
        }
    }else{
        for(int j=0;j<probes;++j)query((2*size_t(j)+1)*n/(2*probes));
        finishProbes();
        size_t exploration_cursor=0;
        while(result.queries<budget){
            size_t selected=n;
            if(!explore_only && (result.queries-probes)%2==0){
                const auto begin=Clock::now();double best=-1;
                for(auto& sector:sectors){
                    while(sector.cursor<sector.ids.size() && visited[sector.ids[sector.cursor]])++sector.cursor;
                    if(sector.cursor==sector.ids.size())continue;
                    size_t i=sector.ids[sector.cursor];
                    const auto estimated=proxy(i);
                    if(!estimated.valid)continue;
                    const double score=utility(i,estimated);
                    if(inspect_heads && audit)record(i,3,map.matchPoint(q[i],f));
                    if(score>best){best=score;selected=i;}
                }
                result.score_ms+=std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
            }
            const bool guided=selected!=n;
            if(selected==n){
                while(exploration_cursor<dispersed.size() && visited[dispersed[exploration_cursor]])++exploration_cursor;
                if(exploration_cursor==dispersed.size())break;
                selected=dispersed[exploration_cursor++];++result.exploration;
            }else ++result.directed;
            query(selected,guided?1:2);
        }
    }
    for(const auto& m:matched)if(m)result.matches.push_back(*m);
    if(result.queries!=budget)throw std::runtime_error("Query budget not filled");
    return result;
}
