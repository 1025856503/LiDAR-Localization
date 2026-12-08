#pragma once
#include "baseline.hpp"
#include <deque>

// Optional absolute-position reacquisition after an observed gap in valid fixes.
// A constant position offset cancels from the relative-motion check. Persistent
// common-mode GNSS biases therefore cannot be diagnosed by this check alone.
struct GnssReturn {
    struct Evidence {double t;V observed, predicted, variance;};
    std::deque<Evidence> recent;
    double last_valid=0;
    bool armed=false;
    void interrupted(){recent.clear();}
    bool confirm(double t,const V& observed,const V& predicted,const V& variance,
                 bool quality_ok,bool ordinary_accepted){
        if(t-last_valid>=10 && last_valid>0)armed=true;
        last_valid=t;
        if(ordinary_accepted)armed=false;
        if(!armed || !quality_ok){recent.clear();return false;}
        if(!recent.empty() && t-recent.back().t>1.5)recent.clear();
        while(!recent.empty() && t-recent.front().t>10)recent.pop_front();
        const V offset=observed-predicted;
        const bool disagrees=std::any_of(recent.begin(),recent.end(),[&](const Evidence& p){
            const V diff=offset-(p.observed-p.predicted);
            const double disagreement=(diff.array().square()/(variance+p.variance).array()).sum();
            return disagreement>16.27;
        });
        if(disagrees)recent.clear();
        bool supported=recent.size()>=5 && t-recent.front().t>=2 &&
            (observed-recent.front().observed).head<2>().norm()>=3 &&
            (predicted-recent.front().predicted).head<2>().norm()>=3;
        if(supported){recent.clear();armed=false;return true;}
        recent.push_back({t,observed,predicted,variance});
        return false;
    }
};
