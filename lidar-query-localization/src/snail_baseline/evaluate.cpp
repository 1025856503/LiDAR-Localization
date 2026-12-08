#include "baseline.hpp"
#include <iostream>
#include <numeric>
struct TimedPose:Pose{double t;};
std::vector<TimedPose> loadPoses(const fs::path& path){
    auto in=input(path);std::string line;std::getline(in,line);
    std::vector<TimedPose> rows;
    while(std::getline(in,line)){
        if(line.empty())continue;std::replace(line.begin(),line.end(),',',' ');std::istringstream s(line);
        TimedPose x;
        if(!(s>>x.t>>x.p.x()>>x.p.y()>>x.p.z()>>x.q.x()>>x.q.y()>>x.q.z()>>x.q.w())||
            !x.p.allFinite()||std::abs(x.q.norm()-1)>0.001||(!rows.empty()&&x.t<=rows.back().t))
            throw std::runtime_error("Invalid trajectory row "+path.string());
        x.q.normalize();rows.push_back(x);
    }
    if(rows.size()<2)throw std::runtime_error("Insufficient poses");return rows;
}
double heading(const Q& q){const V car_forward=q*V(0,-1,0);return std::atan2(car_forward.y(),car_forward.x());}
struct Pair{double t;Pose est,ref;};
double rms(const std::vector<double>& v){
    if(v.empty())throw std::runtime_error("Empty evaluation interval");
    return std::sqrt(std::inner_product(v.begin(),v.end(),v.begin(),0.)/v.size());
}
double p95(std::vector<double> v){std::sort(v.begin(),v.end());return v.at(size_t(ceil(.95*v.size()))-1);}
int main(int argc,char** argv)try{
    if(argc!=4 && argc!=5)throw std::runtime_error("Usage: evaluate trajectory tls_reference output_directory [score_from_unix]");
    auto est=loadPoses(argv[1]),ref=loadPoses(argv[2]);fs::path out=argv[3];std::vector<Pair> pairs;
    size_t j=1;
    for(auto& r:ref){
        while(j<est.size()&&est[j].t<r.t)++j;if(j==est.size())break;
        const auto& a=est[j-1];const auto& b=est[j];
        if(r.t<a.t||b.t-a.t>0.15)continue;
        double u=(r.t-a.t)/(b.t-a.t);
        pairs.push_back({r.t,{(1-u)*a.p+u*b.p,a.q.slerp(u,b.q)},r});
    }
    if(pairs.size()<25)throw std::runtime_error("Insufficient overlap");
    const double limit=pairs.front().t+2;double ss=0,cc=0;V pc=V::Zero(),pr=V::Zero();int n=0;
    for(auto& s:pairs){if(s.t>=limit)break;
        double h=heading(s.ref.q)-heading(s.est.q);ss+=sin(h);cc+=cos(h);pc+=s.est.p;pr+=s.ref.p;++n;}
    if(n<10)throw std::runtime_error("Insufficient initial alignment samples");
    const double angle=atan2(ss,cc);Q rot(Eigen::AngleAxisd(angle,V::UnitZ()));
    V trans=(pr-rot*pc)/n;
    std::vector<double> xy,yaws,dpos,dang;
    auto errors=output(out/"errors.csv");errors<<"time,horizontal_m,heading_deg\n";
    const double score_from=argc==5?std::max(limit,std::stod(argv[4])):limit;
    size_t k=0;
    double first_scored=0;
    for(auto& s:pairs){
        if(s.t<score_from)continue;
        if(xy.empty())first_scored=s.t;
        V delta=rot*s.est.p+trans-s.ref.p;
        double yaw=std::abs(std::remainder(heading(rot*s.est.q)-heading(s.ref.q),2*pi))*180/pi;
        xy.push_back(delta.head<2>().norm());yaws.push_back(yaw);
        errors<<s.t<<','<<xy.back()<<','<<yaw<<'\n';
        while(k+1<pairs.size()&&std::abs(s.t-pairs[k+1].t-1)<std::abs(s.t-pairs[k].t-1))++k;
        auto& a=pairs[k];
        if(a.t<score_from||std::abs(s.t-a.t-1)>0.035)continue;
        dpos.push_back(((a.est.q.conjugate()*(s.est.p-a.est.p))-(a.ref.q.conjugate()*(s.ref.p-a.ref.p))).norm());
        dang.push_back((a.est.q.conjugate()*s.est.q).angularDistance(a.ref.q.conjugate()*s.ref.q)*180/pi);
    }
    auto report=output(out/"metrics.txt");
    report<<"reference_rows "<<ref.size()<<"\nmatched "<<pairs.size()<<"\nalignment_frames "<<n
          <<"\nscored "<<xy.size()<<"\nscore_start "<<first_scored<<"\nscore_end "<<pairs.back().t
          <<"\nyaw_alignment_deg "<<angle*180/pi<<"\ntranslation "<<trans.transpose()
          <<"\nhorizontal_rmse_m "<<rms(xy)<<"\nhorizontal_p95_m "<<p95(xy)
          <<"\nheading_rmse_deg "<<rms(yaws)<<"\nheading_p95_deg "<<p95(yaws)
          <<"\nrpe_1s_pairs "<<dpos.size()<<"\nrpe_1s_translation_rmse_m "<<rms(dpos)
          <<"\nrpe_1s_rotation_rmse_deg "<<rms(dang)<<'\n';
    std::cout<<"PASS TLS evaluation: n="<<xy.size()<<" horizontal_rmse_m="<<rms(xy)
             <<" heading_rmse_deg="<<rms(yaws)<<'\n';
    return 0;
}catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
