#include "baseline.hpp"
#include <cstring>
namespace reliability { extern double lidar_scale; extern bool sparse_laser,noisy_laser; }
#include <unordered_set>

namespace {
struct Payload{int n;std::vector<char> bytes;};
Payload readPCD(const fs::path& file,bool laser){
    const bool eagle=!laser && file.parent_path().filename()=="pcl";
    auto in=input(file);std::string line;int n=0;bool fields=false,types=false,sizes=false,counts=false,binary=false;
    while(std::getline(in,line)){
        if(!line.empty()&&line.back()=='\r')line.pop_back();
        if(line.rfind("FIELDS ",0)==0) fields=eagle?line=="FIELDS x y z Doppler Range Power Alpha Beta rangeAccu aziAccu eleAccu dopplerAccu recoveredSpeed dotFlags denoiseFlag historyFrameFlag dopplerCorrectionFlag":(line==(laser?"FIELDS x y z intensity timestamp ring":"FIELDS x y z doppler intensity range_std azimuth_std elevation_std doppler_std"));
        if(line.rfind("TYPE ",0)==0) types=eagle?line=="TYPE F F F F F F F F F F F F F F F F F":(line==(laser?"TYPE F F F F F U":"TYPE F F F F F F F F F"));
        if(line.rfind("SIZE ",0)==0) sizes=eagle?line=="SIZE 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4":(line==(laser?"SIZE 4 4 4 4 8 2":"SIZE 4 4 4 4 4 4 4 4 4"));
        if(line.rfind("COUNT ",0)==0) counts=eagle?line=="COUNT 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1":(line==(laser?"COUNT 1 1 1 1 1 1":"COUNT 1 1 1 1 1 1 1 1 1"));
        if(line.rfind("POINTS ",0)==0)n=std::stoi(line.substr(7));
        if(line.rfind("DATA ",0)==0){binary=line=="DATA binary";break;}
    }
    if(!fields||!types||!sizes||!counts||!binary||n<0||(!eagle&&n==0)||n>1000000)throw std::runtime_error("PCD schema "+file.string());
    Payload out{n,std::vector<char>(size_t(n)*(laser?26:(eagle?68:36)))};
    if(!in.read(out.bytes.data(),out.bytes.size()))throw std::runtime_error("Truncated PCD "+file.string());
    return out;
}
template<class S>S value(const char* p){S x;std::memcpy(&x,p,sizeof(S));return x;}
Key key(const V& p,double size){return {int(std::floor(p.x()/size)),int(std::floor(p.y()/size)),int(std::floor(p.z()/size))};}
struct KeyHash{
    size_t operator()(const Key& k)const{return size_t(unsigned(k[0])*73856093u ^ unsigned(k[1])*19349663u ^ unsigned(k[2])*83492791u);}
};
}
Scan readLaser(const fs::path& file){
    auto data=readPCD(file,true);Scan scan{{},INFINITY,-INFINITY};
    std::unordered_set<Key,KeyHash> seen; seen.reserve(14000);
    for(int i=0;i<data.n;++i){
        const char* p=&data.bytes[26*i];const double t=value<double>(p+16);
        if(!std::isfinite(t))throw std::runtime_error("Nonfinite laser time");
        scan.start=std::min(scan.start,t);scan.end=std::max(scan.end,t);
        if(reliability::sparse_laser && value<uint16_t>(p+24)%2)continue;
        V q(value<float>(p),value<float>(p+4),value<float>(p+8));
        if(!q.allFinite()||q.squaredNorm()<4||q.squaredNorm()>75*75)continue;
        if(reliability::noisy_laser){uint32_t h=uint32_t(i)*2654435761u+uint32_t(std::fmod(t,1024.)*1000.);h^=h>>16;q+=q.normalized()*(.04*std::sqrt(12.)*(double(h)/4294967296.-.5));}
        if(seen.insert(key(q,0.35)).second)scan.points.push_back({q,t});
    }
    if(scan.end-scan.start>0.12||scan.end-scan.start<0.075||std::abs(scan.start-std::stod(file.stem().string()))>0.01)
        throw std::runtime_error("Unexpected scan interval "+file.string());
    return scan;
}
std::vector<RadarPoint> readRadar(const fs::path& file){
    const bool eagle=file.parent_path().filename()=="pcl";auto data=readPCD(file,false);std::vector<RadarPoint> points;
    for(int i=0;i<data.n;++i){
        const char* p=&data.bytes[(eagle?68:36)*i];
        RadarPoint pt{{value<float>(p),value<float>(p+4),value<float>(p+8)},value<float>(p+12),eagle?0.f:value<float>(p+32)};
        if(pt.q.allFinite()&&pt.q.norm()>2&&std::isfinite(pt.doppler)&&std::isfinite(pt.sigma)&&pt.sigma>=0)points.push_back(pt);
    }
    return points;
}

void LocalMap::insert(const std::vector<V>& points,const Filter& f,int frame){
    std::unordered_set<Key,KeyHash> changed;
    const M R=f.q.toRotationMatrix();
    for(const V& q:points){
        const V world=R*q+f.p;const Key k=key(world,1.5);
        auto& c=cells[k];if(c.n>=300)continue;
        const V delta=world-c.mean;c.mean+=delta/(++c.n);c.scatter+=delta*(world-c.mean).transpose();
        changed.insert(k);
    }
    for(const auto& k:changed){
        auto& c=cells.at(k);if(c.n<6)continue;
        Eigen::SelfAdjointEigenSolver<M> eig(c.scatter/c.n);
        const auto& val=eig.eigenvalues();
        c.plane=eig.info()==Eigen::Success && val(1)>0.018 && val(0)<0.12*val(1);
        if(c.plane)c.normal=eig.eigenvectors().col(0);
    }
    if(frame%50==0){
        for(auto it=cells.begin();it!=cells.end();){
            if((it->second.mean-f.p).squaredNorm()>85*85)it=cells.erase(it);else ++it;
        }
    }
}
std::optional<PlaneMatch> LocalMap::matchPoint(const V& q,const Filter& f) const{
    const M R=f.q.toRotationMatrix();
    V world=R*q+f.p;Key k=key(world,1.5);
    const Voxel* best=nullptr;double distance=1.5*1.5;
    for(int x=-1;x<=1;++x)for(int y=-1;y<=1;++y)for(int z=-1;z<=1;++z){
        auto it=cells.find({k[0]+x,k[1]+y,k[2]+z});if(it==cells.end()||!it->second.plane)continue;
        double d=(world-it->second.mean).squaredNorm();if(d<distance){distance=d;best=&it->second;}
    }
    if(!best)return std::nullopt;
    double r=best->normal.dot(best->mean-world);
    if(std::abs(r)>0.35)return std::nullopt;
    Row h=Row::Zero();h.head<3>()=best->normal.transpose();
    h.segment<3>(6)=q.cross(R.transpose()*best->normal).transpose();
    // Conservative residual floor, shared by uniform and staged query policies.
    const double variance=0.25*0.25*reliability::lidar_scale;
    if(r*r>6.63*((h*f.P*h.transpose()).value()+variance))return std::nullopt;
    return PlaneMatch{h,r,variance*std::max(1.0,std::abs(r)/0.12)};
}
std::vector<PlaneMatch> LocalMap::candidates(const std::vector<V>& points,const Filter& f,int budget) const{
    std::vector<PlaneMatch> obs;obs.reserve(budget);
    const size_t count=std::min(points.size(),size_t(budget));
    for(size_t j=0;j<count;++j){
        auto match=matchPoint(points[(2*j+1)*points.size()/(2*count)],f);
        if(match)obs.push_back(*match);
    }
    return obs;
}
