#pragma once
#include "joint_risk.hpp"
#include "gnss_return.hpp"
#include <cstdint>
#include <type_traits>

// Local analysis format, version 1, little-endian Windows x64. Only fixed-size
// scalar fields are persisted; no Eigen padding, addresses or STL layouts.
struct CheckpointCursor {
    size_t lidar=0,imu=0,gnss=0,radar=0;
    int frames=0;
};

template<bool reading> class StateArchive {
    using Stream=std::conditional_t<reading,std::ifstream,std::ofstream>;
    Stream file;
    void bytes(char* data,size_t length){
        if constexpr(reading)file.read(data,length);
        else file.write(data,length);
    }
public:
    explicit StateArchive(const fs::path& path):file(path,std::ios::binary){
        if(!file)throw std::runtime_error("Cannot open checkpoint "+path.string());
        file.exceptions(std::ios::failbit|std::ios::badbit);
    }
    template<class X> void value(X& x){
        if constexpr(std::is_arithmetic_v<X>)bytes(reinterpret_cast<char*>(&x),sizeof(x));
        else bytes(reinterpret_cast<char*>(x.data()),sizeof(typename X::Scalar)*x.size());
    }
    template<class... X> void fields(X&... x){(value(x),...);}
    void identity(const std::string& seq,double t){
        const std::string expected="SNAIL-SNAPSHOT-1/"+seq;
        std::string actual=expected;
        double init=t;
        bytes(actual.data(),actual.size());value(init);
        if(actual!=expected || init!=t)throw std::runtime_error("Wrong sequence or checkpoint version");
    }
    template<class Alignment>
    void state(CheckpointCursor& c,Filter& f,GlobalAlignment& g,JointRisk& j,GnssReturn& ret,
               Alignment& alignment,LocalMap& map,Cov& fixed,Task& offset){
        fields(c.lidar,c.imu,c.gnss,c.radar,c.frames);
        fields(f.t,f.p,f.q.coeffs(),f.v,f.bg,f.ba,f.P);
        fields(g.time,g.pivot,g.position,g.yaw,g.covariance,j.cross);
        fields(alignment.time,alignment.local_from_enu,alignment.samples,alignment.sin_sum,alignment.cos_sum);
        fields(fixed,offset,ret.last_valid,ret.armed);
        size_t recent=ret.recent.size();value(recent);
        if(recent>10000)throw std::runtime_error("Invalid GNSS history length");
        if constexpr(reading)ret.recent.resize(recent);
        for(auto& e:ret.recent)fields(e.t,e.observed,e.predicted,e.variance);
        size_t size=map.cells.size();value(size);
        if(size>2000000)throw std::runtime_error("Invalid checkpoint map size");
        auto voxel=[&](Voxel& v){fields(v.n,v.mean,v.scatter,v.normal,v.plane);};
        if constexpr(reading){
            map.cells.clear();
            for(size_t i=0;i<size;++i){
                Key key;fields(key[0],key[1],key[2]);
                auto it=map.cells.try_emplace(key);
                if(!it.second)throw std::runtime_error("Duplicate checkpoint map cell");
                voxel(it.first->second);
            }
            if(file.peek()!=std::char_traits<char>::eof())throw std::runtime_error("Trailing checkpoint bytes");
        }else{
            for(auto& entry:map.cells){
                Key key=entry.first;fields(key[0],key[1],key[2]);voxel(entry.second);
            }
        }
    }
};
