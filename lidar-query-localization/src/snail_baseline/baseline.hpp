#pragma once
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <array>
#include <vector>
#include <map>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <optional>
namespace fs=std::filesystem;
using V=Eigen::Vector3d;
using M=Eigen::Matrix3d;
using Q=Eigen::Quaterniond;
using T=Eigen::Isometry3d;
using Cov=Eigen::Matrix<double,15,15>;
using Row=Eigen::Matrix<double,1,15>;
constexpr double pi=3.141592653589793;
inline M skew(const V& v){M m; m<<0,-v.z(),v.y(),v.z(),0,-v.x(),-v.y(),v.x(),0;return m;}
inline Q expq(const V& v){double a=v.norm();return a<1e-12?Q(1,v.x()/2,v.y()/2,v.z()/2):Q(Eigen::AngleAxisd(a,v/a));}
inline std::ifstream input(const fs::path& p){std::ifstream f(p,std::ios::binary);if(!f)throw std::runtime_error("Cannot read "+p.string());return f;}
inline std::ofstream output(const fs::path& p){std::ofstream f(p);f.exceptions(std::ios::badbit|std::ios::failbit);f.precision(16);return f;}
struct Imu{double t;V a,w;Q q;};
struct Pose{V p=V::Zero();Q q=Q::Identity();};
struct NormalEquations{
    Cov info=Cov::Zero();Row rhs=Row::Zero();int count=0;
    void add(const Row& h,double residual,double var){
        info.noalias()+=h.transpose()*h/var;rhs+=h*(residual/var);++count;
    }
};
using CrossCov = Eigen::Matrix<double,15,4>;
struct LocalCorrection {
    Cov posterior, reset;
    Eigen::Matrix<double,15,1> increment;
};
struct Filter:Pose{
    double t=0;V v=V::Zero(),bg=V::Zero(),ba=V::Zero();Cov P=Cov::Identity();
    void predict(const Imu& u,double end,CrossCov* cross=nullptr);
    void update(const NormalEquations& obs,LocalCorrection* correction=nullptr);
};
struct RadarPoint{V q;double doppler,sigma;};
struct LaserPoint{V q;double t;};
struct Scan{std::vector<LaserPoint> points;double start,end;};
Scan readLaser(const fs::path& file);
std::vector<RadarPoint> readRadar(const fs::path& file);
struct Voxel{int n=0;V mean=V::Zero();M scatter=M::Zero();V normal=V::Zero();bool plane=false;};
using Key=std::array<int,3>;
enum class SelectionMode { Uniform, Fixed, Live };
struct PlaneMatch { Row h; double residual, variance; };
struct LocalMap{
    std::map<Key,Voxel> cells;
    void insert(const std::vector<V>& points,const Filter& f,int frame);
    std::vector<PlaneMatch> candidates(const std::vector<V>& points,const Filter& f,int queries) const;
    std::optional<PlaneMatch> matchPoint(const V& point,const Filter& f) const;
};
