#pragma once
#include "joint_risk.hpp"
#include "model_eigen.hpp"
#include <chrono>

namespace reliability {
enum Sensor{Laser,Radar,Gnss};
using JTask=Eigen::Matrix<double,3,19>;
using Obs=Eigen::Matrix<double,6,19>;
struct Quality{double count=0,density=0,residual=0,support=0,scale=0,missing=0;};
extern double lidar_scale;
extern bool sparse_laser,noisy_laser;
std::vector<RadarPoint> eaglePoints(const fs::path&);
JTask projection(const Filter&,const GlobalAlignment&,const T&);
struct Controller{
    OnlineModel model;
    std::ofstream binary,events,uncertainty;
    bool cache=false;
    int phase=0,sensor=0;
    double prev_time=-1,alpha=1,ms=0,eagle_factor=1;
    std::array<double,3> last_t{-1,-1,-1},last_res{},last_dx{};
    Quality last_laser;
    Sample current{};
    JointCov transition=JointCov::Identity();
    Filter prior_filter;
    GlobalAlignment prior_global;
    Controller(const fs::path&);
    void propagate(const Filter&,const Imu&,double);
    void pivot(const Eigen::Matrix4d&);
    double begin(Sensor,double,const Quality&,const Filter&,const GlobalAlignment&,const JointRisk&,const Imu&);
    void end(const NormalEquations*,const V*,const V*,const Filter&,const GlobalAlignment&,const JointRisk&,const T&,const V&,bool,bool=false);
    void covPose(double,const Filter&,const GlobalAlignment&,const JointRisk&,const T&);
};
Quality laserQuality(const std::vector<V>&,const Quality&);
Quality radarQuality(const std::vector<RadarPoint>&,const Filter&,const T&,const Imu&);
}
