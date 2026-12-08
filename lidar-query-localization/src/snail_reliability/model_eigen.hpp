#pragma once
#include "sample.hpp"
#include <Eigen/Dense>
#include <fstream>
#include <filesystem>
#include <map>
#include <stdexcept>
#include <string>

namespace reliability {
using FVec=Eigen::VectorXf;
using FMat=Eigen::Matrix<float,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
struct OnlineModel{
    std::string kind="unit";
    std::map<std::string,FMat> w;
    FVec hidden=FVec::Zero(width);
    FMat keys=FMat::Zero(window,width),values=FMat::Zero(window,width);
    std::array<double,3> base{1,1,1};
    void load(const std::filesystem::path& path){
        std::ifstream in(path);std::string tag,name;int rows,cols;
        if(!(in>>tag>>kind) || tag!="SNAIL_C1")throw std::runtime_error("Invalid C model");
        for(double& b:base)if(!(in>>b) || !(b>0))throw std::runtime_error("Invalid base scale");
        while(in>>name>>rows>>cols){
            if(rows<=0||cols<=0||rows*cols>100000)throw std::runtime_error("Invalid weight shape");
            FMat m(rows,cols);for(int i=0;i<m.size();++i)if(!(in>>m.data()[i]))throw std::runtime_error("Truncated weights");
            w.emplace(name,std::move(m));
        }
    }
    FVec bias(const std::string& key)const{return Eigen::Map<const FVec>(w.at(key).data(),w.at(key).size());}
    FVec linear(const std::string& key,const FVec& x)const{return w.at(key+".weight")*x+bias(key+".bias");}
    static FVec norm(const FVec& x){
        FVec d=x.array()-x.mean();return d/std::sqrt(d.squaredNorm()/d.size()+1e-5f);
    }
    double step(const double* raw,int sensor,int phase){
        if(kind=="unit"||kind=="fixed")return base[sensor];
        if(kind=="rule"){
            double poor=sensor==2?raw[8]:1-raw[7];
            return base[sensor]*std::clamp(.7+.8*poor+.20*raw[6],.5,2.);
        }
        FVec x(features);for(int i=0;i<features;++i)x[i]=float(raw[i]);
        x=((x-bias("mean")).array()/bias("std").array()).cwiseMax(-6.f).cwiseMin(6.f);
        FVec y=linear("enc",x).array().tanh();
        if(kind=="gru"){
            if(phase==0)hidden.setZero();
            const FVec a=w.at("gru.weight_ih_l0")*y+bias("gru.bias_ih_l0");
            const FVec b=w.at("gru.weight_hh_l0")*hidden+bias("gru.bias_hh_l0");
            auto sigmoid=[](const FVec& v)->FVec{return (1.f+(-v.array()).exp()).inverse();};
            FVec reset=sigmoid(a.head(width)+b.head(width));
            FVec gate=sigmoid(a.segment(width,width)+b.segment(width,width));
            FVec candidate=(a.tail(width).array()+reset.array()*b.tail(width).array()).tanh();
            hidden=(gate.array()*hidden.array()+(1-gate.array())*candidate.array()).matrix();
            y=hidden;
        }else if(kind=="attention"){
            FVec query=linear("q",y);keys.row(phase)=linear("k",y).transpose();values.row(phase)=linear("v",y).transpose();
            FVec a=(keys.topRows(phase+1)*query)/std::sqrt(float(width));
            a=(a.array()-a.maxCoeff()).exp();a/=a.sum();
            FVec v=values.topRows(phase+1).transpose()*a;
            y=norm(y+linear("proj",v));
            y=norm(y+linear("ff2",linear("ff1",y).cwiseMax(0.f)));
        }else if(kind!="mlp")throw std::runtime_error("Unknown reliability model");
        return base[sensor]*std::exp(std::log(2.)*std::tanh(double(linear("out",y)[sensor])));
    }
};
}
