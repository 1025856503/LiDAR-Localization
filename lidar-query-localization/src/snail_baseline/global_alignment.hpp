#pragma once
#include "baseline.hpp"
// Loose global correction of a gravity-aligned local odometry frame.
// State is ENU position of pivot, and yaw ENU_from_local.
struct GlobalAlignment {
    V pivot=V::Zero(),position=V::Zero();
    double yaw=0,time=0;
    Eigen::Matrix4d covariance=Eigen::Matrix4d::Zero();
    void initialize(const V& local_antenna,double t){
        pivot=local_antenna;time=t;
        covariance.diagonal()<<0.36,0.36,1.44,std::pow(15*pi/180,2);
    }
    M rotation()const{return Eigen::AngleAxisd(yaw,V::UnitZ()).toRotationMatrix();}
    Eigen::Matrix4d advance(const V& local_antenna,double t){
        double dt=t-time;if(dt< -1e-6)throw std::runtime_error("Global time reversal");
        const V delta=local_antenna-pivot, world=rotation()*delta;
        Eigen::Matrix4d F=Eigen::Matrix4d::Identity();
        F.topRightCorner<3,1>()=V::UnitZ().cross(world);
        position+=world;
        covariance=F*covariance*F.transpose();
        // Explicit development assumptions, to be validated across devices.
        double variance=.05*.05*std::max(0.,dt)+.01*.01*delta.norm();
        covariance.diagonal().head<3>().array()+=variance;
        covariance(3,3)+=std::pow(.02*pi/180,2)*std::max(0.,dt);
        pivot=local_antenna;time=t;
        return F;
    }
    bool observe(const V& observation,const V& reported_var,std::ostream& log,double scale=1,double gate=16.27){
        const V residual=observation-position;
        V var=scale*reported_var.cwiseMax(V(.36,.36,1.44));
        M S=covariance.topLeftCorner<3,3>();S.diagonal()+=var;
        double nis=residual.dot(S.ldlt().solve(residual));
        bool accepted=std::isfinite(nis)&&nis<=gate;
        log<<time<<','<<accepted<<','<<nis<<','<<residual.norm()<<','<<position.x()<<','<<position.y()<<','<<yaw<<'\n';
        if(!accepted)return false;
        // H = [I 0] in the moving-pivot representation.
        const Eigen::Matrix<double,4,3> K=covariance.leftCols<3>()*S.ldlt().solve(M::Identity());
        Eigen::Vector4d dx=K*residual;
        position+=dx.head<3>();yaw=std::remainder(yaw+dx(3),2*pi);
        Eigen::Matrix4d A=Eigen::Matrix4d::Identity();A.leftCols<3>()-=K;
        covariance=A*covariance*A.transpose()+K*var.asDiagonal()*K.transpose();
        covariance=(.5*(covariance+covariance.transpose())).eval();
        if(!covariance.allFinite() || covariance.llt().info()!=Eigen::Success)
            throw std::runtime_error("Invalid global covariance");
        return true;
    }
    V project(const V& local)const{return position+rotation()*(local-pivot);}
};
