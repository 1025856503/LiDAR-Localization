#pragma once
#include "global_alignment.hpp"
#include "risk_selection.hpp"

using PointJacobian = Eigen::Matrix<double,3,15>;
using Task = localization::TaskProjection;
using JointCov = Eigen::Matrix<double,19,19>;

// The pivot is a chosen coordinate in the local map. Its true global position
// is a state; the local pose of the vehicle is a different random variable.
struct JointRisk {
    CrossCov cross=CrossCov::Zero();
    static PointJacobian pointJacobian(const Filter& f,const V& lever){
        PointJacobian H=PointJacobian::Zero();
        H.leftCols<3>()=M::Identity();
        H.block<3,3>(0,6)=-f.q.toRotationMatrix()*skew(lever);
        return H;
    }
    JointCov matrix(const Filter& f,const GlobalAlignment& g)const{
        JointCov P;
        P<<f.P,cross,cross.transpose(),g.covariance;
        return P;
    }
    void anchor(const Filter& f,GlobalAlignment& g,const V& antenna,const V& fix_var){
        // One fresh GNSS fix anchors the antenna. The yaw marginal and its
        // local cross-covariance survive a position-only reanchor.
        const PointJacobian H=g.rotation()*pointJacobian(f,antenna);
        cross.leftCols<3>()=-f.P*H.transpose();
        g.covariance.topLeftCorner<3,3>()=H*f.P*H.transpose();
        g.covariance.diagonal().head<3>()+=fix_var;
        g.covariance.topRightCorner<3,1>()=-H*cross.col(3);
        g.covariance.bottomLeftCorner<1,3>()=g.covariance.topRightCorner<3,1>().transpose();
    }
    void localUpdate(Filter& f,GlobalAlignment& g,const NormalEquations& obs){
        if(!obs.count)return;
        const Cov prior=f.P;
        const CrossCov regression=prior.llt().solve(cross);
        LocalCorrection correction;
        f.update(obs,&correction);
        const Eigen::Vector4d dg=regression.transpose()*correction.increment;
        g.position+=dg.head<3>();
        g.yaw=std::remainder(g.yaw+dg(3),2*pi);
        g.covariance-=regression.transpose()*(prior-correction.posterior)*regression;
        g.covariance=(0.5*(g.covariance+g.covariance.transpose())).eval();
        cross=correction.reset*correction.posterior*regression;
    }
    bool observe(const Filter& f,GlobalAlignment& g,const V& lever,const V& z,
                 const V& variance,double gate,std::ostream& log){
        // Called after rebasing exactly to the current nominal antenna.
        const PointJacobian H=g.rotation()*pointJacobian(f,lever);
        Eigen::Matrix<double,3,19> J=Eigen::Matrix<double,3,19>::Zero();
        J.leftCols<15>()=H;
        J.middleCols<3>(15)=M::Identity();
        const JointCov prior=matrix(f,g);
        const Eigen::Matrix<double,19,3> measurement_cross=prior*J.transpose();
        M S=J*measurement_cross;
        S.diagonal()+=variance;
        const Eigen::LLT<M> factor(S);
        if(factor.info()!=Eigen::Success)throw std::runtime_error("Invalid joint GNSS innovation covariance");
        const V residual=z-g.position;
        const double nis=residual.dot(factor.solve(residual));
        const bool accepted=std::isfinite(nis) && nis<=gate;
        log<<g.time<<','<<accepted<<','<<nis<<','<<residual.norm()<<','<<g.position.x()<<','<<g.position.y()<<','<<g.yaw<<'\n';
        if(!accepted)return false;
        Eigen::Matrix<double,19,3> K=Eigen::Matrix<double,19,3>::Zero();
        K.bottomRows<4>()=factor.solve(measurement_cross.bottomRows<4>().transpose()).transpose();
        const Eigen::Vector4d dx=K.bottomRows<4>()*residual;
        g.position+=dx.head<3>();
        g.yaw=std::remainder(g.yaw+dx(3),2*pi);
        const JointCov A=JointCov::Identity()-K*J;
        const JointCov posterior=A*prior*A.transpose()+K*variance.asDiagonal()*K.transpose();
        cross=posterior.topRightCorner<15,4>();
        g.covariance=posterior.bottomRightCorner<4,4>();
        return true;
    }
    static Task localTask(const Filter& f,const V& lidar,const V& forward){
        Task task=localization::taskProjection(f.q.toRotationMatrix(),forward,1,5*pi/180);
        task.topRows<2>()=pointJacobian(f,lidar).topRows<2>();
        return task;
    }
    static Eigen::Matrix<double,3,4> alignmentTask(const Filter& f,const GlobalAlignment& g,const V& lidar){
        // Rotate ENU horizontal error back into local axes. Its squared norm is invariant.
        Eigen::Matrix<double,3,4> J=Eigen::Matrix<double,3,4>::Zero();
        J.topLeftCorner<2,3>()=g.rotation().transpose().topRows<2>();
        J.topRightCorner<2,1>()=V::UnitZ().cross(f.p+f.q*lidar-g.pivot).head<2>();
        J(2,3)=1/(5*pi/180);
        return J;
    }
    Task taskOffset(const Filter& f,const GlobalAlignment& g,const V& lidar)const{
        return f.P.llt().solve(cross*alignmentTask(f,g,lidar).transpose()).transpose();
    }
};
