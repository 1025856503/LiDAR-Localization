#include "baseline.hpp"
void Filter::predict(const Imu& u,double end,CrossCov* cross){
    double dt=end-t;
    if(dt< -1e-7 || dt>0.05)throw std::runtime_error("IMU gap or time reversal");
    if(dt<=0)return;
    const V w=u.w-bg, a=u.a-ba;
    const M R=(q*expq(0.5*dt*w)).toRotationMatrix();
    const V aw=R*a+V(0,0,-9.793);
    p+=v*dt+0.5*aw*dt*dt;v+=aw*dt;q=(q*expq(w*dt)).normalized();
    Cov F=Cov::Zero();
    F.block<3,3>(0,3)=M::Identity();
    F.block<3,3>(3,6)=-R*skew(a);F.block<3,3>(3,12)=-R;
    F.block<3,3>(6,6)=-skew(w);F.block<3,3>(6,9)=-M::Identity();
    const Cov phi=Cov::Identity()+F*dt+0.5*dt*dt*(F*F);
    if(cross)*cross=(phi*(*cross)).eval();
    Cov noise=Cov::Zero();
    noise.diagonal().segment<3>(3).setConstant(0.08*0.08);
    noise.diagonal().segment<3>(6).setConstant(0.008*0.008);
    noise.diagonal().segment<3>(9).setConstant(1e-8);
    noise.diagonal().segment<3>(12).setConstant(1e-5);
    const Cov mid=Cov::Identity()+F*(dt/2);
    P=phi*P*phi.transpose()+dt*mid*noise*mid.transpose(); t=end;
}
void Filter::update(const NormalEquations& obs,LocalCorrection* correction){
    if(!obs.count)return;
    Eigen::LLT<Cov> prior(P);
    if(prior.info()!=Eigen::Success)throw std::runtime_error("Invalid prior covariance");
    Eigen::LLT<Cov> post(prior.solve(Cov::Identity())+obs.info);
    if(post.info()!=Eigen::Success)throw std::runtime_error("Invalid posterior information");
    const Eigen::Matrix<double,15,1> dx=post.solve(obs.rhs.transpose());
    if(!dx.allFinite())throw std::runtime_error("Nonfinite update");
    p+=dx.segment<3>(0);v+=dx.segment<3>(3);q=(q*expq(dx.segment<3>(6))).normalized();
    bg+=dx.segment<3>(9);ba+=dx.segment<3>(12);
    Cov reset=Cov::Identity();reset.block<3,3>(6,6)-=0.5*skew(dx.segment<3>(6));
    const Cov posterior=post.solve(Cov::Identity());
    P=reset*posterior*reset.transpose();P=(0.5*(P+P.transpose())).eval();
    if(correction)*correction={posterior,reset,dx};
}
