#include "reliability.hpp"
#include <cstdlib>

namespace reliability {
double lidar_scale=1;
bool sparse_laser=false,noisy_laser=false;
using Clock=std::chrono::steady_clock;
template<int R,int C,class X> void store(double* p,const X& m){
    Eigen::Map<Eigen::Matrix<double,R,C,Eigen::RowMajor>> copy(p);copy=m;
}
double median(std::vector<double>& v){
    if(v.empty())return 0;
    auto mid=v.begin()+v.size()/2;std::nth_element(v.begin(),mid,v.end());return *mid;
}
JTask projection(const Filter& f,const GlobalAlignment& g,const T& il){
    JTask j;j.leftCols<15>()=JointRisk::localTask(f,il.translation(),il.linear()*V(0,-1,0));
    j.rightCols<4>()=JointRisk::alignmentTask(f,g,il.translation());
    j.topRows<2>()=(g.rotation().topLeftCorner<2,2>()*j.topRows<2>()).eval();return j;
}
Controller::Controller(const fs::path& out){
    if(const char* p=std::getenv("C_MODEL"))model.load(p);
    if(const char* p=std::getenv("C_EAGLE_FACTOR"))eagle_factor=std::stod(p);
    cache=std::getenv("C_CACHE")!=nullptr;
    if(cache){
        if(model.kind!="unit" || eagle_factor!=1)throw std::runtime_error("Training cache needs identity noise");
        binary.open(out/"events.bin",std::ios::binary);binary.exceptions(std::ios::badbit|std::ios::failbit);
    }
    events=output(out/"reliability.csv");
    events<<"time,sensor,phase,count,normalized_residual,support,alpha,accepted,reanchor,model_ms,correction\n";
    uncertainty=output(out/"pose_cov.csv");uncertainty<<"time,xx,xy,yy,yaw_normalized_var\n";
}
void Controller::propagate(const Filter& f,const Imu& u,double end){
    if(!cache)return;
    const double dt=end-f.t;if(dt<=0)return;
    const M r=(f.q*expq(.5*dt*(u.w-f.bg))).toRotationMatrix();
    Cov a=Cov::Zero();a.block<3,3>(0,3)=M::Identity();a.block<3,3>(3,6)=-r*skew(u.a-f.ba);
    a.block<3,3>(3,12)=-r;a.block<3,3>(6,6)=-skew(u.w-f.bg);a.block<3,3>(6,9)=-M::Identity();
    const Cov phi=Cov::Identity()+a*dt+.5*dt*dt*(a*a);
    transition.topRows<15>()=(phi*transition.topRows<15>()).eval();
}
void Controller::pivot(const Eigen::Matrix4d& dynamics){
    if(cache)transition.bottomRows<4>()=(dynamics*transition.bottomRows<4>()).eval();
}
double Controller::begin(Sensor s,double t,const Quality& q,const Filter& f,const GlobalAlignment& g,const JointRisk& joint,const Imu& u){
    auto started=Clock::now();
    sensor=s;current.time=t;current.sensor=s;current.phase=phase;
    auto& x=current.x;std::fill(std::begin(x),std::end(x),0.);x[s]=1;
    x[3]=prev_time<0?0:std::clamp(t-prev_time,0.,5.);x[4]=last_t[s]<0?0:std::clamp(t-last_t[s],0.,30.);
    x[5]=std::log1p(q.count);x[6]=std::clamp(q.residual,0.,12.);x[7]=std::clamp(q.support,0.,1.);
    x[8]=std::clamp(q.scale,0.,8.);x[9]=std::clamp(q.density,0.,8.);
    x[10]=last_res[s];x[11]=x[6]-last_res[s];x[12]=last_dx[s];x[13]=std::min(4.,f.v.norm()/10);
    x[14]=std::min(3.,(u.w-f.bg).norm());x[15]=std::log1p(std::max(0.,f.P.diagonal().head<3>().sum()));
    x[16]=q.missing;x[17]=double(phase)/(window-1);
    alpha=model.step(x,s,phase)*(s==Radar?eagle_factor:1.);
    if(!std::isfinite(alpha)||alpha<=0)throw std::runtime_error("Invalid dynamic variance");
    ms=std::chrono::duration<double,std::milli>(Clock::now()-started).count();
    last_t[s]=prev_time=t;last_res[s]=x[6];
    prior_filter=f;prior_global=g;
    if(cache){
        store<19,19>(current.prior,joint.matrix(f,g));store<19,19>(current.transport,transition);
        transition.setIdentity();
    }
    return alpha;
}
void Controller::end(const NormalEquations* eq,const V* residual,const V* variance,const Filter& f,const GlobalAlignment& g,
                     const JointRisk& joint,const T& il,const V& lever,bool used,bool reanchor){
    current.accepted=used;current.boundary=reanchor;
    const double d=(f.p-prior_filter.p).norm()+(f.v-prior_filter.v).norm()+(g.position-prior_global.position).norm();
    last_dx[sensor]=std::min(5.,d);
    events<<current.time<<','<<sensor<<','<<phase<<','<<std::expm1(current.x[5])<<','<<current.x[6]<<','<<current.x[7]
          <<','<<alpha<<','<<used<<','<<reanchor<<','<<ms<<','<<d<<'\n';
    if(cache){
        Obs H=Obs::Zero();Eigen::Matrix<double,6,1> z=Eigen::Matrix<double,6,1>::Zero();
        if(used && !reanchor && eq){
            Eigen::SelfAdjointEigenSolver<Cov> e(eq->info);int k=0;
            for(int i=14;i>=0 && e.eigenvalues()[i]>std::max(1e-10,e.eigenvalues()[14]*1e-11);--i){
                if(k==6)throw std::runtime_error("Unexpected physical observation rank");
                const double w=std::sqrt(e.eigenvalues()[i]);
                H.row(k).head<15>()=w*e.eigenvectors().col(i).transpose();
                z[k++]=eq->rhs.dot(e.eigenvectors().col(i))/w;
            }
        }else if(used && !reanchor && residual){
            H.topLeftCorner<3,15>()=prior_global.rotation()*JointRisk::pointJacobian(prior_filter,lever);
            H.block<3,3>(0,15)=M::Identity();
            for(int i=0;i<3;++i){H.row(i)/=std::sqrt((*variance)[i]);z[i]=(*residual)[i]/std::sqrt((*variance)[i]);}
        }
        store<6,19>(current.h,H);std::copy(z.data(),z.data()+6,current.z);
        Eigen::Map<Eigen::Matrix<double,19,1>> dx(current.base_dx);
        Eigen::AngleAxisd aq(prior_filter.q.conjugate()*f.q);
        dx<<f.p-prior_filter.p,f.v-prior_filter.v,aq.angle()*aq.axis(),f.bg-prior_filter.bg,f.ba-prior_filter.ba,
            g.position-prior_global.position,std::remainder(g.yaw-prior_global.yaw,2*pi);
        store<19,19>(current.posterior,joint.matrix(f,g));store<3,19>(current.task,projection(f,g,il));
        const auto p=g.project(f.p+f.q*il.translation());const V forward=g.rotation()*(f.q*(il.linear()*V(0,-1,0)));
        current.pose[0]=p.x();current.pose[1]=p.y();current.pose[2]=std::atan2(forward.y(),forward.x());
        binary.write(reinterpret_cast<const char*>(&current),sizeof current);
    }
    phase=reanchor?0:(phase+1)%window;
}
void Controller::covPose(double t,const Filter& f,const GlobalAlignment& g,const JointRisk& joint,const T& il){
    const auto j=projection(f,g,il);const M p=j*joint.matrix(f,g)*j.transpose();
    if(!p.allFinite()||p.llt().info()!=Eigen::Success)throw std::runtime_error("Invalid task covariance");
    uncertainty<<t<<','<<p(0,0)<<','<<p(0,1)<<','<<p(1,1)<<','<<p(2,2)<<'\n';
}
Quality laserQuality(const std::vector<V>& pts,const Quality& prev){
    Quality q=prev;q.count=pts.size();std::vector<double> ranges;
    Eigen::Matrix2d gram=Eigen::Matrix2d::Zero();const size_t n=std::min<size_t>(64,pts.size());
    for(size_t k=0;k<n;++k){
        const auto& p=pts[(2*k+1)*pts.size()/(2*n)];auto v=p.head<2>().normalized();
        if(v.allFinite())gram+=v*v.transpose();ranges.push_back(p.norm());
    }
    q.density=median(ranges)/20.;q.support=.5*prev.support+.5*std::max(0.,gram.selfadjointView<Eigen::Lower>().eigenvalues()[0])*2/std::max<size_t>(1,n);
    q.scale=.25;q.missing=prev.count==0;return q;
}
Quality radarQuality(const std::vector<RadarPoint>& pts,const Filter& f,const T& ir,const Imu& u){
    Quality q;q.count=pts.size();const V vel=f.q.conjugate()*f.v+(u.w-f.bg).cross(ir.translation());
    std::vector<double> residual,sigma;Eigen::Matrix2d gram=Eigen::Matrix2d::Zero();int good=0;
    size_t n=std::min<size_t>(48,pts.size());
    for(size_t k=0;k<n;++k){
        const auto& p=pts[(2*k+1)*pts.size()/(2*n)];V los=ir.linear()*p.q.normalized();
        double r=std::abs(p.doppler+los.dot(vel)),s=std::hypot(.4,p.sigma);
        residual.push_back(r/s);sigma.push_back(s);good+=r<=std::max(1.,3*s);
        gram+=los.head<2>()*los.head<2>().transpose();
    }
    q.residual=median(residual);q.scale=median(sigma);q.support=double(good)/std::max<size_t>(1,n);
    q.density=std::max(0.,gram.selfadjointView<Eigen::Lower>().eigenvalues()[0])*2/std::max<size_t>(1,n);q.missing=n==0;
    return q;
}
}
