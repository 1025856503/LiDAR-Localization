#include "baseline.hpp"
#include "comparison.hpp"
#include "staged_matching.hpp"
#include "global_alignment.hpp"
#include "joint_risk.hpp"
#include "gnss_return.hpp"
#include "replay_checkpoint.hpp"
#include "rematch.hpp"
#include "reliability.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <cstdlib>

namespace {
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point a){return std::chrono::duration<double,std::milli>(Clock::now()-a).count();}
struct Fix{double t;V llh,var;int status;};
struct Frame{double t;fs::path path;};
std::vector<Frame> frames(const fs::path& dir){
    std::vector<Frame> all;
    for(auto& e:fs::directory_iterator(dir))if(e.path().extension()==".pcd")
        all.push_back({std::stod(e.path().stem().string()),e.path()});
    std::sort(all.begin(),all.end(),[](auto& a,auto& b){return a.t<b.t;});
    if(all.empty())throw std::runtime_error("No PCDs in "+dir.string());
    return all;
}
std::vector<Imu> readImu(const fs::path& file){
    auto in=input(file);std::vector<Imu> rows;Imu u;
    while(in>>u.t>>u.a.x()>>u.a.y()>>u.a.z()>>u.w.x()>>u.w.y()>>u.w.z()>>u.q.x()>>u.q.y()>>u.q.z()>>u.q.w()){
        if(!rows.empty()&&u.t<=rows.back().t)throw std::runtime_error("IMU clock reversal");
        rows.push_back(u);
    }
    if(!in.eof()||rows.size()<100)throw std::runtime_error("Invalid IMU file");
    return rows;
}
std::vector<Fix> readFixes(const fs::path& file){
    auto in=input(file);std::vector<Fix> rows;Fix x;int service,type;
    while(in>>x.t>>x.llh.x()>>x.llh.y()>>x.llh.z()>>x.var.x()>>x.var.y()>>x.var.z()>>x.status>>service>>type){
        if(!rows.empty()&&x.t<=rows.back().t)throw std::runtime_error("GNSS clock reversal");
        rows.push_back(x);
    }
    if(!in.eof()||rows.empty())throw std::runtime_error("Invalid GNSS file");
    return rows;
}
V ecef(const V& llh){
    double lat=llh.x()*pi/180, lon=llh.y()*pi/180, h=llh.z();
    constexpr double e2=0.0066943799901413165;
    double n=6378137/std::sqrt(1-e2*std::pow(std::sin(lat),2));
    return {(n+h)*std::cos(lat)*std::cos(lon),(n+h)*std::cos(lat)*std::sin(lon),(n*(1-e2)+h)*std::sin(lat)};
}
M enuRotation(const V& llh){
    double lat=llh.x()*pi/180,lon=llh.y()*pi/180;
    M m;m<<-sin(lon),cos(lon),0,-sin(lat)*cos(lon),-sin(lat)*sin(lon),cos(lat),
        cos(lat)*cos(lon),cos(lat)*sin(lon),sin(lat);return m;
}
T bodyTransform(const fs::path& path,const std::string& name){
    auto in=input(path);std::string line;
    while(std::getline(in,line)){
        if(line.find("name=\"Body_T_"+name+"\"")==std::string::npos)continue;
        auto pos=line.find("args=\"");if(pos==std::string::npos)break;
        std::istringstream args(line.substr(pos+6));V d;Q r;
        if(!(args>>d.x()>>d.y()>>d.z()>>r.x()>>r.y()>>r.z()>>r.w())||std::abs(r.norm()-1)>1e-5)break;
        T t=T::Identity();t.linear()=r.normalized().toRotationMatrix();t.translation()=d;return t;
    }
    throw std::runtime_error("Missing transform "+name);
}
NormalEquations radarObs(const std::vector<RadarPoint>& pts,const Filter& f,const T& imu_from_radar,const Imu& u){
    NormalEquations obs;const V body_vel=f.q.conjugate()*f.v;
    const V lever=imu_from_radar.translation();
    const V radar_vel=body_vel+(u.w-f.bg).cross(lever);
    const size_t used=std::min<size_t>(48,pts.size());
    for(size_t i=0;i<used;++i){
        const auto& pt=pts[(2*i+1)*pts.size()/(2*used)];
        const V los=imu_from_radar.linear()*pt.q.normalized();
        const double residual=pt.doppler+los.dot(radar_vel);
        const double sigma=std::hypot(0.4,pt.sigma);
        if(std::abs(residual)>std::max(1.0,3*sigma))continue;
        Row h=Row::Zero();h.segment<3>(3)=-(f.q*los).transpose();
        h.segment<3>(6)=-los.transpose()*skew(body_vel); h.segment<3>(9)=-los.transpose()*skew(lever);
        obs.add(h,residual,sigma*sigma*std::max(1.0,std::abs(residual)/0.3));
    }
    return obs;
}
struct Diagnostics {
    double variance_scale=1, alignment_distance=12, off_after=INFINITY, gate=16.27;
    int queries=512;
    std::ofstream gps, profile, poses;
    void load(const fs::path& out) {
        if(auto x=std::getenv("SNAIL_GPS_VARIANCE_SCALE"))variance_scale=std::stod(x);
        if(auto x=std::getenv("SNAIL_ALIGNMENT_DISTANCE"))alignment_distance=std::stod(x);
        if(auto x=std::getenv("SNAIL_GPS_OFF_AFTER"))off_after=std::stod(x);
        if(auto x=std::getenv("SNAIL_QUERY_COUNT"))queries=std::stoi(x);
        if(auto x=std::getenv("SNAIL_GPS_GATE"))gate=std::stod(x);
        if(!(variance_scale>0) || !(alignment_distance>=12) || queries<12)
            throw std::runtime_error("Invalid diagnostic configuration");
        gps=output(out/"gnss.csv");
        gps<<"time,status,reason,ready,norm_distance,enu_x,enu_y,enu_z,res_e,res_n,res_u,nis,var_e,var_n,var_u,predvar_e,predvar_n,predvar_u,prior_x,prior_y,prior_z,prior_qx,prior_qy,prior_qz,prior_qw,post_x,post_y,post_z,post_qx,post_qy,post_qz,post_qw,yaw_alignment_deg\n";
        profile=output(out/"profile.csv");
        profile<<"time,read_voxel_ms,propagate_ms,radar_read_ms,radar_obs_ms,radar_update_ms,gps_ms,deskew_ms,match_ms,select_ms,lidar_update_ms,map_ms,output_ms,total_ms,pool,selected\n";
        poses=output(out/"covariance.csv");
        poses<<"time,pos_var_sum,yaw_var,min_eigen,max_eigen,symmetry_error\n";
    }
} diagnostic;
struct GnssAlignment {
    bool ready=false;
    double sin_sum=0,cos_sum=0,time=0;
    int samples=0;
    M local_from_enu=M::Identity();
    // Both frames have their origin at the initial main antenna and share gravity.
    // Use past valid moving fixes only. Freeze a single yaw for all later fixes.
    bool initialize(const V& enu_pos,const V& local_pos,double t){
        const Eigen::Vector2d a=enu_pos.head<2>(), b=local_pos.head<2>();
        if(a.norm()<3 || std::abs(b.norm()/a.norm()-1)>0.12)return false;
        sin_sum+=a.x()*b.y()-a.y()*b.x();cos_sum+=a.dot(b);++samples;
        if(samples<5 || a.norm()<diagnostic.alignment_distance)return false;
        local_from_enu=Eigen::AngleAxisd(atan2(sin_sum,cos_sum),V::UnitZ()).toRotationMatrix();
        ready=true;time=t;return true;
    }
};
bool gpsUpdate(Filter& f,const Fix& g,const Fix& origin,const M& enu,const V& lever,GnssAlignment& alignment,
               bool withheld=false){
    const Filter before=f;
    std::string reason="accepted";
    double nis=NAN;
    V residual_enu=V::Constant(NAN), predvar=V::Constant(NAN);
    const V var=diagnostic.variance_scale*g.var.cwiseMax(V(0.36,0.36,1.44));
    const V enu_measure=enu*(ecef(g.llh)-ecef(origin.llh));
    auto finish=[&](const std::string& why) {
        auto vec=[&](const V& v){for(int i=0;i<3;++i)diagnostic.gps<<','<<v(i);};
        auto quat=[&](const Q& q){diagnostic.gps<<','<<q.x()<<','<<q.y()<<','<<q.z()<<','<<q.w();};
        diagnostic.gps<<g.t<<','<<g.status<<','<<why<<','<<alignment.ready<<','<<enu_measure.head<2>().norm();
        vec(enu_measure);vec(residual_enu);diagnostic.gps<<','<<nis;vec(var);vec(predvar);
        vec(before.p);quat(before.q);vec(f.p);quat(f.q);
        diagnostic.gps<<','<<atan2(alignment.local_from_enu(1,0),alignment.local_from_enu(0,0))*180/pi<<'\n';
        return why=="accepted";
    };
    if(g.status<0||!g.llh.allFinite()||!g.var.allFinite()||g.var.minCoeff()<0)return finish("invalid");
    const V enu_pos=enu*(ecef(g.llh)-ecef(origin.llh));
    if(!alignment.ready && !withheld){
        if(g.var.head<2>().maxCoeff()<0.25)alignment.initialize(enu_pos,f.p+f.q*lever,g.t);
        // The calibration fix is not fused twice. Close-to-origin fixes can constrain startup.
        if(alignment.ready || enu_pos.head<2>().norm()>1)return finish("alignment");
    }
    const V obs=alignment.local_from_enu*enu_pos;
    const V residual=obs-(f.p+f.q*lever);
    Eigen::Matrix<double,3,15> H=Eigen::Matrix<double,3,15>::Zero();
    H.leftCols<3>()=M::Identity();H.block<3,3>(0,6)=-f.q.toRotationMatrix()*skew(lever);
    // Rotate residuals and Jacobians into ENU before applying anisotropic GNSS weights.
    // Observation variances are recorded above, including the baseline floor.
    H=(alignment.local_from_enu.transpose()*H).eval();
    residual_enu=alignment.local_from_enu.transpose()*residual;
    M S=H*f.P*H.transpose();predvar=S.diagonal();S.diagonal()+=var;
    nis=residual_enu.dot(S.ldlt().solve(residual_enu));
    if(withheld)return finish("withheld");
    if(nis>diagnostic.gate)return finish("gated");
    NormalEquations eq;for(int i=0;i<3;++i)eq.add(H.row(i),residual_enu(i),var(i));f.update(eq);return finish("accepted");
}
// Reconstruct within-scan relative motion backwards using only IMU samples available by scan end.
std::vector<V> deskew(const Scan& scan,const Filter& f,const std::vector<Imu>& imu,size_t current,const T& imu_from_laser){
    struct Knot{double t;V p;Q q;};
    std::vector<Knot> knots{{scan.end,f.p,f.q}};V vel=f.v;size_t i=current;
    while(knots.back().t>scan.start){
        auto end=knots.back();while(i>0&&imu[i].t>=end.t-1e-9)--i;
        double start=std::max(scan.start,imu[i].t),dt=end.t-start;
        if(dt<=0 || dt>0.051)throw std::runtime_error("Cannot bracket scan with IMU");
        V w=imu[i].w-f.bg;
        V a=(end.q*expq(-0.5*dt*w))*(imu[i].a-f.ba)+V(0,0,-9.793);
        knots.push_back({start,end.p-vel*dt+0.5*a*dt*dt,(end.q*expq(-w*dt)).normalized()});vel-=a*dt;
    }
    std::reverse(knots.begin(),knots.end());std::vector<V> points;points.reserve(scan.points.size());
    for(auto& pt:scan.points){
        auto it=std::lower_bound(knots.begin()+1,knots.end(),pt.t,[](const Knot& k,double t){return k.t<t;});
        if(it==knots.end())it=knots.end()-1;
        auto& a=*(it-1);double s=std::clamp((pt.t-a.t)/(it->t-a.t),0.,1.);
        Q r=a.q.slerp(s,it->q);
        points.push_back(f.q.conjugate()*(r*(imu_from_laser*pt.q)+(1-s)*a.p+s*it->p-f.p));
    }
    return points;
}
}
int main(int argc,char** argv)try{
    if(argc<3)throw std::runtime_error("Usage: replay sequence output_directory [--device-heading | uniform/fixed/live K normal/mask [audit]]");
    const std::string method=argc>=4?argv[3]:"legacy";
    const bool experiment=argc>=6;
    if(experiment && method!="uniform" && method!="fixed" && method!="live")throw std::runtime_error("Invalid selector");
    if(!experiment && !(argc==3 || (argc==4 && method=="--device-heading")))throw std::runtime_error("Invalid arguments");
    const SelectionMode mode=method=="live"?SelectionMode::Live:method=="fixed"?SelectionMode::Fixed:SelectionMode::Uniform;
    const int k=experiment?std::stoi(argv[4]):512;
    const bool mask=experiment && std::string(argv[5])=="mask";
    const bool audit=argc==7 && std::string(argv[6])=="audit" && method=="uniform";
    if(k<12 || k>512 || (argc>6 && !audit) || (experiment && !mask && std::string(argv[5])!="normal"))
        throw std::runtime_error("Invalid budget, condition or audit mode");
    GnssAlignment alignment;alignment.ready=method=="--device-heading";
    fs::path dir=argv[1],out=argv[2];diagnostic.load(out);
    reliability::Controller noise(out);
    const bool eagle=std::getenv("C_RADAR") && std::string(std::getenv("C_RADAR"))=="eagle";
    const std::string stress=std::getenv("C_STRESS")?std::getenv("C_STRESS"):"normal";
    double activated=INFINITY;
    std::string policy="uniform";
    if(auto p=std::getenv("SNAIL_QUERY_POLICY"))policy=p;
    const bool coupled=std::getenv("SNAIL_JOINT_RISK") && std::string(std::getenv("SNAIL_JOINT_RISK"))=="1";
    const bool joint_policy=policy=="joint" || policy=="joint_fixed";
    const bool allow_return=std::getenv("SNAIL_GNSS_RETURN") && std::string(std::getenv("SNAIL_GNSS_RETURN"))=="1";
    if(allow_return && !coupled)throw std::runtime_error("GNSS return requires joint covariance");
    const std::string layout=std::getenv("SNAIL_QUERY_LAYOUT")?std::getenv("SNAIL_QUERY_LAYOUT"):"sector";
    if(layout!="sector" && layout!="stratified")throw std::runtime_error("Invalid query layout");
    if(policy!="uniform" && policy!="staged" && policy!="fixed" && policy!="local" && policy!="local_fixed" && policy!="geometry" && policy!="logdet" && policy!="explore" && policy!="conditional" && !joint_policy)throw std::runtime_error("Invalid query policy");
    if((joint_policy || policy=="conditional") && !coupled)throw std::runtime_error("Joint query policy requires the joint covariance backend");
    int probes=64;if(auto p=std::getenv("SNAIL_PROBE_COUNT"))probes=std::stoi(p);
    if(k!=512 || mode!=SelectionMode::Uniform || audit)throw std::runtime_error("Staged replay fuses all query matches");
    std::ofstream proxy_log;
    if(std::getenv("SNAIL_PROXY_AUDIT")){
        proxy_log=output(out/"proxy.csv");
        proxy_log<<"time,round,index,role,sector,range,elevation,known,matched,predicted,actual,angle_deg,anchor_distance\n";
    }
    auto query_log=output(out/"queries.csv");
    const auto retry=rematch::settingsFromEnvironment();
    const auto schedule_path=std::getenv("B_ALLOWANCES");
    const bool scheduled=retry.policy==rematch::Policy::QueryControl || retry.policy==rematch::Policy::TimeControl;
    if(scheduled!=bool(schedule_path))throw std::runtime_error("Comparison schedule must match control policy");
    const auto schedule=scheduled?rematch::readAllowances(schedule_path):std::map<int,rematch::Allowance>{};
    auto retry_log=output(out/"rematch.csv");rematch::header(retry_log);
    if(!experiment || !allow_return || !coupled || (policy!="local" && policy!="uniform") || diagnostic.queries!=128)
        throw std::runtime_error("Rematch requires the common Q128 four-sensor backend");
    query_log<<"time,queries,probes,probe_matches,directed,exploration,score_ms,used_weak_task\n";
    const std::vector<std::string> allowed={"20231208data1","20231208data4","20231201data2","20231213data4","20240116data2",
        "20240113data1","20240116-evedata5","20240123data2","20240123data3","20240115data3","20231213data2"};
    if(std::find(allowed.begin(),allowed.end(),dir.filename().string())==allowed.end())
        throw std::runtime_error("Sequence outside the SNAIL calibration list");
    auto started=Clock::now();
    auto imu=readImu(dir/"mti3dk/imu.txt");const auto fixes=readFixes(dir/"x36d/gnss.txt");
    const auto radars=frames(dir/(eagle?"eagleg7/pcl":"ars548/points")),lasers=frames(dir/"xt32");
    const auto tf=dir/"tf_static.launch";T ib=bodyTransform(tf,"Mti3dk").inverse();
    T il=ib*bodyTransform(tf,"Xt32"),ir=ib*bodyTransform(tf,eagle?"Oculii":"Ars548");
    // First column of the authors' AntennasInBody.m for this date (main antenna).
    const V lever=ib*V(0.06,0.445,-0.01);
    Filter f;size_t ii=0,gi=0,ri=0; V gyro=V::Zero(),acc=V::Zero();
    while(ii<imu.size() && imu[ii].t<imu.front().t+0.6){gyro+=imu[ii].w;acc+=imu[ii].a;++ii;}
    if(ii<20||ii==imu.size())throw std::runtime_error("Short initialization window");
    f.bg=gyro/double(ii);acc/=double(ii);
    double max_spin=0;for(size_t k=0;k<ii;++k)max_spin=std::max(max_spin,(imu[k].w-f.bg).norm());
    if(max_spin>0.09||std::abs(acc.norm()-9.793)>0.4)throw std::runtime_error("Startup not stationary");
    --ii; f.t=imu[ii].t;Q init=imu[ii].q.normalized();const V measured_up=(init*acc).normalized();
    f.q=(Q::FromTwoVectors(measured_up,V::UnitZ())*init).normalized();
    while(gi<fixes.size()&&fixes[gi].t<=f.t)++gi;
    if(!gi)throw std::runtime_error("Need a causal initial GNSS fix");
    size_t oi=gi;do{--oi;if(fixes[oi].status>=0)break;}while(oi);
    const Fix origin=fixes[oi];if(origin.status<0||f.t-origin.t>2)throw std::runtime_error("Invalid GNSS origin");
    const M enu=enuRotation(origin.llh);f.p=-(f.q*lever);
    f.P.diagonal()<<1,1,2, .1,.1,.1, .002,.002,.12, .0001,.0001,.0001, .04,.04,.04;
    const double init_t=f.t;
    GlobalAlignment global;global.initialize(f.p+f.q*lever,f.t);
    JointRisk joint;
    GnssReturn recovery;
    std::ofstream return_log;
    int reanchors=0;
    if(allow_return){
        return_log=output(out/"gnss_return.csv");
        return_log<<"time,horizontal_correction_m,vertical_correction_m\n";
    }
    bool global_ready=false;
    auto movePivot=[&](const V& point,double t){
        const auto F=global.advance(point,t);noise.pivot(F);
        if(coupled && global_ready)joint.cross=(joint.cross*F.transpose()).eval();
    };
    auto updateLocal=[&](const NormalEquations& obs){
        if(coupled && global_ready)joint.localUpdate(f,global,obs);
        else f.update(obs);
    };
    auto global_log=output(out/"global.csv");global_log<<"time,accepted,nis,residual_norm,enu_x,enu_y,yaw_rad\n";
    auto local_trajectory=output(out/"local_trajectory.csv");local_trajectory<<"time,px,py,pz,qx,qy,qz,qw\n";
    const V forward=ib.linear()*V::UnitX();
    Cov fixed_prior=Cov::Zero();
    Task fixed_offset=Task::Zero();
    bool switched=false;
    std::ofstream audit_log;
    if(audit){audit_log=output(out/"paired.csv");audit_log<<"time,pool,k,fixed_live_overlap,risk_before,uniform_gain,fixed_gain,live_gain\n";}
    while(ri<radars.size()&&radars[ri].t<=f.t)++ri;
    double propagate_ms=0;
    auto propagate=[&](double t){
        auto tick=Clock::now();
        auto* cross=coupled && global_ready?&joint.cross:nullptr;
        while(ii+1<imu.size()&&imu[ii+1].t<=t){noise.propagate(f,imu[ii],imu[ii+1].t);f.predict(imu[ii],imu[ii+1].t,cross);++ii;}
        noise.propagate(f,imu[ii],t);f.predict(imu[ii],t,cross);
        propagate_ms+=elapsed(tick);
    };
    auto traj=output(out/"trajectory.csv"),diag=output(out/"frames.csv");
    traj<<"time,px,py,pz,qx,qy,qz,qw\n";
    diag<<"time,uniform_voxels,lidar_constraints,map_voxels,radar_frames,radar_updates,radar_constraints,gnss_seen,gnss_used,frame_ms,pool,active,select_ms,masked\n";
    LocalMap map;int count=0,total_rad=0,total_gps=0,total_laser=0;std::vector<double> times;
    std::vector<int> capture_frames;
    if(auto path=std::getenv("SNAIL_CAPTURE_LIST")){
        if(retry.policy!=rematch::Policy::Off)throw std::runtime_error("Capture requires the untreated Q128 prefix");
        auto list=input(path);int frame;
        while(list>>frame)capture_frames.push_back(frame);
        if(!list.eof() || capture_frames.empty() || !std::is_sorted(capture_frames.begin(),capture_frames.end()))
            throw std::runtime_error("Invalid capture list");
    }
    auto restore=std::getenv("SNAIL_RESTORE");
    const bool pulse=std::getenv("SNAIL_PULSE") && std::string(std::getenv("SNAIL_PULSE"))=="1";
    int first_branch_count=-1,last_branch_count=-1;
    size_t first_lidar=0,captured=0;
    std::ofstream first_trace;
    if(restore){
        if(!capture_frames.empty() || !allow_return || !std::getenv("SNAIL_LAST_FRAME"))throw std::runtime_error("Invalid window settings");
        StateArchive<true> archive(restore);archive.identity(dir.filename().string(),init_t);
        CheckpointCursor c;archive.state(c,f,global,joint,recovery,alignment,map,fixed_prior,fixed_offset);
        if(c.lidar>=lasers.size() || c.imu>=imu.size() || c.gnss>fixes.size() || c.radar>radars.size() || f.t!=global.time)
            throw std::runtime_error("Invalid checkpoint cursor");
        ii=c.imu;gi=c.gnss;ri=c.radar;first_lidar=c.lidar;count=c.frames;
        alignment.ready=global_ready=switched=true;
        first_branch_count=count;last_branch_count=std::stoi(std::getenv("SNAIL_LAST_FRAME"));
        if(last_branch_count<=count)throw std::runtime_error("Empty branch");
        const V lp=f.p+f.q*il.translation();const Q lq=(f.q*Q(il.linear())).normalized();
        const V wp=global.project(lp);const Q wq=(Q(global.rotation())*lq).normalized();
        auto initial=[&](std::ostream& os,const V& p,const Q& q){
            os<<f.t<<','<<p.x()<<','<<p.y()<<','<<p.z()<<','<<q.x()<<','<<q.y()<<','<<q.z()<<','<<q.w()<<'\n';
        };
        initial(local_trajectory,lp,lq);initial(traj,wp,wq);
        first_trace=output(out/"first_query.csv");
        first_trace<<"time,queries,probes,probe_hits,probe_lambda_min,used_weak_task,joint_gain,local_gain,matches,indices\n";
    }
    for(size_t lidar_index=first_lidar;lidar_index<lasers.size();++lidar_index){
        const auto& file=lasers[lidar_index];
        auto begin=Clock::now();if(file.t<init_t)continue;
        propagate_ms=0;std::array<double,12> ms_stage{};
        auto tick=Clock::now();
        reliability::sparse_laser=switched && stress=="drop";reliability::noisy_laser=switched && stress=="range";
        Scan scan=readLaser(file.path);if(scan.end>imu.back().t)break;
        ms_stage[0]=elapsed(tick);
        int nr=0,ru=0,rc=0,ng=0,gu=0,masked=0;
        for(;;){
            double rt=ri<radars.size()?radars[ri].t:INFINITY,gt=gi<fixes.size()?fixes[gi].t:INFINITY;
            if(std::min(rt,gt)>scan.end)break;
            if(gt<=rt){propagate(gt);++ng;
                const bool withheld=(mask && gt-init_t>=60 && gt-init_t<90) || gt-init_t>=diagnostic.off_after || (stress=="gnss30" && gt>=activated+10 && gt<activated+40);
                if(withheld)++masked;
                tick=Clock::now();
                const auto& fix=fixes[gi];
                const V antenna=f.p+f.q*lever;
                movePivot(antenna,gt);
                if(!withheld && fix.status>=0 && fix.llh.allFinite() && fix.var.allFinite() && fix.var.minCoeff()>=0){
                    const V enu_pos=enu*(ecef(fix.llh)-ecef(origin.llh));
                    V fix_var=diagnostic.variance_scale*fix.var.cwiseMax(V(.36,.36,1.44));
                    if(!global_ready){
                        if(fix.var.head<2>().maxCoeff()<.25 && alignment.initialize(enu_pos,antenna,gt)){
                            global.yaw=-atan2(alignment.local_from_enu(1,0),alignment.local_from_enu(0,0));
                            global.position=enu_pos;
                            global.covariance.setZero();
                            global.covariance.diagonal()<<.36,.36,1.44,std::pow(.5*pi/180,2);
                            if(coupled)joint.anchor(f,global,lever,fix_var);
                            recovery.last_valid=gt;
                            global_ready=true;
                        }
                    }else if(coupled){
                        const V prior_antenna=global.position;
                        const V residual=enu_pos-prior_antenna,nominal=fix_var;bool reattached=false;
                        if(switched){reliability::Quality q;q.count=3;q.scale=std::log1p(std::sqrt(fix_var.head<2>().maxCoeff()));q.support=fix.var.head<2>().maxCoeff()<.25;q.residual=(residual.array().square()/(fix_var+global.covariance.diagonal().head<3>()).array()).mean();q.residual=std::sqrt(q.residual);fix_var*=noise.begin(reliability::Gnss,gt,q,f,global,joint,imu[ii]);}
                        const bool accepted=joint.observe(f,global,lever,enu_pos,fix_var,diagnostic.gate,global_log);
                        gu+=accepted;
                        if(allow_return && recovery.confirm(gt,enu_pos,prior_antenna,fix_var,
                                fix.var.head<2>().maxCoeff()<.25,accepted)){
                            const V jump=enu_pos-prior_antenna;
                            return_log<<gt<<','<<jump.head<2>().norm()<<','<<jump.z()<<'\n';
                            global.position=enu_pos;
                            joint.anchor(f,global,lever,fix_var);
                            ++gu;++reanchors;reattached=true;
                        }
                        if(switched)noise.end(nullptr,&residual,&nominal,f,global,joint,il,lever,accepted||reattached,reattached);
                    }
                    else gu+=global.observe(enu_pos,fix.var,global_log,diagnostic.variance_scale,diagnostic.gate);
                }else if(allow_return)recovery.interrupted();
                ms_stage[5]+=elapsed(tick);
                ++gi;
            }
            else{
                propagate(rt);tick=Clock::now();
                auto pts=readRadar(radars[ri++].path);ms_stage[2]+=elapsed(tick);
                tick=Clock::now();const double a=switched?noise.begin(reliability::Radar,rt,reliability::radarQuality(pts,f,ir,imu[ii]),f,global,joint,imu[ii]):1.;auto eq=radarObs(pts,f,ir,imu[ii]);if(a!=1){eq.info/=a;eq.rhs/=a;}ms_stage[3]+=elapsed(tick);
                ++nr;if(eq.count>=6){tick=Clock::now();updateLocal(eq);ms_stage[4]+=elapsed(tick);++ru;rc+=eq.count;}
                if(switched)noise.end(&eq,nullptr,nullptr,f,global,joint,il,lever,eq.count>=6);
            }
        }
        propagate(scan.end);ms_stage[1]=propagate_ms;
        tick=Clock::now();auto points=deskew(scan,f,imu,ii,il);ms_stage[6]=elapsed(tick);
        const bool active=experiment && scan.end-init_t>=35 && global_ready && (!coupled || scan.end-alignment.time>=2.5);
        Task task=coupled?JointRisk::localTask(f,il.translation(),forward):
            localization::taskProjection(f.q.toRotationMatrix(),forward,1,5*pi/180);
        if(active && !switched){
            fixed_prior=f.P;
            if(coupled)fixed_offset=joint.taskOffset(f,global,il.translation());
            switched=true;activated=scan.end;
            if(stress=="imu")for(size_t n=ii+1;n<imu.size();++n){imu[n].a.x()+=.04;imu[n].w.z()+=.0015;}
        }
        const bool first_decision=restore && count==first_branch_count;
        // For the paired pulse only the retry action is changed in treatment frame one.
        const bool replay_uniform=false;
        const bool conditional=active && !replay_uniform && policy=="conditional";
        Task weak_task;
        if(conditional)weak_task=task+joint.taskOffset(f,global,il.translation());
        if(active && joint_policy && !replay_uniform)
            task+=policy=="joint_fixed"?fixed_offset:joint.taskOffset(f,global,il.translation());
        tick=Clock::now();
        std::vector<size_t> ids;
        reliability::lidar_scale=active?noise.begin(reliability::Laser,scan.end,reliability::laserQuality(points,noise.last_laser),f,global,joint,imu[ii]):1.;
        auto query_result=stagedQueries(points,map,f,(policy=="fixed" || policy=="local_fixed" || policy=="joint_fixed") && active?fixed_prior:f.P,task,
                                       active?diagnostic.queries:512,probes,!active || policy=="uniform" || replay_uniform,
                                       proxy_log.is_open()?&proxy_log:nullptr,scan.end,count%20==0,policy=="local" || policy=="local_fixed" || policy=="geometry" || joint_policy || policy=="logdet" || conditional,policy=="geometry",policy=="logdet",policy=="explore",layout=="stratified",
                                       conditional?&weak_task:nullptr,active?&ids:nullptr);
        if(active){
            auto current=retry;
            if(pulse && restore && !first_decision)current.policy=rematch::Policy::Off;
            const auto it=schedule.find(count+1);
            const auto allowance=it==schedule.end()?rematch::Allowance{}:it->second;
            const auto result=rematch::apply(current,allowance,points,ids,map,f,task,query_result.matches);
            query_result.queries+=result.extra;
            rematch::write(retry_log,scan.end,count+1,result);
        }
        auto& pool=query_result.matches;ms_stage[7]=elapsed(tick);
        const auto selection_start=Clock::now();
        auto chosen=choose(pool,active?k:512,active?mode:SelectionMode::Uniform,
                           active && mode==SelectionMode::Fixed?fixed_prior:f.P,task);
        const double selection_ms=elapsed(selection_start);ms_stage[8]=selection_ms;
        if(audit && active)auditCommonPool(audit_log,scan.end,k,pool,f.P,fixed_prior,task);
        auto& eq=chosen.obs;
        if(first_decision){
            Cov change=Cov::Zero();
            if(eq.count>=12){
                const Cov precision=f.P.llt().solve(Cov::Identity())+eq.info;
                change=f.P-precision.llt().solve(Cov::Identity());
            }
            const auto local=JointRisk::localTask(f,il.translation(),forward);
            const Task common=local+joint.taskOffset(f,global,il.translation());
            first_trace<<scan.end<<','<<ids.size()<<','<<query_result.probes<<','<<query_result.probe_matches<<','<<query_result.probe_lambda_min
                       <<','<<query_result.used_weak_task<<','<<projectedRisk(change,common)<<','<<projectedRisk(change,local)<<','<<eq.count<<',';
            for(size_t i=0;i<ids.size();++i){if(i)first_trace<<' ';first_trace<<ids[i];}
            first_trace<<'\n';
        }
        tick=Clock::now();
        if(eq.count>=12){updateLocal(eq);++total_laser;}else if(count>0)eq.count=0;
        if(active){noise.end(&eq,nullptr,nullptr,f,global,joint,il,lever,eq.count>=12);auto& q=noise.last_laser;q.count=pool.size();q.support=double(pool.size())/std::max<size_t>(1,query_result.queries);q.residual=0;for(const auto& m:pool)q.residual+=std::abs(m.residual)/.25;q.residual/=std::max<size_t>(1,pool.size());}
        ms_stage[9]=elapsed(tick);tick=Clock::now();
        if(count==0 || (count%4==0 && eq.count>=12))map.insert(points,f,count);
        ms_stage[10]=elapsed(tick);tick=Clock::now();
        const V local_p=f.p+f.q*il.translation();const Q local_q=(f.q*Q(il.linear())).normalized();
        local_trajectory<<scan.end<<','<<local_p.x()<<','<<local_p.y()<<','<<local_p.z()<<','<<local_q.x()<<','<<local_q.y()<<','<<local_q.z()<<','<<local_q.w()<<'\n';
        movePivot(f.p+f.q*lever,scan.end);
        if(active)noise.covPose(scan.end,f,global,joint,il);
        const V p=global.project(local_p);const Q q=(Q(global.rotation())*local_q).normalized();
        if(!p.allFinite()||!q.coeffs().allFinite())throw std::runtime_error("Nonfinite trajectory");
        if(global_ready)traj<<scan.end<<','<<p.x()<<','<<p.y()<<','<<p.z()<<','<<q.x()<<','<<q.y()<<','<<q.z()<<','<<q.w()<<'\n';
        ms_stage[11]=elapsed(tick);
        double ms=elapsed(begin);times.push_back(ms);
        diagnostic.profile<<scan.end;for(double dt:ms_stage)diagnostic.profile<<','<<dt;
        diagnostic.profile<<','<<ms<<','<<pool.size()<<','<<eq.count<<'\n';
        query_log<<scan.end<<','<<query_result.queries<<','<<query_result.probes<<','<<query_result.probe_matches<<','
                 <<query_result.directed<<','<<query_result.exploration<<','<<query_result.score_ms<<','<<query_result.used_weak_task<<'\n';
        if(count%20==0){
            if(coupled && global_ready && joint.matrix(f,global).llt().info()!=Eigen::Success)
                throw std::runtime_error("Joint covariance lost positive definiteness");
            Eigen::SelfAdjointEigenSolver<Cov> eig(f.P);
            if(eig.info()!=Eigen::Success || eig.eigenvalues().minCoeff()<=0)throw std::runtime_error("Covariance definiteness");
            const auto task_after=localization::taskProjection(f.q.toRotationMatrix(),forward,1,1);
            diagnostic.poses<<scan.end<<','<<f.P.topLeftCorner<3,3>().trace()<<','
                <<(task_after.row(2)*f.P*task_after.row(2).transpose()).value()<<','
                <<eig.eigenvalues().minCoeff()<<','<<eig.eigenvalues().maxCoeff()<<','<<(f.P-f.P.transpose()).norm()<<'\n';
        }
        diag<<scan.end<<','<<points.size()<<','<<eq.count<<','<<map.cells.size()<<','<<nr<<','<<ru<<','<<rc<<','<<ng<<','<<gu<<','<<ms<<','<<pool.size()<<','<<active<<','<<selection_ms<<','<<masked<<'\n';
        ++count;total_rad+=ru;total_gps+=gu;
        if(captured<capture_frames.size() && count==capture_frames[captured]){
            if(!active || !switched || !global_ready)throw std::runtime_error("Requested uninitialized checkpoint");
            CheckpointCursor c{lidar_index+1,ii,gi,ri,count};
            const auto dest=out/("checkpoint_"+std::to_string(count)+".bin");
            const auto tmp=out/(dest.filename().string()+".tmp");
            {StateArchive<false> archive(tmp);archive.identity(dir.filename().string(),init_t);
             archive.state(c,f,global,joint,recovery,alignment,map,fixed_prior,fixed_offset);}
            fs::rename(tmp,dest);++captured;
        }
        if(restore && count==last_branch_count)break;
        if(count%250==0)std::cout<<"processed "<<count<<" scans\n"<<std::flush;
    }
    if(captured!=capture_frames.size())throw std::runtime_error("Missing saved checkpoint");
    if(restore){
        if(count!=last_branch_count)throw std::runtime_error("Incomplete same-start branch");
        return 0;
    }
    if(!count||!total_laser||!total_rad||!total_gps)throw std::runtime_error("Incomplete four-sensor run");
    std::sort(times.begin(),times.end());const double wall=elapsed(started)/1000;
    auto log=output(out/"run_summary.txt");
    log<<"frames "<<count<<"\nlidar_updates "<<total_laser<<"\nradar_updates "<<total_rad<<"\ngnss_updates "<<total_gps
       <<"\ninit_time "<<init_t<<"\nfinal_gyro_bias "<<f.bg.transpose()<<"\nframe_p95_ms "<<times[size_t(ceil(.95*count))-1]
       <<"\ngnss_yaw_ready "<<alignment.ready<<"\ngnss_yaw_init_time "<<alignment.time
       <<"\ngnss_yaw_samples "<<alignment.samples<<"\nlocal_from_enu_yaw_deg "<<atan2(alignment.local_from_enu(1,0),alignment.local_from_enu(0,0))*180/pi
       <<"\ntotal_wall_s "<<wall<<"\n"
       <<"gps_variance_scale "<<diagnostic.variance_scale<<"\nalignment_distance "<<diagnostic.alignment_distance
       <<"\noff_after "<<diagnostic.off_after<<"\nqueries "<<diagnostic.queries<<"\n"
       <<"global_ready "<<global_ready<<"\n"
       <<"gps_gate "<<diagnostic.gate<<"\n"
       <<"query_policy "<<policy<<"\nprobe_budget "<<probes<<"\njoint_covariance "<<coupled<<"\nquery_layout "<<layout
       <<"\ngnss_return_enabled "<<allow_return<<"\ngnss_reanchors "<<reanchors<<"\n";
    std::cout<<"PASS four-sensor replay, frames="<<count<<" p95_ms="<<times[size_t(ceil(.95*count))-1]<<'\n';
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
