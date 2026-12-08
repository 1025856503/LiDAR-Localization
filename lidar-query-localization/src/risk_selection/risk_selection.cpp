#include "risk_selection.hpp"
#include <Eigen/Cholesky>
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace localization {
namespace {
bool positiveFinite(double v) { return v > 0.0 && std::isfinite(v); }
void requireUnit(const Eigen::Vector3d& v) {
    if (!v.allFinite() || std::abs(v.norm() - 1.0) > 1e-7)
        throw std::invalid_argument("Expected a finite unit direction.");
}
}  // namespace

Observation planeJacobian(const Eigen::Matrix3d& world_from_imu, const Eigen::Vector3d& point_imu,
                          const Eigen::Vector3d& unit_normal_world) {
    requireUnit(unit_normal_world);
    Observation row = Observation::Zero();
    row.head<3>() = unit_normal_world.transpose();
    row.segment<3>(6) = point_imu.cross(world_from_imu.transpose() * unit_normal_world).transpose();
    return row;
}

TaskProjection taskProjection(const Eigen::Matrix3d& world_from_imu, const Eigen::Vector3d& unit_forward_imu,
                              double horizontal_scale_m, double yaw_scale_rad) {
    requireUnit(unit_forward_imu);
    if (!positiveFinite(horizontal_scale_m) || !positiveFinite(yaw_scale_rad))
        throw std::invalid_argument("Task scales must be positive.");
    const Eigen::Vector3d forward = world_from_imu * unit_forward_imu;
    const double horizontal_sq = forward.head<2>().squaredNorm();
    if (!forward.allFinite() || horizontal_sq < 1e-10)
        throw std::invalid_argument("Heading undefined for this forward axis.");
    const Eigen::Vector3d yaw_gradient(-forward.y()/horizontal_sq, forward.x()/horizontal_sq, 0);
    TaskProjection task = TaskProjection::Zero();
    task(0,0) = task(1,1) = 1.0 / horizontal_scale_m;
    task.block<1,3>(2,6) = unit_forward_imu.cross(world_from_imu.transpose() * yaw_gradient).transpose() / yaw_scale_rad;
    return task;
}

Selection selectPoints(const Covariance& prior, const TaskProjection& task,
                       const std::vector<Candidate>& candidates, std::size_t budget) {
    if (!prior.allFinite() || !prior.isApprox(prior.transpose(), 1e-10) || !task.allFinite())
        throw std::invalid_argument("Invalid prior covariance or task projection.");
    const Eigen::LDLT<Covariance> factor(prior);
    if (factor.info() != Eigen::Success || !factor.isPositive())
        throw std::invalid_argument("Expected a positive semidefinite prior.");
    for (const auto& c : candidates)
        if (!c.jacobian.allFinite() || !positiveFinite(c.variance))
            throw std::invalid_argument("Expected a finite Jacobian and positive observation variance.");

    Selection result{{}, 0.5 * (prior + prior.transpose())};
    std::vector<bool> used(candidates.size(), false);
    const auto limit = std::min(budget, candidates.size());
    result.points.reserve(limit);
    while (result.points.size() < limit) {
        std::size_t best = candidates.size();
        double best_gain = 0, best_variance = 0;
        Eigen::Matrix<double, 15, 1> best_cross;
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            if (used[i]) continue;
            const Candidate& c = candidates[i];
            const Eigen::Matrix<double, 15, 1> cross = result.scoring_covariance * c.jacobian.transpose();
            const double variance = c.jacobian.dot(cross) + c.variance;
            if (!positiveFinite(variance)) throw std::runtime_error("Invalid innovation variance.");
            const double gain = (task * cross).squaredNorm() / variance;
            if (!std::isfinite(gain)) throw std::runtime_error("Nonfinite risk gain.");
            if (gain > best_gain) {
                best = i;
                best_gain = gain;
                best_variance = variance;
                best_cross = cross;
            }
        }
        if (best == candidates.size()) break;
        result.scoring_covariance.noalias() -= best_cross * best_cross.transpose() / best_variance;
        used[best] = true;
        result.points.push_back({best, best_gain});
    }
    return result;
}
}  // namespace localization
