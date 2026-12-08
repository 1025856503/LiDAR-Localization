#pragma once
#include <Eigen/Core>
#include <cstddef>
#include <vector>

namespace localization {
// ENU world, right attitude perturbation, state order p, v, theta, bg, ba.
using Covariance = Eigen::Matrix<double, 15, 15>;
using Observation = Eigen::Matrix<double, 1, 15>;
using TaskProjection = Eigen::Matrix<double, 3, 15>;
struct Candidate {
    Observation jacobian;
    double variance;  // Point-to-plane residual variance, m^2.
};
struct SelectedPoint {
    std::size_t candidate_index;
    double gain;
};
struct Selection {
    std::vector<SelectedPoint> points;
    Covariance scoring_covariance;  // Keep the original prior for the filter update.
};
Observation planeJacobian(const Eigen::Matrix3d& world_from_imu, const Eigen::Vector3d& point_imu,
                          const Eigen::Vector3d& unit_normal_world);
TaskProjection taskProjection(const Eigen::Matrix3d& world_from_imu, const Eigen::Vector3d& unit_forward_imu,
                              double horizontal_scale_m, double yaw_scale_rad);
// Assumes gated correspondences, fixed linearization and independent residuals.
Selection selectPoints(const Covariance& prior, const TaskProjection& task,
                       const std::vector<Candidate>& candidates, std::size_t budget);
}  // namespace localization
