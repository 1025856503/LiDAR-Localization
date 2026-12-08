#include "risk_selection.hpp"
#include <Eigen/Cholesky>
#include <Eigen/Geometry>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace localization;
using Eigen::Matrix3d;
using Eigen::Vector3d;

namespace {
constexpr double rad = 0.017453292519943295;
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
void checkWall(double yaw_std_deg, std::size_t expected_first) {
    const Matrix3d R = Matrix3d::Identity();
    const auto task = taskProjection(R, Vector3d::UnitX(), 1, 5 * rad);
    Covariance prior = Covariance::Identity() * 0.01;
    prior(1,1) = 0.04;
    prior(8,8) = std::pow(yaw_std_deg * rad, 2);
    const Candidate a{planeJacobian(R, {0, 3, 0}, Vector3d::UnitY()), 0.01};
    const Candidate b{planeJacobian(R, {10, 3, 0}, Vector3d::UnitY()), 0.01};
    const double ga = selectPoints(prior, task, {a}, 1).points.at(0).gain;
    const double gb = selectPoints(prior, task, {b}, 1).points.at(0).gain;
    const auto selected = selectPoints(prior, task, {a, b}, 2);
    require(std::abs(ga - 0.032) < 1e-10, "Incorrect A gain");
    require(std::abs(gb - (expected_first == 1 ? 0.1228 : 0.0313)) < 0.00006, "Incorrect B gain");
    require(selected.points.size() == 2 && selected.points[0].candidate_index == expected_first,
            "Incorrect wall point ranking");

    Eigen::Matrix<double, 2, 15> H;
    H.row(0) = a.jacobian;
    H.row(1) = b.jacobian;
    const Eigen::Matrix2d innovation = H * prior * H.transpose() + 0.01 * Eigen::Matrix2d::Identity();
    const Covariance batch = prior - prior * H.transpose() * innovation.ldlt().solve(H * prior);
    require(selected.scoring_covariance.isApprox(batch, 1e-10), "Batch covariance mismatch");
    const double risk_drop = (task * (prior - batch) * task.transpose()).trace();
    require(std::abs(selected.points[0].gain + selected.points[1].gain - risk_drop) < 1e-11,
            "Conditional gains do not sum to risk drop");
    std::cout << "yaw_std_deg=" << yaw_std_deg << " gain_A=" << ga << " gain_B=" << gb
              << " first=" << (selected.points[0].candidate_index == 0 ? 'A' : 'B') << '\n';
}
void checkJacobians() {
    const Matrix3d R = (Eigen::AngleAxisd(0.7, Vector3d::UnitZ()) *
                        Eigen::AngleAxisd(0.3, Vector3d::UnitY())).toRotationMatrix();
    const Vector3d forward = Vector3d(1, 0.1, 0.05).normalized();
    const Vector3d point(7, -2, 3), normal = Vector3d(2, 3, -1).normalized();
    const Observation plane = planeJacobian(R, point, normal);
    const auto task = taskProjection(R, forward, 1, 5 * rad);
    auto yaw = [&](const Matrix3d& rotation) {
        const Vector3d dir = rotation * forward;
        return std::atan2(dir.y(), dir.x());
    };
    constexpr double eps = 1e-6;
    for (int axis = 0; axis < 3; ++axis) {
        const Matrix3d plus = R * Eigen::AngleAxisd(eps, Vector3d::Unit(axis)).toRotationMatrix();
        const Matrix3d minus = R * Eigen::AngleAxisd(-eps, Vector3d::Unit(axis)).toRotationMatrix();
        const double numerical_plane = normal.dot((plus - minus) * point) / (2 * eps);
        const double numerical_yaw = (yaw(plus) - yaw(minus)) / (2 * eps * 5 * rad);
        require(std::abs(numerical_plane - plane(6 + axis)) < 1e-8, "Plane Jacobian mismatch");
        require(std::abs(numerical_yaw - task(2, 6 + axis)) < 1e-8, "Heading Jacobian mismatch");
    }
}
}  // namespace

int main() {
    try {
        std::cout << std::fixed << std::setprecision(6);
        checkWall(2.0, 1);
        checkWall(0.2, 0);
        checkJacobians();
        std::cout << "PASS wall ranking, batch covariance, marginal gains and Jacobians\n";
    } catch (const std::exception& ex) {
        std::cerr << ex.what() << '\n';
        return 1;
    }
}
