#pragma once
#include <array>
namespace reliability {
constexpr int features=18, width=32, window=24, state=19, measurements=6;
struct Sample {
    double time, sensor, phase, accepted, boundary;
    double x[features], prior[state*state], posterior[state*state], transport[state*state];
    double h[measurements*state], z[measurements], base_dx[state], task[3*state], pose[3];
};
struct Label { double valid, target[3]; };
inline constexpr double yaw_unit=0.08726646259971647;
}
