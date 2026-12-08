# LiDAR Query Localization

C++ vehicle localization with LiDAR, 4D radar, IMU and GNSS. The estimator ranks LiDAR points by their expected contribution to pose uncertainty, requests additional matches in weakly constrained directions, and uses a GRU to adjust measurement variances. The bundled weights run on the CPU.

## Build on Windows

Use an **x64 Developer PowerShell** with Visual Studio 2026, CMake 3.25+, Ninja and [Eigen](https://libeigen.gitlab.io/). The Eigen include directory is the folder containing `Eigen/Core`.

~~~powershell
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DEIGEN_INCLUDE_DIR=C:/deps/eigen
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
~~~

If Eigen is installed as a CMake package, use `-DEigen3_DIR` in place of `-DEIGEN_INCLUDE_DIR`. Builds and replay were verified with MSVC 14.50 and Eigen 3.4.0 and 5.0.1. The Eigen 5.0.1 build reproduced the reference trajectory byte for byte.

## Run SNAIL Scene 1

Download the extracted-data release for **20240113 / run 1** from the [SNAIL Radar dataset](https://snail-radar.github.io/#quick-start). Use the corrected data release and keep its directory structure. The sequence directory needs `tf_static.launch`, `mti3dk/imu.txt`, `x36d/gnss.txt`, `xt32/*.pcd` and `ars548/points/*.pcd`.

~~~powershell
.\scripts\Run-Snail.ps1 -SequenceDir 'D:\datasets\snail\20240113data1' -OutputDir '.\runs\scene1'
Get-Content .\runs\scene1\run_summary.txt
~~~

The verified run processes **2,072** LiDAR scans and exports **1,845** geo-aligned poses. See `trajectory.csv` for XT32 poses, `local_trajectory.csv` for local poses, and `queries.csv`, `rematch.csv` and `reliability.csv` for update diagnostics. The launcher reads [the evaluation settings](config/proposed.json) and [the frozen GRU model](models/gru_11.txt).

| Scene | SNAIL recording |
| --- | --- |
| 1 | 20240113 / 1 |
| 2 | 20240116_eve / 5 |
| 3 | 20240123 / 2 |
| 4 | 20240123 / 3 |

## Evaluate a trajectory

Use the [official TLS references](https://snail-radar.github.io/docs/groundtruth.html) for single-method evaluation. Set `$tls` to the CSV for the recording being scored.

~~~powershell
$tls = 'D:\datasets\snail\ref_trajs\fwd_bwd_loc\20240113\data1\ref_tls_T_xt32.csv'
New-Item -ItemType Directory -Path '.\runs\scene1\tls' -Force | Out-Null
.\build\evaluate.exe .\runs\scene1\trajectory.csv $tls .\runs\scene1\tls
~~~

`metrics.txt` reports errors on reference-supported timestamps after initial alignment. Scores here use the timestamp support of the single trajectory supplied to the evaluator.

## Citation

See [CITATION.cff](CITATION.cff) for software attribution. For the dataset, cite J. Huai et al., “SNAIL Radar: A Large-Scale Diverse Benchmark for Evaluating 4D-Radar-Based SLAM,” *The International Journal of Robotics Research*, 2025. [Dataset paper](https://doi.org/10.1177/02783649251329048)

