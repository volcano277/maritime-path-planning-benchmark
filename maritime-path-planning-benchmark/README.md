# Maritime Path Planning Benchmark & Real-Time NMEA-0183 UDP Telemetry Simulator

A modular Python validation and benchmarking framework for **two-layer hybrid A\* path planning** in confined Traffic Separation Scheme (TSS) waters, accompanied by automated multi-algorithm comparison scripts, CSV metric exporters, and a real-time **UDP NMEA-0183 (`$GPRMC` / `$HEHDT`)** telemetry streamer for OpenCPN visualization.

![4-Algorithm Comparison Benchmark](docs/09_exp2_4algos_AB.png)

## Key Highlights

- **Modular 9-Stage Engineering Pipeline (`01` → `09`)**
  - Cleanly decouples SQLite ENC ingestion (`01_read_chart.py`), obstacle/safety-depth polygon construction (`02`–`03`), directional TSS lane modeling (`04`), topological graph routing (`05`), two-layer hybrid A\* (`06`), turn-angle smoothing penalty (`07`), parameter sensitivity analysis (`08`), and 4-algorithm benchmarking (`09_final_4algos.py`).
- **Root-Cause Defect Identification & Verification**
  - Independently audited legacy reference implementations and resolved 3 critical defects during validation: database filename parsing error, disabled ship-dimension safety margin (`LOA=0`), and missing turn-angle penalty term.
- **Automated Multi-Algorithm Benchmarking (`results/*.csv`)**
  - Automatically evaluates 4 planning algorithms across 2 vessel scales (**Ship A**: `225 m`, safe depth `15.95 m`; **Ship B**: `111 m`, safe depth `6.38 m`), exporting structured CSV tables and publication-ready comparison plots.
- **Real-Time UDP Telemetry & Hardware-in-the-Loop Style Visualization (`demo_udp_ship.py`)**
  - Streams live NMEA-0183 `$GPRMC` and `$HEHDT` sentences with valid XOR checksums over UDP (`127.0.0.1:10110`) to drive real-time vessel motion inside **OpenCPN**.

## Verified Benchmark Results

### Ship A (`LOA = 225 m`, Safe Depth `15.95 m`)

| Algorithm | Path Length (km) | Waypoints | Compute Time (s) | TSS Compliant | Min Clearance (m) | Mean Heading Dev (°) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Traditional A\* | 24.97 | 161 | 2.339 | No | 44.5 | 84.96 |
| Improved Grid A\* | 23.78 | 4 | 2.685 | No | 109.4 | 11.41 |
| Single-Layer Graph A\* | 23.81 | 20 | 1.678 | No | 52.6 | 5.87 |
| **Two-Layer Hybrid A\*** | **24.10** | **11** | **0.341** (**6.8× faster**) | **Yes** | **226.5** | **0.06** |

### Ship B (`LOA = 111 m`, Safe Depth `6.38 m`)

| Algorithm | Path Length (km) | Waypoints | Compute Time (s) | TSS Compliant | Min Clearance (m) | Mean Heading Dev (°) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Traditional A\* | 24.56 | 155 | 2.907 | No | 0.0 | 70.19 |
| Improved Grid A\* | 23.47 | 3 | 2.745 | No | 74.6 | 9.51 |
| Single-Layer Graph A\* | 23.67 | 20 | 1.649 | No | 107.1 | 4.67 |
| **Two-Layer Hybrid A\*** | **23.80** | **10** | **0.285** (**10.2× faster**) | **Yes** | **132.3** | **0.06** |

### Additional Visual Validation

| Roundabout / TSS Compliance Check | Turn-Angle Penalty Ablation |
| :---: | :---: |
| ![Roundabout Check](docs/09_exp1_roundabout.png) | ![Turn Penalty Comparison](docs/07_turn_compare_shipA.png) |

## Project Structure

```text
maritime-path-planning-benchmark/
├── 01_read_chart.py           # SQLite ENC table inspection & ingestion
├── 02_build_polygons.py       # Hazard & depth-zone polygon builder
├── 03_env_complete.py         # Full vessel-specific safe-depth environment
├── 04_lane_arrows.py          # Directional TSS traffic-lane modeling
├── 05_layer1_graph.py         # Macro topological graph search
├── 06_two_layer_hybrid.py     # Two-layer hybrid A* planner
├── 07_turn_penalty.py         # Turn-angle smoothing & ablation study
├── 08_metrics_and_table2.py   # 6-metric evaluator & sensitivity sweep
├── 09_final_4algos.py         # 4-algorithm automated benchmark suite
├── demo_udp_ship.py           # Real-time UDP NMEA-0183 ($GPRMC/$HEHDT) streamer
├── results/                   # Exported CSV benchmark tables
├── docs/                      # Automated comparison & ablation plots
├── requirements.txt
└── .gitignore
```

## Quick Start

1. Install dependencies:
   ```bash
   pip install -r requirements.txt
   ```
2. Place the SQLite ENC database files in the parent directory *(raw chart `.db` files are excluded from this repository)* and run:
   ```bash
   python 09_final_4algos.py
   ```
3. To test live NMEA-0183 UDP telemetry streaming with **OpenCPN** (configure a UDP input connection on `127.0.0.1:10110`):
   ```bash
   python demo_udp_ship.py
   ```

---

## 中文简介

本项目是一个基于 Python 的**多算法路径规划自动化评测与实时 NMEA-0183 UDP 仿真验证平台**，核心工作包括：
1. **9 步模块化重构与缺陷定位**：将复杂路径规划流程拆解为数据读取、多边形环境建模、定线制流向建模、双层混合 A\*、转角惩罚消融、敏感性分析及 4 算法自动评测，并在复现验证中定位修复 3 处底层代码缺陷；
2. **自动化量化基准测试**：针对两种船型（225 m / 111 m）批量对比 4 种算法，自动导出 CSV 指标表与对比图；双层混合 A\* 计算耗时由 `2.34–2.91 s` 降至 **`0.29–0.34 s`（提速 6.8–10.2 倍）**，流向角偏差降至 `0.06°`，满足定线制合规要求；
3. **实时通信可视化联调**：编写基于 UDP Socket 的 NMEA-0183（`$GPRMC` / `$HEHDT`）报文发送脚本，打通 OpenCPN 电子海图实时动态轨迹验证闭环。
