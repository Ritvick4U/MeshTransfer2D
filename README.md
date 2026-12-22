# MeshTransfer2D

A lightweight C++17 tool demonstrating **2D mesh-to-mesh field interpolation** (transferring nodal quantities such as temperature or stress from a coarse source mesh onto a refined target mesh using bilinear interpolation).

## Features
- Row-major contiguous 2D mesh storage for cache-friendly access
- Bilinear cell-based interpolation with boundary clamping
- Automated convergence sweep measuring **Max Error**, **RMSE (L2 Error)**, and runtime against the exact analytical field $u(x, y) = \sin(\pi x)\cos(\pi y)$

## Build & Run
```bash
g++ -std=c++17 -O3 main.cpp -o mesh_transfer
./mesh_transfer