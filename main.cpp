#include <iostream>
#include <vector>
#include <cmath>
#include <chrono>
#include <iomanip>
#include <algorithm>

struct Mesh2D {
    int nx, ny;             // Number of nodes in x and y
    double Lx, Ly;          // Physical domain size
    double dx, dy;          // Grid spacing
    std::vector<double> u;  // Nodal field values (e.g., temperature or stress)

    Mesh2D(int nx_, int ny_, double Lx_ = 1.0, double Ly_ = 1.0)
        : nx(nx_), ny(ny_), Lx(Lx_), Ly(Ly_),
          dx(Lx_ / (nx_ - 1)), dy(Ly_ / (ny_ - 1)),
          u(nx_ * ny_, 0.0) {}

    // Row-major 2D indexing
    inline double& at(int i, int j) { return u[j * nx + i]; }
    inline double  at(int i, int j) const { return u[j * nx + i]; }

    inline double x(int i) const { return i * dx; }
    inline double y(int j) const { return j * dy; }
};

// Analytical test field (smooth 2D distribution like stress/temperature)
double exactField(double x, double y) {
    const double PI = 3.14159265358979323846;
    return std::sin(PI * x) * std::cos(PI * y);
}

// Populate a mesh with the exact analytical values
void initializeAnalytical(Mesh2D& mesh) {
    for (int j = 0; j < mesh.ny; ++j) {
        for (int i = 0; i < mesh.nx; ++i) {
            mesh.at(i, j) = exactField(mesh.x(i), mesh.y(j));
        }
    }
}

// Bilinear interpolation from coarse source mesh onto a target (x, y) coordinate
double interpolateBilinear(const Mesh2D& src, double x, double y) {
    // Clamp coordinates inside domain bounds
    x = std::clamp(x, 0.0, src.Lx);
    y = std::clamp(y, 0.0, src.Ly);

    // Find containing cell indices
    int i0 = std::min(static_cast<int>(x / src.dx), src.nx - 2);
    int j0 = std::min(static_cast<int>(y / src.dy), src.ny - 2);
    int i1 = i0 + 1;
    int j1 = j0 + 1;

    // Local normalized coordinates [0, 1] inside cell
    double tx = (x - src.x(i0)) / src.dx;
    double ty = (y - src.y(j0)) / src.dy;

    // 4 corner nodal values
    double u00 = src.at(i0, j0);
    double u10 = src.at(i1, j0);
    double u01 = src.at(i0, j1);
    double u11 = src.at(i1, j1);

    // Bilinear interpolation
    return (1.0 - tx) * (1.0 - ty) * u00 +
           tx         * (1.0 - ty) * u10 +
           (1.0 - tx) * ty         * u01 +
           tx         * ty         * u11;
}

// Transfer entire field from source mesh to target mesh and benchmark
void runConvergenceTest(int coarseN, int targetN) {
    Mesh2D coarse(coarseN, coarseN);
    Mesh2D target(targetN, targetN);

    initializeAnalytical(coarse);

    auto start = std::chrono::high_resolution_clock::now();

    double maxErr = 0.0;
    double sumSqErr = 0.0;

    for (int j = 0; j < target.ny; ++j) {
        for (int i = 0; i < target.nx; ++i) {
            double x = target.x(i);
            double y = target.y(j);

            double interpVal = interpolateBilinear(coarse, x, y);
            target.at(i, j) = interpVal;

            double err = std::abs(interpVal - exactField(x, y));
            if (err > maxErr) maxErr = err;
            sumSqErr += err * err;
        }
    }

    auto end = std::chrono::high_resolution_clock::now();
    double ms = std::chrono::duration<double, std::milli>(end - start).count();
    double rmse = std::sqrt(sumSqErr / (target.nx * target.ny));

    std::cout << std::setw(6) << coarseN << "x" << std::left << std::setw(4) << coarseN
              << std::right << std::setw(10) << targetN << "x" << std::left << std::setw(4) << targetN
              << std::right << std::setw(14) << std::scientific << std::setprecision(3) << maxErr
              << std::setw(14) << rmse
              << std::setw(10) << std::fixed << std::setprecision(3) << ms << " ms\n";
}

int main() {
    std::cout << "=== MeshTransfer2D: Bilinear Mesh-to-Mesh Interpolation ===\n";
    std::cout << "Field: u(x, y) = sin(pi*x) * cos(pi*y) on [0, 1] x [0, 1]\n\n";

    std::cout << std::setw(11) << "Source"
              << std::setw(15) << "Target"
              << std::setw(14) << "Max Error"
              << std::setw(14) << "RMSE (L2)"
              << std::setw(13) << "Runtime\n";
    std::cout << std::string(67, '-') << "\n";

    // Fixed fine target mesh (201x201 = 40,401 nodes), refine source mesh
    const int targetN = 201;
    for (int coarseN : {11, 21, 41, 81, 161}) {
        runConvergenceTest(coarseN, targetN);
    }

    return 0;
}