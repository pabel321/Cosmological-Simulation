#include "Density.hpp"

#include <vtkXMLPolyDataReader.h>
#include <vtkXMLImageDataWriter.h>
#include <vtkImageData.h>
#include <vtkPoints.h>
#include <vtkPointData.h>
#include <vtkFloatArray.h>
#include <vtkIntArray.h>
#include <vtkPolyData.h>
#include <vtkNew.h>

#include "AmiraWriter.hpp"

#include <cmath>
#include <iostream>
#include <algorithm>
#include <limits>
#include <string>
#include <vector>
#include <queue>
#include <array>
#include <chrono>
#include <iomanip>

namespace vispro
{
    static inline double WendlandC4(double r, double H)
    {
        if (r >= H) return 0.0;

        const double pi = 3.14159265358979323846;
        const double eta = r / H;
        const double t = 1.0 - eta;

        const double C = 495.0 / (32.0 * pi * H * H * H);
        const double poly = (1.0 + 6.0 * eta + (35.0 / 3.0) * eta * eta);

        return C * std::pow(t, 6.0) * poly;
    }

    static inline int PIdx(int ix, int iy, int iz, int dims0, int dims1)
    {
        return iz * (dims0 * dims1) + iy * dims0 + ix;
    }

    void Density::Compute(const char* ParticlesPath, const char* DensityPath)
    {
        auto totalDensityStart = std::chrono::high_resolution_clock::now();
        // ======================================================
        // 1) READ PARTICLES (.vtp)
        // ======================================================
        vtkNew<vtkXMLPolyDataReader> reader;
        reader->SetFileName(ParticlesPath);
        reader->Update();

        vtkPolyData* particles = reader->GetOutput();
        if (!particles)
        {
            std::cerr << "Error: Could not read particle file " << ParticlesPath << std::endl;
            return;
        }

        vtkPoints* pts = particles->GetPoints();
        vtkPointData* pd = particles->GetPointData();

        if (!pts)
        {
            std::cerr << "Error: No particles found in file " << ParticlesPath << std::endl;
            return;
        }

        vtkIdType numParticles = pts->GetNumberOfPoints();
        std::cout << "Particles loaded: " << numParticles << std::endl;

        vtkFloatArray* massArr = nullptr;
        if (pd) massArr = vtkFloatArray::SafeDownCast(pd->GetArray("mass"));

        vtkFloatArray* hhArr = nullptr;
        if (pd) hhArr = vtkFloatArray::SafeDownCast(pd->GetArray("hh"));

        // ======================================================
        // 2) CREATE REGULAR POINT GRID
        // ======================================================
        double bounds[6];
        particles->GetBounds(bounds);

        int nx = 127;
        int ny = 127;
        int nz = 127;

        double dx = (bounds[1] - bounds[0]) / nx;
        double dy = (bounds[3] - bounds[2]) / ny;
        double dz = (bounds[5] - bounds[4]) / nz;

        vtkNew<vtkImageData> grid;
        grid->SetDimensions(nx + 1, ny + 1, nz + 1); // point grid
        grid->SetOrigin(bounds[0], bounds[2], bounds[4]);
        grid->SetSpacing(dx, dy, dz);
        grid->AllocateScalars(VTK_FLOAT, 1);
        grid->GetPointData()->GetArray(0)->SetName("density");

        const int dims0 = nx + 1;
        const int dims1 = ny + 1;
        const int dims2 = nz + 1;
        const int totalPoints = dims0 * dims1 * dims2;

        float* density = static_cast<float*>(grid->GetScalarPointer());
        for (int i = 0; i < totalPoints; ++i)
            density[i] = 0.0f;

        double H = 2.0 * std::max({ dx, dy, dz });

        int rx = static_cast<int>(std::ceil(H / dx));
        int ry = static_cast<int>(std::ceil(H / dy));
        int rz = static_cast<int>(std::ceil(H / dz));

        // ======================================================
        // 3) COMPUTE DENSITY ON GRID POINTS
        // ======================================================
        for (vtkIdType i = 0; i < numParticles; ++i)
        {
            double p[3];
            pts->GetPoint(i, p);

            double mi = 1.0;
            if (massArr) mi = static_cast<double>(massArr->GetValue(i));

            double hh = H;
            if (hhArr) hh = static_cast<double>(hhArr->GetValue(i));

            int cx = static_cast<int>((p[0] - bounds[0]) / dx);
            int cy = static_cast<int>((p[1] - bounds[2]) / dy);
            int cz = static_cast<int>((p[2] - bounds[4]) / dz);

            for (int iz = cz - rz; iz <= cz + rz; ++iz)
            {
                if (iz < 0 || iz > nz) continue;

                for (int iy = cy - ry; iy <= cy + ry; ++iy)
                {
                    if (iy < 0 || iy > ny) continue;

                    for (int ix = cx - rx; ix <= cx + rx; ++ix)
                    {
                        if (ix < 0 || ix > nx) continue;

                        double xg = bounds[0] + ix * dx;
                        double yg = bounds[2] + iy * dy;
                        double zg = bounds[4] + iz * dz;

                        double dxp = p[0] - xg;
                        double dyp = p[1] - yg;
                        double dzp = p[2] - zg;

                        double r = std::sqrt(dxp * dxp + dyp * dyp + dzp * dzp);

                        double w = WendlandC4(r, hh);
                        if (w == 0.0) continue;

                        int idx = PIdx(ix, iy, iz, dims0, dims1);
                        density[idx] += static_cast<float>(mi * w);
                    }
                }
            }
        }

        bool normalizeTo01 = false;

        if (normalizeTo01)
        {
            float maxVal = 0.0f;
            for (int i = 0; i < totalPoints; ++i)
                maxVal = std::max(maxVal, density[i]);

            if (maxVal > 0.0f)
            {
                for (int i = 0; i < totalPoints; ++i)
                    density[i] /= maxVal;
            }
        }

        float minD = std::numeric_limits<float>::infinity();
        float maxD = -std::numeric_limits<float>::infinity();

        for (int i = 0; i < totalPoints; ++i)
        {
            minD = std::min(minD, density[i]);
            maxD = std::max(maxD, density[i]);
        }

        std::cout << "Density range: [" << minD << ", " << maxD << "]\n";

        // ======================================================
        // 4) APPLY THRESHOLD -> CREATE VOID MASK
        //    YOUR REQUESTED LOGIC:
        //    0 = void
        //    1 = non-void / web
        // ======================================================
        const float T_void = 0.01f; 

        vtkNew<vtkFloatArray> voidMask;
        voidMask->SetName("voidMask_point");
        voidMask->SetNumberOfComponents(1);
        voidMask->SetNumberOfTuples(totalPoints);

        int voidPointCount = 0;

        for (int i = 0; i < totalPoints; ++i)
        {
            float d = density[i];

            if (d < T_void)
            {
                voidMask->SetValue(i, 0.0f); // void
                ++voidPointCount;
            }
            else
            {
                voidMask->SetValue(i, 1.0f); // non-void / web
            }
        }

        grid->GetPointData()->AddArray(voidMask);

        std::cout << "Void threshold used: " << T_void << "\n";
        std::cout << "Void points: " << voidPointCount << " / " << totalPoints << "\n";

        // ======================================================
        // 5) CONNECTED COMPONENT LABELING -> VOID ID
        //    IMPORTANT:
        //    Since voidMask = 0 means void,
        //    we label connected points where voidMask == 0
        // ======================================================
        vtkNew<vtkIntArray> voidId;
        voidId->SetName("voidId_point");
        voidId->SetNumberOfComponents(1);
        voidId->SetNumberOfTuples(totalPoints);

        for (int i = 0; i < totalPoints; ++i)
            voidId->SetValue(i, 0);

        auto inside = [&](int x, int y, int z) -> bool
            {
                return (x >= 0 && x <= nx &&
                    y >= 0 && y <= ny &&
                    z >= 0 && z <= nz);
            };

        const int dxN[6] = { -1, 1, 0, 0, 0, 0 };
        const int dyN[6] = { 0, 0, -1, 1, 0, 0 };
        const int dzN[6] = { 0, 0, 0, 0, -1, 1 };

        int currentVoidId = 0;
        std::vector<int> voidSizes;

        for (int iz = 0; iz <= nz; ++iz)
        {
            for (int iy = 0; iy <= ny; ++iy)
            {
                for (int ix = 0; ix <= nx; ++ix)
                {
                    int startIdx = PIdx(ix, iy, iz, dims0, dims1);

                    // skip non-void points
                    if (voidMask->GetValue(startIdx) > T_void)
                        continue;

                    // already labeled
                    if (voidId->GetValue(startIdx) != 0)
                        continue;

                    ++currentVoidId;
                    int currentSize = 0;

                    std::queue<std::array<int, 3>> q;
                    q.push({ ix, iy, iz });
                    voidId->SetValue(startIdx, currentVoidId);

                    while (!q.empty())
                    {
                        std::array<int, 3> p = q.front();
                        q.pop();

                        int cx = p[0];
                        int cy = p[1];
                        int cz = p[2];

                        ++currentSize;

                        for (int n = 0; n < 6; ++n)
                        {
                            int nx2 = cx + dxN[n];
                            int ny2 = cy + dyN[n];
                            int nz2 = cz + dzN[n];

                            if (!inside(nx2, ny2, nz2))
                                continue;

                            int nid = PIdx(nx2, ny2, nz2, dims0, dims1);

                            // only continue through void points
                            if (voidMask->GetValue(nid) > T_void)
                                continue;

                            if (voidId->GetValue(nid) != 0)
                                continue;

                            voidId->SetValue(nid, currentVoidId);
                            q.push({ nx2, ny2, nz2 });
                        }
                    }

                    voidSizes.push_back(currentSize);
                }
            }
        }

        grid->GetPointData()->AddArray(voidId);

        std::cout << "Number of separate voids: " << currentVoidId << "\n";
        for (int i = 0; i < static_cast<int>(voidSizes.size()); ++i)
        {
            std::cout << "Void " << (i + 1)
                << " size (points) = " << voidSizes[i] << "\n";
        }

        // ======================================================
        // 6) SAVE OUTPUT
        // ======================================================
        //AmiraWriter::WriteScalarField(DensityPath, "density", grid);

        vtkNew<vtkXMLImageDataWriter> writer;
        writer->SetFileName((std::string(DensityPath) + ".vti").c_str());
        writer->SetInputData(grid);
        writer->Write();

        std::cout << "Density field saved to: " << DensityPath << ".vti" << std::endl;

        auto totalDensityEnd = std::chrono::high_resolution_clock::now();

        double totalDensitySeconds =
            std::chrono::duration<double>(totalDensityEnd - totalDensityStart).count();

        std::cout << std::fixed << std::setprecision(4);
        std::cout << "Total density runtime: "
            << totalDensitySeconds << " seconds" << std::endl;
    }
}