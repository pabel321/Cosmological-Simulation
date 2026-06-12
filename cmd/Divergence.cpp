#include "Divergence.hpp"

#include <vtkXMLImageDataReader.h>
#include <vtkXMLImageDataWriter.h>
#include <vtkImageData.h>
#include <vtkPointData.h>
#include <vtkCellData.h>
#include <vtkFloatArray.h>
#include <vtkIntArray.h>
#include <vtkNew.h>

#include "AmiraWriter.hpp"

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
    static inline int PIdx(int ix, int iy, int iz, int dims0, int dims1)
    {
        return iz * (dims0 * dims1) + iy * dims0 + ix;
    }

    static inline int CIdx(int ix, int iy, int iz, int nx, int ny)
    {
        return iz * (nx * ny) + iy * nx + ix;
    }

    void Divergence::Compute(const char* VelocityPath, const char* DivergencePath)
    {
        auto totalDivergenceStart = std::chrono::high_resolution_clock::now();
        // =========================
        // 1) READ VELOCITY GRID
        // =========================
        const std::string velVti = std::string(VelocityPath) + ".vti";

        vtkNew<vtkXMLImageDataReader> reader;
        reader->SetFileName(velVti.c_str());
        reader->Update();

        vtkImageData* grid = reader->GetOutput();
        if (!grid)
        {
            std::cerr << "Error: Could not read grid from " << velVti << std::endl;
            return;
        }

        vtkPointData* pd = grid->GetPointData();
        if (!pd)
        {
            std::cerr << "Error: No point data in velocity grid " << velVti << std::endl;
            return;
        }

        vtkFloatArray* u = vtkFloatArray::SafeDownCast(pd->GetArray("u"));
        vtkFloatArray* v = vtkFloatArray::SafeDownCast(pd->GetArray("v"));
        vtkFloatArray* w = vtkFloatArray::SafeDownCast(pd->GetArray("w"));
        if (!u || !v || !w)
        {
            std::cerr << "Error: Velocity arrays u, v, w not found in " << velVti << std::endl;
            return;
        }

        int dims[3];
        grid->GetDimensions(dims); // point dimensions

        const int nx = dims[0] - 1; // cell dimensions
        const int ny = dims[1] - 1;
        const int nz = dims[2] - 1;

        double spacing[3];
        grid->GetSpacing(spacing);

        const double dx = spacing[0];
        const double dy = spacing[1];
        const double dz = spacing[2];

        const int totalPoints = dims[0] * dims[1] * dims[2];
        const int totalCells = nx * ny * nz;

        std::cout << "Velocity grid loaded from: " << velVti
            << " | points: " << totalPoints
            << " | cells: " << totalCells << std::endl;

        auto getP = [&](vtkFloatArray* arr, int ix, int iy, int iz) -> float
            {
                return arr->GetValue(PIdx(ix, iy, iz, dims[0], dims[1]));
            };

        // =========================
        // 2) COMPUTE CELL-CENTERED DIVERGENCE
        // =========================
        vtkNew<vtkFloatArray> divCell;
        divCell->SetName("divergence_cell");
        divCell->SetNumberOfComponents(1);
        divCell->SetNumberOfTuples(totalCells);

        float minDiv = std::numeric_limits<float>::infinity();
        float maxDiv = -std::numeric_limits<float>::infinity();

        for (int iz = 0; iz < nz; ++iz)
        {
            for (int iy = 0; iy < ny; ++iy)
            {
                for (int ix = 0; ix < nx; ++ix)
                {
                    // Average u on right and left cell faces
                    const float uR =
                        0.25f * (getP(u, ix + 1, iy, iz) +
                            getP(u, ix + 1, iy + 1, iz) +
                            getP(u, ix + 1, iy, iz + 1) +
                            getP(u, ix + 1, iy + 1, iz + 1));

                    const float uL =
                        0.25f * (getP(u, ix, iy, iz) +
                            getP(u, ix, iy + 1, iz) +
                            getP(u, ix, iy, iz + 1) +
                            getP(u, ix, iy + 1, iz + 1));

                    // Average v on top and bottom cell faces
                    const float vT =
                        0.25f * (getP(v, ix, iy + 1, iz) +
                            getP(v, ix + 1, iy + 1, iz) +
                            getP(v, ix, iy + 1, iz + 1) +
                            getP(v, ix + 1, iy + 1, iz + 1));

                    const float vB =
                        0.25f * (getP(v, ix, iy, iz) +
                            getP(v, ix + 1, iy, iz) +
                            getP(v, ix, iy, iz + 1) +
                            getP(v, ix + 1, iy, iz + 1));

                    // Average w on front and back cell faces
                    const float wF =
                        0.25f * (getP(w, ix, iy, iz + 1) +
                            getP(w, ix + 1, iy, iz + 1) +
                            getP(w, ix, iy + 1, iz + 1) +
                            getP(w, ix + 1, iy + 1, iz + 1));

                    const float wK =
                        0.25f * (getP(w, ix, iy, iz) +
                            getP(w, ix + 1, iy, iz) +
                            getP(w, ix, iy + 1, iz) +
                            getP(w, ix + 1, iy + 1, iz));

                    const float dudx = (uR - uL) / static_cast<float>(dx);
                    const float dvdy = (vT - vB) / static_cast<float>(dy);
                    const float dwdz = (wF - wK) / static_cast<float>(dz);

                    const float div = dudx + dvdy + dwdz;

                    const int cidx = CIdx(ix, iy, iz, nx, ny);
                    divCell->SetValue(cidx, div);

                    minDiv = std::min(minDiv, div);
                    maxDiv = std::max(maxDiv, div);
                }
            }
        }

        vtkCellData* cd = grid->GetCellData();
        cd->AddArray(divCell);

        std::cout << "Divergence range: [" << minDiv << ", " << maxDiv << "]" << std::endl;

        const float threshold = 50.0f;

        vtkNew<vtkFloatArray> voidMask;
        voidMask->SetName("voidMask_cell");
        voidMask->SetNumberOfComponents(1);
        voidMask->SetNumberOfTuples(totalCells);

        int voidCellCount = 0;

        for (int i = 0; i < totalCells; ++i)
        {
            const float d = divCell->GetValue(i);

            if (d > threshold)
            {
                voidMask->SetValue(i, 1.0f);
                ++voidCellCount;
            }
            else
            {
                voidMask->SetValue(i, 0.0f);
            }
        }

        cd->AddArray(voidMask);

        std::cout << "Threshold used: " << threshold << std::endl;
        std::cout << "Void cells: " << voidCellCount << " / " << totalCells << std::endl;

        // =========================
        // 4) CONNECTED COMPONENT LABELING -> VOID ID
        //    6-neighborhood
        // =========================
        vtkNew<vtkIntArray> voidId;
        voidId->SetName("voidId_cell");
        voidId->SetNumberOfComponents(1);
        voidId->SetNumberOfTuples(totalCells);

        for (int i = 0; i < totalCells; ++i)
        {
            voidId->SetValue(i, 0);
        }

        auto inside = [&](int x, int y, int z) -> bool
            {
                return (x >= 0 && x < nx &&
                    y >= 0 && y < ny &&
                    z >= 0 && z < nz);
            };

        const int dxN[6] = { -1, 1, 0, 0, 0, 0 };
        const int dyN[6] = { 0, 0,-1, 1, 0, 0 };
        const int dzN[6] = { 0, 0, 0, 0,-1, 1 };

        int currentVoidId = 0;
        std::vector<int> voidSizes;

        for (int iz = 0; iz < nz; ++iz)
        {
            for (int iy = 0; iy < ny; ++iy)
            {
                for (int ix = 0; ix < nx; ++ix)
                {
                    const int startIdx = CIdx(ix, iy, iz, nx, ny);

                    if (voidMask->GetValue(startIdx) < 0.5f)
                        continue;

                    if (voidId->GetValue(startIdx) != 0)
                        continue;

                    ++currentVoidId;
                    int currentSize = 0;

                    std::queue<std::array<int, 3>> q;
                    q.push({ ix, iy, iz });
                    voidId->SetValue(startIdx, currentVoidId);

                    while (!q.empty())
                    {
                        const std::array<int, 3> p = q.front();
                        q.pop();

                        const int cx = p[0];
                        const int cy = p[1];
                        const int cz = p[2];

                        ++currentSize;

                        for (int n = 0; n < 6; ++n)
                        {
                            const int nx2 = cx + dxN[n];
                            const int ny2 = cy + dyN[n];
                            const int nz2 = cz + dzN[n];

                            if (!inside(nx2, ny2, nz2))
                                continue;

                            const int nid = CIdx(nx2, ny2, nz2, nx, ny);

                            if (voidMask->GetValue(nid) < 0.5f)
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

        cd->AddArray(voidId);

        vtkNew<vtkIntArray> voidColor25;
        voidColor25->SetName("voidColor25_cell");
        voidColor25->SetNumberOfComponents(1);
        voidColor25->SetNumberOfTuples(totalCells);

        const int numColors = 25;

        for (int i = 0; i < totalCells; ++i)
        {
            const int id = voidId->GetValue(i);

            if (id == 0)
            {
                voidColor25->SetValue(i, 0); // non-void
            }
            else
            {
                const int repeatedColor = ((id - 1) % numColors) + 1;
                voidColor25->SetValue(i, repeatedColor);
            }
        }

        cd->AddArray(voidColor25);

        std::cout << "Number of separate voids: " << currentVoidId << std::endl;
        std::cout << "Repeated color categories: " << numColors << " (1.." << numColors << ", then repeat)" << std::endl;

        for (int i = 0; i < static_cast<int>(voidSizes.size()); ++i)
        {
            std::cout << "Void " << (i + 1)
                << " size (cells) = " << voidSizes[i] << std::endl;
        }

        // =========================
        // 5) SAVE OUTPUT
        // =========================
        vtkNew<vtkXMLImageDataWriter> writer;
        writer->SetFileName((std::string(DivergencePath) + ".vti").c_str());
        writer->SetInputData(grid);
        writer->Write();

        std::cout << "Saved to: " << DivergencePath << ".vti" << std::endl;
        auto totalDivergenceEnd = std::chrono::high_resolution_clock::now();

        double totalDivergenceSeconds =
            std::chrono::duration<double>(totalDivergenceEnd - totalDivergenceStart).count();

        std::cout << std::fixed << std::setprecision(4);
        std::cout << "Total divergence runtime: "
            << totalDivergenceSeconds << " seconds" << std::endl;
    }
}