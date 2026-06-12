#include "Velocity.hpp"

#include <vtkXMLPolyDataReader.h>
#include <vtkXMLImageDataWriter.h>
#include <vtkImageData.h>
#include <vtkPoints.h>
#include <vtkPointData.h>
#include <vtkFloatArray.h>
#include <vtkPolyData.h>
#include <vtkNew.h>

#include "AmiraWriter.hpp"

#include <cmath>
#include <iostream>
#include <algorithm>
#include <limits>
#include <string>

namespace vispro
{
    static inline double WendlandC4(double r, double H)
    {
        if (r >= H) return 0.0;

        const double pi = 3.14159265358979323846;
        const double eta = r / H;
        const double t = 1.0 - eta; // (1 - η)

        const double C = 495.0 / (32.0 * pi * H * H * H);
        const double poly = (1.0 + 6.0 * eta + (35.0 / 3.0) * eta * eta);

        return C * std::pow(t, 6.0) * poly;
    }

    static inline int Idx(int ix, int iy, int iz, int nx, int ny)
    {
        return iz * ((nx + 1) * (ny + 1)) + iy * (nx + 1) + ix;
    }

    void Velocity::Compute(const char* ParticlesPath, const char* VelocityPath)
    {
        // ======================================================
        // 1) READ PARTICLES (.vtp)
        // ======================================================
        vtkNew<vtkXMLPolyDataReader> reader;
        reader->SetFileName(ParticlesPath);
        reader->Update();

        vtkPolyData* particles = reader->GetOutput();
        vtkPoints* pts = particles->GetPoints();
        vtkPointData* pd = particles->GetPointData();

        if (!pts)
        {
            std::cerr << "Error: No particles found in file "
                << ParticlesPath << std::endl;
            return;
        }

        vtkIdType numParticles = pts->GetNumberOfPoints();
        std::cout << "Particles loaded: " << numParticles << std::endl;

        // Dataset spec: velocities stored as vx,vy,vz (km/s)
        vtkFloatArray* vxArr = nullptr;
        vtkFloatArray* vyArr = nullptr;
        vtkFloatArray* vzArr = nullptr;

        if (pd)
        {
            vxArr = vtkFloatArray::SafeDownCast(pd->GetArray("vx"));
            vyArr = vtkFloatArray::SafeDownCast(pd->GetArray("vy"));
            vzArr = vtkFloatArray::SafeDownCast(pd->GetArray("vz"));
        }

        if (!vxArr || !vyArr || !vzArr)
        {
            std::cerr << "Error: Missing velocity arrays (vx, vy, vz) in .vtp\n";
            return;
        }

        // Dataset spec: hh exists (SPH smoothing length) in Mpc/h
        vtkFloatArray* hhArr = nullptr;
        if (pd) hhArr = vtkFloatArray::SafeDownCast(pd->GetArray("hh"));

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

        const int totalPoints = (nx + 1) * (ny + 1) * (nz + 1);

        // Velocity arrays on grid points: u,v,w (km/s)
        vtkNew<vtkFloatArray> u;
        vtkNew<vtkFloatArray> v;
        vtkNew<vtkFloatArray> w;
        vtkNew<vtkFloatArray> wsum; 

        u->SetName("u");       u->SetNumberOfComponents(1); u->SetNumberOfTuples(totalPoints);
        v->SetName("v");       v->SetNumberOfComponents(1); v->SetNumberOfTuples(totalPoints);
        w->SetName("w");       w->SetNumberOfComponents(1); w->SetNumberOfTuples(totalPoints);
        wsum->SetName("wsum"); wsum->SetNumberOfComponents(1); wsum->SetNumberOfTuples(totalPoints);

        for (int i = 0; i < totalPoints; ++i)
        {
            u->SetValue(i, 0.0f);
            v->SetValue(i, 0.0f);
            w->SetValue(i, 0.0f);
            wsum->SetValue(i, 0.0f);
        }

        grid->GetPointData()->AddArray(u);
        grid->GetPointData()->AddArray(v);
        grid->GetPointData()->AddArray(w);
        grid->GetPointData()->AddArray(wsum);

        double Hdefault = 2.0 * std::max({ dx, dy, dz });

        for (vtkIdType i = 0; i < numParticles; ++i)
        {
            double p[3];
            pts->GetPoint(i, p);

            const double vxi = static_cast<double>(vxArr->GetValue(i));
            const double vyi = static_cast<double>(vyArr->GetValue(i));
            const double vzi = static_cast<double>(vzArr->GetValue(i));

            double hh = Hdefault;
            if (hhArr) hh = static_cast<double>(hhArr->GetValue(i));
            if (hh <= 0.0) hh = Hdefault;

            // per-particle neighbor radius in grid steps
            int rx = static_cast<int>(std::ceil(hh / dx));
            int ry = static_cast<int>(std::ceil(hh / dy));
            int rz = static_cast<int>(std::ceil(hh / dz));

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

                        double W = WendlandC4(r, hh);
                        if (W == 0.0) continue;

                        int idx = Idx(ix, iy, iz, nx, ny);

                        u->SetValue(idx, u->GetValue(idx) + static_cast<float>(vxi * W));
                        v->SetValue(idx, v->GetValue(idx) + static_cast<float>(vyi * W));
                        w->SetValue(idx, w->GetValue(idx) + static_cast<float>(vzi * W));

                        wsum->SetValue(idx, wsum->GetValue(idx) + static_cast<float>(W));
                    }
                }
            }
        }

        // Final weighted average
        for (int i = 0; i < totalPoints; ++i)
        {
            float s = wsum->GetValue(i);
            if (s > 1e-12f)
            {
                u->SetValue(i, u->GetValue(i) / s);
                v->SetValue(i, v->GetValue(i) / s);
                w->SetValue(i, w->GetValue(i) / s);
            }
            else
            {
                u->SetValue(i, 0.0f);
                v->SetValue(i, 0.0f);
                w->SetValue(i, 0.0f);
            }
        }

        grid->GetPointData()->RemoveArray("wsum");

        
        AmiraWriter::WriteVectorField(VelocityPath, "u", "v", "w", grid);

        vtkNew<vtkXMLImageDataWriter> writer;
        writer->SetFileName((std::string(VelocityPath) + ".vti").c_str());
        writer->SetInputData(grid);
        writer->Write();

        std::cout << "Velocity field saved to: " << VelocityPath << std::endl;
    }
}