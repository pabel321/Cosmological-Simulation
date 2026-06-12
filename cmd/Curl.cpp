#include "Curl.hpp"

#include <vtkXMLImageDataReader.h>
#include <vtkXMLImageDataWriter.h>
#include <vtkImageData.h>
#include <vtkPointData.h>
#include <vtkFloatArray.h>

#include "AmiraWriter.hpp"

#include <cmath>
#include <iostream>
#include <string>

namespace vispro
{
    void Curl::Compute(const char* VelocityPath,
        const char* CurlPath)
    {
        // ======================================================
        // 1) READ VELOCITY GRID (.vti)
        // ======================================================
        vtkNew<vtkXMLImageDataReader> reader;
        reader->SetFileName((std::string(VelocityPath) + ".vti").c_str());
        reader->Update();

        vtkImageData* grid = reader->GetOutput();
        vtkPointData* pd = grid->GetPointData();

        if (!grid || !pd)
        {
            std::cerr << "Error: Could not read velocity grid\n";
            return;
        }

        vtkFloatArray* u = vtkFloatArray::SafeDownCast(pd->GetArray("u"));
        vtkFloatArray* v = vtkFloatArray::SafeDownCast(pd->GetArray("v"));
        vtkFloatArray* w = vtkFloatArray::SafeDownCast(pd->GetArray("w"));

        if (!u || !v || !w)
        {
            std::cerr << "Error: Missing u, v, w arrays\n";
            return;
        }

        int dims[3];
        grid->GetDimensions(dims);
        int nx = dims[0];
        int ny = dims[1];
        int nz = dims[2];

        double spacing[3];
        grid->GetSpacing(spacing);
        double dx = spacing[0];
        double dy = spacing[1];
        double dz = spacing[2];

        const int totalPoints = nx * ny * nz;

        std::cout << "Velocity grid loaded: "
            << nx << " x " << ny << " x " << nz << std::endl;

        // ======================================================
        // 2) CREATE CURL MAGNITUDE ARRAY
        // ======================================================
        vtkNew<vtkFloatArray> curlMag;
        curlMag->SetName("curl");
        curlMag->SetNumberOfComponents(1);
        curlMag->SetNumberOfTuples(totalPoints);

        for (int i = 0; i < totalPoints; ++i)
            curlMag->SetValue(i, 0.0f);

        // ======================================================
        // 3) COMPUTE CURL (CENTRAL DIFFERENCES)
        // ======================================================
        for (int iz = 1; iz < nz - 1; ++iz)
        {
            for (int iy = 1; iy < ny - 1; ++iy)
            {
                for (int ix = 1; ix < nx - 1; ++ix)
                {
                    int idx = iz * (nx * ny) + iy * nx + ix;

                    // Partial derivatives
                    double dw_dy =
                        (w->GetValue(idx + nx) - w->GetValue(idx - nx)) / (2.0 * dy);

                    double dv_dz =
                        (v->GetValue(idx + nx * ny) - v->GetValue(idx - nx * ny)) / (2.0 * dz);

                    double du_dz =
                        (u->GetValue(idx + nx * ny) - u->GetValue(idx - nx * ny)) / (2.0 * dz);

                    double dw_dx =
                        (w->GetValue(idx + 1) - w->GetValue(idx - 1)) / (2.0 * dx);

                    double dv_dx =
                        (v->GetValue(idx + 1) - v->GetValue(idx - 1)) / (2.0 * dx);

                    double du_dy =
                        (u->GetValue(idx + nx) - u->GetValue(idx - nx)) / (2.0 * dy);

                    // Curl components
                    double cx = dw_dy - dv_dz;
                    double cy = du_dz - dw_dx;
                    double cz = dv_dx - du_dy;

                    // Curl magnitude
                    double mag = std::sqrt(cx * cx + cy * cy + cz * cz);

                    curlMag->SetValue(idx, static_cast<float>(mag));
                }
            }
        }

        // Attach curl to grid
        pd->AddArray(curlMag);
        pd->SetActiveScalars("curl");

        // ======================================================
        // 4) SAVE OUTPUT
        // ======================================================
        AmiraWriter::WriteScalarField(CurlPath, "curl", grid);

        vtkNew<vtkXMLImageDataWriter> writer;
        writer->SetFileName((std::string(CurlPath) + ".vti").c_str());
        writer->SetInputData(grid);
        writer->Write();

        std::cout << "Curl field saved to: "
            << CurlPath << std::endl;
    }
}