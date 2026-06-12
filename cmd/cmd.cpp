#include <iostream>
#include <string>
/*
#include "Magnitude.hpp"
#include "Vorticity.hpp"
#include "Particles.hpp"
#include "LIC.hpp"
#include "FTLE.hpp"
*/
#include "Density.hpp"
#include "Velocity.hpp"
#include "Divergence.hpp"
#include "Curl.hpp"

static const int num_time_steps = 625;

void ComputeDensity(const std::string& basePath) {
	// for each time step
	for (int time = 0; time < num_time_steps; ++time) {
		char filenameIn[256];
		char filenameOut[256];
		sprintf(filenameIn, "Full.cosmo.%03i.vtp", time );
		sprintf(filenameOut, "Full.cosmo.%03i.Density.am", time );
		vispro::Density::Compute((basePath + filenameIn).c_str(), (basePath + filenameOut).c_str());
		std::cout << "\rDensity: " << (time + 1) << " / " << num_time_steps << std::endl;
	}
}

void ComputeVelocity(const std::string& basePath) {
	// for each time step
	for (int time = 0; time < num_time_steps; ++time) {
		char filenameIn[256];
		char filenameOut[256];
		sprintf(filenameIn, "Full.cosmo.%03i.vtp", time );
		sprintf(filenameOut, "Full.cosmo.%03i.Velocity.am", time );
		vispro::Velocity::Compute((basePath + filenameIn).c_str(), (basePath + filenameOut).c_str());
		std::cout << "\rVelocity: " << (time + 1) << " / " << num_time_steps << std::endl;
	}
}

void ComputeDivergence(const std::string& basePath) {
	// for each time step
	for (int time = 0; time < num_time_steps; ++time) {
		char filenameIn[256];
		char filenameOut[256];
		sprintf(filenameIn, "Full.cosmo.%03i.Velocity.am", time );
		sprintf(filenameOut, "Full.cosmo.%03i.Divergence.am", time );
		vispro::Divergence::Compute((basePath + filenameIn).c_str(), (basePath + filenameOut).c_str());
		std::cout << "\rMagnitude: " << (time + 1) << " / " << num_time_steps << std::endl;
	}
}

void ComputeCurl(const std::string& basePath) {
	// for each time step
	for (int time = 0; time < num_time_steps; ++time) {
		char filenameIn[256];
		char filenameOut[256];
		sprintf(filenameIn, "Full.cosmo.%03i.Velocity.am", time);
		sprintf(filenameOut, "Full.cosmo.%03i.Curl.am", time);
		vispro::Curl::Compute((basePath + filenameIn).c_str(), (basePath + filenameOut).c_str());
		std::cout << "\rMagnitude: " << (time + 1) << " / " << num_time_steps << std::endl;
	}
}
//
//void ComputeVorticity(const std::string& basePath) {
//	// for each time step
//	for (int time = 0; time < num_time_steps; ++time) {
//		char filenameIn[256];
//		char filenameOut[256];
//		sprintf(filenameIn, "halfcylinder-%.2f.am", time * 0.1);
//		sprintf(filenameOut, "halfcylinder-vorticity-%.2f.am", time * 0.1);
//		vispro::Vorticity::Compute((basePath + filenameIn).c_str(), (basePath + filenameOut).c_str());
//		std::cout << "\rVorticity: " << (time + 1) << " / " << num_time_steps;
//	}
//}
//
//void ComputeParticles(const std::string& basePath) {
//	Eigen::AlignedBox3d seeds(Eigen::Vector3d(-0.5, -0.5, -0.5), Eigen::Vector3d(0.5, 0.5, 0.5));
//	vispro::Particles::Compute(basePath.c_str(), seeds,
//		0.05,
//		20);
//}
//
//void ComputeLIC(const std::string& basePath) {
//	// for each time step
//	for (int time = 0; time < num_time_steps; ++time) {
//		char filenameIn[256];
//		char filenameOut[256];
//		sprintf(filenameIn, "halfcylinder-%.2f.am", time * 0.1);
//		sprintf(filenameOut, "halfcylinder-lic-%.2f.am", time * 0.1);
//		vispro::LineIntegralConvolution::Compute((basePath + filenameIn).c_str(), (basePath + filenameOut).c_str(),
//			0.01,	// integration step size
//			20);	// number of integration steps
//		std::cout << "\rLIC: " << (time + 1) << " / " << num_time_steps;
//	}
//}
//
//void ComputeFTLE(const std::string& basePath) {
//	// for each time step
//	for (int time = 0; time < num_time_steps; ++time)
//	{
//		char filenameOut[256];
//		sprintf(filenameOut, "halfcylinder-ftle-%.2f.am", time * 0.1);
//		vispro::FTLE::Compute(basePath.c_str(), (basePath + filenameOut).c_str(),
//			Eigen::Vector3i(640, 240, 80),		// grid resolution
//			-0.01,		// integration step size
//			time * 0.1,	// start time 
//			2.0);		// integration duration
//		std::cout << "\rFTLE: " << (time + 1) << " / " << num_time_steps;
//	}
//}

int main(int argc, char* argv[])
{
	if (argc < 2) {
		// Pass the data base path to the data as command line argument!
		// e.g., D:/halfcylinder3d-Re320_vti/
		return -1;
	}

	//ComputeVelocity(argv[1]);
	//ComputeDivergence(argv[1]);
	//ComputeVorticity(argv[1]);
	//ComputeParticles(argv[1]);
	//ComputeLIC(argv[1]);
	//ComputeFTLE(argv[1]);
	ComputeDensity(argv[1]);
	//ComputeCurl(argv[1]);

	return 0;
}