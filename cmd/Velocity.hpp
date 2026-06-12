#pragma once

namespace vispro
{
	// writes the velocity of a given time step in the amira format.
	class Velocity
	{
	public:
		// receives the paths to the vtkimagedata file of velocity (input) and converts it to the amira format (output)
		static void Compute(const char* ParticlesPath, const char* VelocityPath);
	};
}