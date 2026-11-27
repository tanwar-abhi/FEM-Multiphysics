#pragma once

#include <string>
#include <map>


namespace Neuman
{
	enum class  BoundaryVariable
	{
		Displacement_X,
		Displacement_Y,
		Displacement_Z,
		Traction,
		Velocity_X,
		Velocity_Y,
		Velocity_Z,
		ConvectiveHeatTransfer,
		HeatFlux,
		HeatSourceSink,
		Temperature,
		Unknown
	};

	enum class BoundaryType
	{
		
	}
	
	
	class NeumannBC
	{
		private:
		std::string name;
	
		std::string _meshFile;
		std::string _meshField;
	
		BoundaryType lookupBoundaryType();
	
		
		public:
		NeumannBC();
	
		NeumannBC(const std::string& inputFileDirectory);
	
		~NeumannBC();
	
		// Type of Variable defined on the Neumann Boundary
		NeumannBoundaryType variable = NeumannBoundaryType::Unknown;
	
		BoundaryType boundaryType = BoundaryType::Unknown;
	
		// Scalor value (depending on type of variable)
		double value{0};
	
		// Array of values (depending upon type of variable)
		double values[3] = {0, 0, 0};
	
		void setMeshFileName(const std::string& fileName);
		std::string getFileName() const;
	
	};
}


