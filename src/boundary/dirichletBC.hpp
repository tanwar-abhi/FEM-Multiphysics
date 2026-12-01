#pragma once

#include <map>
#include <string>

#include <spdlog/spdlog.h>

namespace Dirichlet
{
	enum class BoundaryType
	{
		Constant,
		Temporal,
		ConstantNodalFile,
		TemporalNodalFile,
		Unknown
	};

	// This parameter can take “dispX”, “dispY”, “dispZ”, “velX”, “velY”, “velZ”, "temperature", "bodyForce", "fixed", "free"
	enum class BoundaryVariable
	{
		Displacement_X,
		Displacement_Y,
		Displacement_Z,
		Velocity_X,
		Velocity_Y,
		Velocity_Z,
		Temperature,
		BodyForce,
		Fixed,
		Free,
		Unknown
	};

	class Boundary
	{
		private:
		// name is a string, that will help to distinguish between multiple boundary conditions
		std::string name;

		// Path and Name of the mesh file
		std::string meshFile;

		// This is the physicalId defined in gmsh
		std::string meshField;

		// filename ????
		std::string filename;

		// Elemental Tag Id
		int elemTagId;

		public:
		// Default Constructor and Destructor
		Boundary();
		Boundary(const std::string& fileName) : meshFile{fileName}{};
		~Boundary();

		// Type of Dirichlet boundary
		// 1=constant, 2=temporal, 3 = constant Nodal FileInput, 4 = temporal Nodal FileInput
		BoundaryType type = BoundaryType::Unknown;

		// variable defined on this dirichlet boundary
		// This parameter can take “dispX”, “dispY”, “dispZ”, “velX”, “velY”, “velZ”, "temperature", "bodyForce", "fixed", "free"
		BoundaryVariable variable = BoundaryVariable::Unknown;

		// Scalor value (depend upon type of variables)
		double value = 0;

		// array values (depend upon type of variables)
		double values[3] = {0, 0, 0};

		void setName(const std::string& value);
		std::string getName() const;

		void setMeshField(const std::string& value);
		std::string getMeshField() const;

		void setMeshFileName(const std::string& value);
		std::string getMeshFileName() const;

		int getElementTagId() const;
	};
}
