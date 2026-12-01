#include "dirichletBC.hpp"

// using namespace Dirichlet;

Dirichlet::Boundary::Boundary()
{
	// Default constructor
}

Dirichlet::Boundary::~Boundary()
{
	// Default destructor
}

std::map<std::string, Dirichlet::BoundaryType> boundaryTypeMap = {
	{"CONSTANT", Dirichlet::BoundaryType::Constant},
	{"TEMPORAL", Dirichlet::BoundaryType::Temporal},
	{"CONSTANTNODALFILE", Dirichlet::BoundaryType::ConstantNodalFile},
	{"TEMPORALNODALFILE", Dirichlet::BoundaryType::TemporalNodalFile}
};


Dirichlet::BoundaryType boundaryTypeLookup(const std::string &variable)
{
	auto it = boundaryTypeMap.find(variable);
	if (it != boundaryTypeMap.end())
	{
		spdlog::debug("Boundary type lookup result = {}", it->first);
		return it->second;
	}
	spdlog::critical("Boundary type not found in map lookup , variable = {}", variable);
	return Dirichlet::BoundaryType::Unknown;
}


std::map<std::string, Dirichlet::BoundaryVariable> boundaryVariableMap = {
	{"DISPX", Dirichlet::BoundaryVariable::Displacement_X},
	{"DISPY", Dirichlet::BoundaryVariable::Displacement_Y},
	{"DISPZ", Dirichlet::BoundaryVariable::Displacement_Z},
	{"VELOCITYX", Dirichlet::BoundaryVariable::Velocity_X},
	{"VELOCITYY", Dirichlet::BoundaryVariable::Velocity_Y},
	{"VELOCITYZ", Dirichlet::BoundaryVariable::Velocity_Z},
	{"TEMP", Dirichlet::BoundaryVariable::Temperature},
	{"BODYFORCE", Dirichlet::BoundaryVariable::BodyForce},
	{"FIXED", Dirichlet::BoundaryVariable::Fixed},
	{"FREE", Dirichlet::BoundaryVariable::Free}
};


Dirichlet::BoundaryVariable boundaryVariableLookup(const std::string &variable)
{
	auto it = boundaryVariableMap.find(variable);
	if (it != boundaryVariableMap.end())
	{
		spdlog::debug("Dirichlet boundaryVariableLookup Varialble from lookup found = {}", it->first);
		return it->second;
	}
	spdlog::critical("Dirichlet boundaryVariableLookup Varialble not found in lookup = {}", it->first);
	return Dirichlet::BoundaryVariable::Unknown;
}


void Dirichlet::Boundary::setName(const std::string& value)
{
	name = value;
}


std::string Dirichlet::Boundary::getName() const
{
	return name;
}


void Dirichlet::Boundary::setMeshFileName(const std::string& value)
{
	meshField = value;
}


std::string Dirichlet::Boundary::getMeshFileName() const
{
	return meshFile;
}


void Dirichlet::Boundary::setMeshField(const std::string& value)
{
	meshField = value;
}


std::string Dirichlet::Boundary::getMeshField() const
{
	return meshField;
}


int Dirichlet::Boundary::getElementTagId() const
{
	return elemTagId;
}