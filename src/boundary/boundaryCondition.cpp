#include "boundaryCondition.hpp"

BoundaryCondition::BoundaryCondition()
{
	// Default constructor
}

BoundaryCondition::~BoundaryCondition()
{
	// Default destructor
}


void BoundaryCondition::setInputsFileName(const std::string& fileName)
{
	_inputFileName = fileName; 
}

std::string BoundaryCondition::getInputsFileName() const
{
	return _inputFileName;
}

std::string BoundaryCondition::getInputsDirectoryPath() const
{
	return _directoryBoundaryJson;
}