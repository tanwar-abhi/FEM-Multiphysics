
#pragma once

#include <jsoncpp/json/json.h>
#include <jsoncpp/json/value.h>

#include "dirichletBC.hpp"

class BoundaryCondition
{
	private:
	std::string _inputFileName = "boundaryConfig.json";
	std::string _directoryBoundaryJson;


	public:
	BoundaryCondition();
	BoundaryCondition(const std::string& inputsJsonDirectory) : _directoryBoundaryJson{inputsJsonDirectory} {};
	~BoundaryCondition();

	void setInputsFileName(const std::string& fileName);
	std::string getInputsFileName() const;

	std::string getInputsDirectoryPath() const;


};