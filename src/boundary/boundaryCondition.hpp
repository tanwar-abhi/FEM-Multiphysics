
#pragma once

#include <jsoncpp/json/json.h>
#include <jsoncpp/json/value.h>

#include "dirichletBC.hpp"
#include "neumannBC.hpp"

class BoundaryCondition
{
	private:
	std::string _inputFileName = "boundaryConfig.json";
	std::string _directoryBoundaryJson;

	void readDirichletInputs();
	void readNeumannInputs();
	void readInitialInputs();


	public:
	BoundaryCondition();
	BoundaryCondition(const std::string& inputsJsonDirectory) : _directoryBoundaryJson{inputsJsonDirectory} {};
	~BoundaryCondition();

	Dirichlet::Boundary dirichletBoundary;
	Neumann::Boundary neumanBoundary;

	void setInputsFileName(const std::string& fileName);
	std::string getInputsFileName() const;

	std::string getInputsDirectoryPath() const;


};