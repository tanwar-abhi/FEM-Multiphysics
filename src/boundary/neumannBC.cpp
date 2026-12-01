
#include "neumanBC.hpp"

NeumannBC::NeumannBC()
{
	// Default constructor
}

NeumannBC::~NeumannBC()
{
	// Default destructor
}


const std::map<std::string, NeumannBoundaryVariable> neumanBoundaryVariableMap = {
	{"DISPX", NeumannBoundaryVariable::Displacement_X},
	{"DISPY", NeumannBoundaryVariable::Displacement_Y},
	{"DISPZ", NeumannBoundaryVariable::Displacement_Z},
	{"TRACTION", NeumannBoundaryVariable::Traction},
	{"VELOCITYX"}
}