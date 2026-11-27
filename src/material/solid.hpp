#pragma once

#include "solverInputs.hpp"

#include <spdlog/spdlog.h>
#include <Eigen/Core>

enum class SolidMaterialType
{
    LinearElastic,
    Hyperelastic,
    NonLinear,
    ElastoPlastic,
    ViscoPlastic,
    ViscoElastic,
    Unknown
};


// Data structure to hold material properties of domain for Linear Elastic problems.
class Solid
{
    public:
    // Default Constructor and Destructors
    Solid();
    ~Solid();

    // Solid(const float& E, const float& NU, const double& density, const double& angularVelocity=0);

    Eigen::MatrixXd HookesLawTensor(const EquationType& eqnType);

    SolidMaterialType getMaterialType();

    // static void readSolidMaterialInputs(const std::string& inputsDirectoryFile, std::vector<Solid>& solidVector);

    static void readSolidMaterialInputs(const Json::Value& materialJson, std::vector<Solid> &materialVector);

    // Thickness of the domain (only for 2D problems)
    double thickness = 1;

    // Young's modulus [E] in (Mpa)
    double youngsModulus = 0;

    // Poisson's Ratio [Nu]
    double poissonRatio = 0;

    // Angular velocity {only for Axisymmetric case}
    double omega = 0.0;

    // Material density [RHO] {only for Axisymmetric case} 
    double materialDensity = 0;
    
    private:

    // Type of the material
    SolidMaterialType _materialType = SolidMaterialType::Unknown;

    void lookUpMaterialType(const std::string& materialString);

};
