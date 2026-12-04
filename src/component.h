#pragma once

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "multi_site_chemisorption.h"
#include "multi_site_isotherm.h"
#include "utils.h"

/**
 * \brief Represents a chemical component in the simulation.
 *
 * The Component struct encapsulates the properties and behaviors of a chemical component within the system.
 * It includes identifiers, names, isotherm data, and parameters related to mass transfer and diffusion.
 */
struct Component
{
  /**
   * \brief Constructs a Component with an id and name.
   *
   * Initializes a Component using the provided identifier and name.
   */
  Component(size_t id, std::string name);

  /**
   * \brief Constructs a Component with a vector of single-site isotherms.
   *
   * Initializes the component and constructs its MultiSiteIsotherm from the supplied isotherm sites.
   */
  Component(size_t id, std::string name, std::vector<Isotherm> isotherms, double initialGasMoleFraction,
            double massTransferCoefficient, double axialDispersionCoefficient, bool isCarrierGas = false,
            double molecularWeight = 1.0, double heatOfAdsorption = 0.0);

  /**
   * \brief Constructs a Component with an already-constructed multi-site isotherm.
   *
   * This overload is convenient from Python after constructing a MultiSiteIsotherm directly.
   */
  Component(size_t id, std::string name, MultiSiteIsotherm isotherm, double initialGasMoleFraction,
            double massTransferCoefficient, double axialDispersionCoefficient, bool isCarrierGas = false,
            double molecularWeight = 1.0, double heatOfAdsorption = 0.0);

  size_t id{0};                                              ///< Identifier of the component.
  std::string name{};                                        ///< Name of the component.
  std::string filename{};                                    ///< Filename associated with the component data.
  MultiSiteIsotherm isotherm;                                ///< Isotherm information for the component.
  double initialGasMoleFraction{0.0};                        ///< Gas-phase mole fraction [-].
  double inletLiquidConcentration{0.0};                      ///< Liquid feed concentration in mol/m^3.
  double initialLiquidConcentration{0.0};                    ///< Initial column liquid concentration in mol/m^3.
  double massTransferCoefficient{0.0};                       ///< Mass transfer coefficient in 1/s.
  /// Coefficient of the fluid film in front of the particle in m/s (ParticleTransport); 0: no film.
  double filmMassTransferCoefficient{0.0};
  double axialDispersionCoefficient{0.0};                    ///< Axial dispersion coefficient in m^2/s.
  double heatOfAdsorption{0.0};  ///< Physisorption heat released in the energy balance, in J/mol.
  MultiSiteChemisorption chemisorption;                      ///< Chemisorption kinetic sites.
  bool isCarrierGas{false};                                  ///< Flag indicating if this is the carrier gas.
  /// Flag indicating the water component, which sets the relative humidity of the humidity-dependent isotherms.
  bool isWater{false};
  double molecularWeight{1.0};                               ///< Molecular weight in kg/mol.
  /// Molar heat capacity of the gas at constant pressure in J/(mol K); 0: the heatCapacityGas of the column, per kg.
  double gasHeatCapacity{0.0};

  /**
   * \brief Prints the component information to the console.
   */
  void print() const;

  /**
   * \brief Returns a string representation of the Component.
   */
  std::string repr() const;
};
