#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "breakthrough.h"
#include "column.h"
#include "component.h"
#include "compute.h"
#include "cvode.h"
#include "fitting.h"
#include "inputreader.h"
#include "isotherm.h"
#include "mixture_prediction.h"
#include "multi_site_isotherm.h"
#include "optimization.h"
#include "temperature_law.h"
#include "reaction.h"
#include "rk3.h"
#include "ros34pw2.h"
#include "sorption.h"
#include "swing_adsorption.h"
#include "transport.h"

namespace nb = nanobind;

#define EXPAND_MODULE(name) NB_MODULE(name, m)

namespace
{
template <typename T>
std::vector<T> spanToVector(std::span<T> values)
{
  return std::vector<T>(values.begin(), values.end());
}

template <typename T>
std::vector<T> spanToVector(std::span<const T> values)
{
  return std::vector<T>(values.begin(), values.end());
}

// Ctrl-C in Python raises KeyboardInterrupt at the next output of a run.
void checkSignals()
{
  if (PyErr_CheckSignals() != 0) throw nb::python_error();
}

// One row per node and snapshot with the columns of the output files (R-PY-2): those of column.data, then for each
// component those of its component file after tau, t, and z. ruptura.breakthrough_columns names them.
nb::ndarray<nb::numpy, double, nb::ndim<3>> computeBreakthrough(Breakthrough& self)
{
  Column& column = self.column;
  const size_t numberOfRows = self.numberOfGridPoints + 1;
  constexpr size_t sharedColumns = 3;  // tau, t, and z, which column.data already holds
  std::vector<double> componentRow;
  auto appendSnapshot = [&](std::vector<double>& buffer)
  {
    for (size_t grid = 0; grid < numberOfRows; ++grid)
    {
      column.appendColumnOutput(buffer, grid, self.time);
      for (size_t comp = 0; comp < self.numberOfComponents; ++comp)
      {
        componentRow.clear();
        column.appendComponentOutput(componentRow, comp, grid, self.time);
        buffer.insert(buffer.end(), componentRow.begin() + sharedColumns, componentRow.end());
      }
    }
  };

  // The buffer is owned here until the array takes it, so that an exception (a failed integration, Ctrl-C) frees it.
  auto buffer = std::make_unique<std::vector<double>>();
  appendSnapshot(*buffer);
  const size_t columnSize = buffer->size() / numberOfRows;
  if (!self.autoSimulationTime)
  {
    const size_t numberOfSnapshots = static_cast<size_t>(std::ceil(self.simulationTime / self.writeInterval)) + 1;
    buffer->reserve(numberOfSnapshots * numberOfRows * columnSize);
  }

  // One snapshot at the start and one at every output time, as Breakthrough::run writes them.
  bool finished = false;
  while (true)
  {
    const double averageNumberOfMixturePredictionSteps =
        column.iastPerformance.second > 0
            ? static_cast<double>(column.iastPerformance.first) / static_cast<double>(column.iastPerformance.second)
            : 0.0;
    std::cout << "Output " + std::to_string(self.numberOfOutputs) + ", time: " + std::to_string(self.time) + " [s]"
              << std::endl;
    std::cout << "    Average number of mixture-prediction steps: " +
                     std::to_string(averageNumberOfMixturePredictionSteps)
              << std::endl;

    if (finished) break;
    checkSignals();
    finished = self.advanceToNextOutput();
    appendSnapshot(*buffer);
  }

  const size_t numberOfSnapshots = buffer->size() / (numberOfRows * columnSize);
  double* data = buffer->data();
  nb::capsule owner(buffer.release(), [](void* pointer) noexcept { delete static_cast<std::vector<double>*>(pointer); });
  return nb::ndarray<nb::numpy, double, nb::ndim<3>>(data, {numberOfSnapshots, numberOfRows, columnSize}, owner);
}

void bindBreakthrough(nb::module_& module)
{
  using Simulation = Breakthrough;
  nb::class_<Simulation>(module, "Breakthrough")
      .def(nb::init<const InputReader&>(), nb::arg("input_reader"))
      .def_ro("display_name", &Simulation::displayName)
      .def_rw("carrier_gas_component", &Simulation::carrierGasComponent)
      .def_rw("number_of_components", &Simulation::numberOfComponents)
      .def_rw("number_of_grid_points", &Simulation::numberOfGridPoints)
      .def_rw("write_interval", &Simulation::writeInterval)
      .def_rw("simulation_time", &Simulation::simulationTime)
      .def_rw("auto_simulation_time", &Simulation::autoSimulationTime)
      .def_rw("time", &Simulation::time)
      .def_rw("number_of_outputs", &Simulation::numberOfOutputs)
      .def_rw("max_isotherm_terms", &Simulation::maxIsothermTerms)
      .def_rw("column", &Simulation::column)
      .def_rw("rk3", &Simulation::rk3)
      .def_prop_ro(
          "ros34pw2", [](Simulation& self) -> ROS34PW2& { return self.ros34pw2; }, nb::rv_policy::reference_internal)
      .def_prop_ro(
          "cvode", [](Simulation& self) -> CVODE& { return self.cvode; }, nb::rv_policy::reference_internal)
      .def_rw("integration_scheme", &Simulation::integrationScheme)
      .def("print", &Simulation::print)
      .def("__repr__", &Simulation::repr)
      .def("run", [](Simulation& self) { self.afterOutput = &checkSignals; self.run(); })
      .def("compute", &computeBreakthrough)
      .def(
          "advance_to", [](Simulation& self, double endTime) { self.advanceTo(endTime, self.timings); },
          nb::arg("end_time"))
      .def("advance_to_next_output", &Simulation::advanceToNextOutput)
      .def(
          "set_components_parameters",
          [](Simulation& self, std::vector<double> molfracs, std::vector<double> params)
          {
            if (self.column.numberOfAdsorbents != 1)
            {
              throw std::invalid_argument("set_components_parameters supports a single adsorbent");
            }
            size_t index = 0;
            for (size_t i = 0; i < self.numberOfComponents; ++i)
            {
              self.column.components[i].initialGasMoleFraction = molfracs[i];
              const size_t numberOfParameters = self.column.components[i].isotherm.numberOfParameters;
              std::vector<double> slicedVec(params.begin() + static_cast<std::ptrdiff_t>(index),
                                            params.begin() + static_cast<std::ptrdiff_t>(index + numberOfParameters));
              index += numberOfParameters;
              self.column.components[i].isotherm.setParameters(slicedVec);
            }

            MixturePrediction& mixture = self.column.physisorptionMixtures.front();
            index = 0;
            for (size_t i = 0; i < mixture.numberOfComponents; ++i)
            {
              mixture.components[i].initialGasMoleFraction = molfracs[i];
              const size_t numberOfParameters = mixture.components[i].isotherm.numberOfParameters;
              std::vector<double> slicedVec(params.begin() + static_cast<std::ptrdiff_t>(index),
                                            params.begin() + static_cast<std::ptrdiff_t>(index + numberOfParameters));
              index += numberOfParameters;
              mixture.components[i].isotherm.setParameters(slicedVec);
            }
            mixture.sortedComponents = mixture.components;
            mixture.segregatedSortedComponents = std::vector<std::vector<Component>>(
                mixture.maxIsothermTerms, std::vector<Component>(mixture.components));
            mixture.sortComponents();
          },
          nb::arg("molfracs"), nb::arg("params"))
      .def("get_components_parameters",
           [](const Simulation& self)
           {
             std::vector<double> params;
             for (size_t i = 0; i < self.numberOfComponents; ++i)
             {
               std::vector<double> componentParameters = self.column.components[i].isotherm.getParameters();
               params.insert(params.end(), componentParameters.begin(), componentParameters.end());
             }
             return params;
           });
}

void bindSwingAdsorption(nb::module_& module)
{
  using Simulation = SwingAdsorption;
  nb::class_<Simulation>(module, "SwingAdsorption")
      .def(nb::init<const InputReader&>(), nb::arg("input_reader"))
      .def_prop_ro(
          "breakthrough", [](Simulation& self) -> Breakthrough& { return self.breakthrough; },
          nb::rv_policy::reference_internal)
      .def_rw("sub_stages", &Simulation::subStages)
      .def_ro("phase_records", &Simulation::phaseRecords)
      .def_ro("phases_per_cycle", &Simulation::phasesPerCycle)
      .def_ro("column_names", &Simulation::columnNames)
      .def_ro("buffer_amounts", &Simulation::bufferAmounts)
      .def_rw("steady_state_tolerance", &Simulation::steadyStateTolerance)
      .def_rw("steady_state_cycles", &Simulation::steadyStateCycles)
      .def_ro("steady_state_reached", &Simulation::steadyStateReached)
      .def_rw("output_directory", &Simulation::outputDirectory)
      .def("performance", &Simulation::performance,
           "Purity, recovery, productivity [mol/(kg s)], heat, and work [J/mol] of the last cycle (Performance).")
      .def("run", [](Simulation& self) { self.breakthrough.afterOutput = &checkSignals; self.run(); })
      .def("print", &Simulation::print)
      .def("__repr__", &Simulation::repr);
}

nb::list asList(const std::vector<bool>& values)
{
  nb::list list;
  for (const bool value : values) list.append(value);
  return list;
}

void bindOptimization(nb::module_& module)
{
  nb::class_<Optimization::Experiment>(module, "OptimizationExperiment")
      .def_ro("round", &Optimization::Experiment::round)
      .def_ro("status", &Optimization::Experiment::status)
      .def_ro("setup", &Optimization::Experiment::setup)
      .def_ro("performance", &Optimization::Experiment::performance);
  nb::class_<Optimization>(module, "Optimization")
      .def(nb::init<const std::string&>(), nb::arg("file_name"))
      .def_ro("experiments", &Optimization::experiments)
      .def_prop_ro("variables",
                   [](const Optimization& self)
                   {
                     std::vector<std::string> names;
                     for (const InputReader::OptimizationVariable& variable : self.variables)
                     {
                       names.push_back(variable.name);
                     }
                     return names;
                   })
      .def("front", [](const Optimization& self) { return asList(self.front()); })
      .def("run", [](Optimization& self) { self.afterRound = &checkSignals; self.run(); });
  module.def("propose_batch", &BayesianOptimization::proposeBatch, nb::arg("inputs"), nb::arg("objectives"),
             nb::arg("constraints"), nb::arg("targets"), nb::arg("batch_size"), nb::arg("seed"),
             nb::arg("pending") = std::vector<std::vector<double>>{});
  module.def("pareto_front", [](const std::vector<std::array<double, 2>>& objectives)
             { return asList(BayesianOptimization::paretoFront(objectives)); }, nb::arg("objectives"));
  module.def("hypervolume", &BayesianOptimization::hypervolume, nb::arg("objectives"), nb::arg("reference"));
}
}  // namespace

EXPAND_MODULE(MODULE_NAME)
{
  nb::class_<TemperatureLaw> temperatureLaw(m, "TemperatureLaw");
  nb::enum_<TemperatureLaw::Type>(temperatureLaw, "Type", nb::is_arithmetic())
      .value("CONSTANT", TemperatureLaw::Type::Constant)
      .value("VANT_HOFF", TemperatureLaw::Type::VantHoff)
      .value("ARRHENIUS", TemperatureLaw::Type::Arrhenius)
      .value("EXPONENTIAL", TemperatureLaw::Type::Exponential)
      .value("LINEAR", TemperatureLaw::Type::Linear)
      .value("INVERSE", TemperatureLaw::Type::Inverse)
      .value("ARCTAN", TemperatureLaw::Type::Arctan);
  temperatureLaw.def(nb::init<>())
      .def(nb::init<double>(), nb::arg("value"))
      .def(nb::init<TemperatureLaw::Type, double, double, std::optional<double>, double>(), nb::arg("type"),
           nb::arg("value"), nb::arg("coefficient"), nb::arg("reference_temperature") = nb::none(),
           nb::arg("second_coefficient") = 0.0)
      .def_rw("type", &TemperatureLaw::type)
      .def_rw("value", &TemperatureLaw::value)
      .def_rw("coefficient", &TemperatureLaw::coefficient)
      .def_rw("second_coefficient", &TemperatureLaw::secondCoefficient)
      .def_rw("reference_temperature", &TemperatureLaw::referenceTemperature)
      .def_rw("energy_inherited", &TemperatureLaw::energyInherited)
      .def("is_constant", &TemperatureLaw::isConstant)
      .def("__call__", &TemperatureLaw::operator(), nb::arg("temperature"))
      .def("__repr__", &TemperatureLaw::repr);
  // A plain number is a constant law, as in the input files.
  nb::implicitly_convertible<double, TemperatureLaw>();

  nb::class_<Reaction> reaction(m, "Reaction");
  nb::enum_<Reaction::Phase>(reaction, "Phase", nb::is_arithmetic())
      .value("PHYSISORBED", Reaction::Phase::Physisorbed)
      .value("CHEMISORBED", Reaction::Phase::Chemisorbed)
      .value("PORE_CONCENTRATION", Reaction::Phase::PoreConcentration)
      .value("BULK_CONCENTRATION", Reaction::Phase::BulkConcentration);
  nb::enum_<Reaction::Style>(reaction, "Style", nb::is_arithmetic())
      .value("GENERAL_POWER_LAW", Reaction::Style::GeneralPowerLaw)
      .value("LANGMUIR_HINSHELWOOD", Reaction::Style::LangmuirHinshelwood)
      .value("LANGMUIR_HINSHELWOOD_HOUGEN_WATSON", Reaction::Style::LangmuirHinshelwoodHougenWatson);
  reaction.def(nb::init<>())
      .def_rw("phase", &Reaction::phase)
      .def_rw("style", &Reaction::style)
      .def_rw("site", &Reaction::site)
      .def_rw("reactants", &Reaction::reactants)
      .def_rw("products", &Reaction::products)
      .def_rw("reactant_stoichiometry", &Reaction::reactantStoichiometry)
      .def_rw("product_stoichiometry", &Reaction::productStoichiometry)
      .def_rw("forward_orders", &Reaction::forwardOrders)
      .def_rw("backward_orders", &Reaction::backwardOrders)
      .def_rw("forward_rate_coefficient", &Reaction::forwardRateCoefficient)
      .def_rw("equilibrium_constant", &Reaction::equilibriumConstant)
      .def_rw("heat_of_reaction", &Reaction::heatOfReaction)
      .def_rw("adsorption_constants", &Reaction::adsorptionConstants)
      .def_rw("rate_limit_time", &Reaction::rateLimitTime)
      .def("equilibrium_constant_at", &Reaction::equilibriumConstantAt, nb::arg("temperature"))
      .def("forward_rate_constant", &Reaction::forwardRateConstant, nb::arg("temperature"))
      .def("__repr__", &Reaction::repr);

  nb::class_<InputReader> inputReader(m, "InputReader");

  nb::enum_<InputReader::SimulationType>(inputReader, "SimulationType", nb::is_arithmetic())
      .value("BREAKTHROUGH", InputReader::SimulationType::Breakthrough)
      .value("MIXTURE_PREDICTION", InputReader::SimulationType::MixturePrediction)
      .value("FITTING", InputReader::SimulationType::Fitting)
      .value("SWING_ADSORPTION", InputReader::SimulationType::SwingAdsorption);

  nb::class_<InputReader::SwingAdsorptionPhase>(m, "InputSwingAdsorptionPhase")
      .def(nb::init<>())
      .def_rw("name", &InputReader::SwingAdsorptionPhase::name)
      .def_rw("temperature", &InputReader::SwingAdsorptionPhase::temperature)
      .def_rw("inlet_pressure", &InputReader::SwingAdsorptionPhase::inletPressure)
      .def_rw("duration", &InputReader::SwingAdsorptionPhase::duration)
      .def_rw("flow_direction", &InputReader::SwingAdsorptionPhase::flowDirection)
      .def_rw("product_end_gas_phase_mol_fractions",
              &InputReader::SwingAdsorptionPhase::productEndGasPhaseMolFractions)
      .def_rw("closed_end", &InputReader::SwingAdsorptionPhase::closedEnd)
      .def_rw("pressure_ramp_shape", &InputReader::SwingAdsorptionPhase::pressureRampShape)
      .def_rw("pressure_ramp_time_constant", &InputReader::SwingAdsorptionPhase::pressureRampTimeConstant)
      .def_rw("feed_from_phase", &InputReader::SwingAdsorptionPhase::feedFromPhase)
      .def_rw("product_end_from_phase", &InputReader::SwingAdsorptionPhase::productEndFromPhase)
      .def_rw("minimum_duration", &InputReader::SwingAdsorptionPhase::minimumDuration)
      .def_rw("error_on_timeout", &InputReader::SwingAdsorptionPhase::errorOnTimeout);

  inputReader.def(nb::init<const std::string>(), nb::arg("file_name"))
      .def_rw("components", &InputReader::components)
      .def_rw("reactions", &InputReader::reactions)
      .def_rw("adsorbent_components", &InputReader::adsorbentComponents)
      .def_rw("number_of_carrier_gases", &InputReader::numberOfCarrierGases)
      .def_rw("carrier_gas_component", &InputReader::carrierGasComponent)
      .def_rw("max_isotherm_terms", &InputReader::maxIsothermTerms)
      .def_rw("simulation_type", &InputReader::simulationType)
      .def_rw("mixture_prediction_method", &InputReader::mixturePredictionMethod)
      .def_rw("iast_method", &InputReader::IASTMethod)
      .def_rw("breakthrough_integrator", &InputReader::breakthroughIntegrator)
      .def_rw("boundary_condition", &InputReader::boundaryCondition)
      .def_rw("flow_direction", &InputReader::flowDirection)
      .def_rw("fluid_phase", &InputReader::fluidPhase)
      .def_rw("liquid_density", &InputReader::liquidDensity)
      .def_rw("ph_mode", &InputReader::pHMode)
      .def_rw("ph_value", &InputReader::pHValue)
      .def_rw("pkw", &InputReader::pKw)
      .def_rw("ph_component", &InputReader::pHComponent)
      .def_rw("relative_humidity", &InputReader::relativeHumidity)
      .def_rw("water_saturation_pressure", &InputReader::waterSaturationPressure)
      .def_rw("display_name", &InputReader::displayName)
      .def_rw("temperature", &InputReader::temperature)
      .def_rw("column_void_fraction", &InputReader::columnVoidFraction)
      .def_rw("dynamic_viscosity", &InputReader::dynamicViscosity)
      .def_rw("particle_diameter", &InputReader::particleDiameter)
      .def_rw("particle_density", &InputReader::particleDensity)
      .def_rw("inlet_pressure", &InputReader::inletPressure)
      .def_rw("outlet_pressure", &InputReader::outletPressure)
      .def_rw("pressure_gradient", &InputReader::pressureGradient)
      .def_rw("column_entrance_velocity", &InputReader::columnEntranceVelocity)
      .def_rw("column_length", &InputReader::columnLength)
      .def_rw("column_distances", &InputReader::columnDistances)
      .def_rw("adsorbent_lengths", &InputReader::adsorbentLengths)
      .def_rw("adsorbent_interface_lengths", &InputReader::adsorbentInterfaceLengths)
      .def_rw("adsorbent_interface_grid_points", &InputReader::adsorbentInterfaceGridPoints)
      .def_rw("adsorbent_mix_fractions", &InputReader::adsorbentMixFractions)
      .def_rw("adsorbent_grid_points", &InputReader::adsorbentGridPoints)
      .def_rw("adsorbent_void_fractions", &InputReader::adsorbentVoidFractions)
      .def_rw("adsorbent_particle_densities", &InputReader::adsorbentParticleDensities)
      .def_rw("adsorbent_particle_diameters", &InputReader::adsorbentParticleDiameters)
      .def_rw("influx_temperature", &InputReader::influxTemperature)
      .def_rw("internal_diameter", &InputReader::internalDiameter)
      .def_rw("outer_diameter", &InputReader::outerDiameter)
      .def_rw("wall_density", &InputReader::wallDensity)
      .def_rw("gas_thermal_conductivity", &InputReader::gasThermalConductivity)
      .def_rw("wall_thermal_conductivity", &InputReader::wallThermalConductivity)
      .def_rw("heat_transfer_gas_solid", &InputReader::heatTransferGasSolid)
      .def_rw("heat_transfer_gas_wall", &InputReader::heatTransferGasWall)
      .def_rw("heat_transfer_wall_external", &InputReader::heatTransferWallExternal)
      .def_rw("heat_capacity_gas", &InputReader::heatCapacityGas)
      .def_rw("liquid_thermal_conductivity", &InputReader::liquidThermalConductivity)
      .def_rw("heat_transfer_liquid_solid", &InputReader::heatTransferLiquidSolid)
      .def_rw("heat_transfer_liquid_wall", &InputReader::heatTransferLiquidWall)
      .def_rw("heat_capacity_liquid", &InputReader::heatCapacityLiquid)
      .def_rw("heat_capacity_solid", &InputReader::heatCapacitySolid)
      .def_rw("heat_capacity_wall", &InputReader::heatCapacityWall)
      .def_rw("energy_balance", &InputReader::energyBalance)
      .def_rw("simulation_time", &InputReader::simulationTime)
      .def_rw("auto_simulation_time", &InputReader::autoSimulationTime)
      .def_rw("write_interval", &InputReader::writeInterval)
      .def_rw("write_outlet_only", &InputReader::writeOutletOnly)
      .def_rw("number_of_init_time_steps", &InputReader::numberOfInitTimeSteps)
      .def_rw("time_step", &InputReader::timeStep)
      .def_rw("number_of_grid_points", &InputReader::numberOfGridPoints)
      .def_rw("pressure_start", &InputReader::pressureStart)
      .def_rw("pressure_end", &InputReader::pressureEnd)
      .def_rw("number_of_pressure_points", &InputReader::numberOfPressurePoints)
      .def_rw("pressure_scale", &InputReader::pressureScale)
      .def_rw("column_pressure", &InputReader::columnPressure)
      .def_rw("column_loading", &InputReader::columnLoading)
      .def_rw("column_error", &InputReader::columnError)
      .def_rw("fitting_weighting", &InputReader::fittingWeighting)
      .def_rw("swing_adsorption_phases", &InputReader::swingAdsorptionPhases)
      .def_rw("number_of_cycles", &InputReader::numberOfCycles)
      .def_rw("cyclic_steady_state_tolerance", &InputReader::cyclicSteadyStateTolerance)
      .def_rw("cyclic_steady_state_cycles", &InputReader::cyclicSteadyStateCycles)
      .def_rw("read_column_file", &InputReader::readColumnFile)
      .def_rw("reset_clock", &InputReader::resetClock);

  nb::class_<WaterSaturationPressure> waterSaturationPressure(m, "WaterSaturationPressure");
  nb::enum_<WaterSaturationPressure::Model>(waterSaturationPressure, "Model", nb::is_arithmetic())
      .value("ANTOINE", WaterSaturationPressure::Model::Antoine)
      .value("WAGNER", WaterSaturationPressure::Model::Wagner)
      .value("CONSTANT", WaterSaturationPressure::Model::Constant);
  waterSaturationPressure.def(nb::init<>())
      .def(
          "__init__",
          [](WaterSaturationPressure* self, WaterSaturationPressure::Model model, double constantPressure)
          { new (self) WaterSaturationPressure{model, constantPressure}; },
          nb::arg("model"), nb::arg("constant_pressure") = 0.0)
      .def_rw("model", &WaterSaturationPressure::model)
      .def_rw("constant_pressure", &WaterSaturationPressure::constantPressure)
      .def("__call__", &WaterSaturationPressure::operator(), nb::arg("temperature"));

  nb::class_<Isotherm> isotherm(m, "Isotherm");

  nb::enum_<Isotherm::Type>(isotherm, "Type", nb::is_arithmetic())
      .value("LANGMUIR", Isotherm::Type::Langmuir)
      .value("ANTI_LANGMUIR", Isotherm::Type::Anti_Langmuir)
      .value("BET", Isotherm::Type::BET)
      .value("HENRY", Isotherm::Type::Henry)
      .value("FREUNDLICH", Isotherm::Type::Freundlich)
      .value("SIPS", Isotherm::Type::Sips)
      .value("LANGMUIR_FREUNDLICH", Isotherm::Type::Langmuir_Freundlich)
      .value("REDLICH_PETERSON", Isotherm::Type::Redlich_Peterson)
      .value("TOTH", Isotherm::Type::Toth)
      .value("UNILAN", Isotherm::Type::Unilan)
      .value("OBRIEN_MYERS", Isotherm::Type::OBrien_Myers)
      .value("QUADRATIC", Isotherm::Type::Quadratic)
      .value("TEMKIN", Isotherm::Type::Temkin)
      .value("BINGEL_WALTON", Isotherm::Type::BingelWalton)
      .value("LANGMUIR_PH", Isotherm::Type::Langmuir_pH)
      .value("GAB", Isotherm::Type::GAB)
      .value("LANGMUIR_HUMIDITY", Isotherm::Type::Langmuir_humidity)
      .value("LANGMUIR_MOISTURE_SWING", Isotherm::Type::Langmuir_moisture_swing)
      .value("GAB_LANGMUIR", Isotherm::Type::GAB_Langmuir)
      .value("GAB_SIPS", Isotherm::Type::GAB_Sips)
      .value("GAB_TOTH", Isotherm::Type::GAB_Toth)
      .value("GAB_MODIFIED_TOTH", Isotherm::Type::GAB_modified_Toth)
      .value("TOTH_EXPONENTIAL_HUMIDITY", Isotherm::Type::Toth_exponential_humidity);

  isotherm
      .def(nb::init<Isotherm::Type, std::vector<double>, std::vector<std::pair<size_t, TemperatureLaw>>>(),
           nb::arg("type"), nb::arg("parameters"), nb::arg("temperature_laws") = std::vector<std::pair<size_t, TemperatureLaw>>{})
      .def_rw("type", &Isotherm::type)
      .def_rw("parameters", &Isotherm::parameters)
      .def_rw("number_of_parameters", &Isotherm::numberOfParameters)
      .def_rw("temperature_laws", &Isotherm::temperatureLaws)
      .def_ro("temperature", &Isotherm::temperature)
      .def_rw("water_saturation_pressure", &Isotherm::waterSaturationPressure)
      .def("set_temperature", &Isotherm::setTemperature, nb::arg("temperature"))
      .def("depends_on_temperature", &Isotherm::dependsOnTemperature)
      .def("print", &Isotherm::print)
      .def("__repr__", &Isotherm::repr)
      .def("value", &Isotherm::value, nb::arg("pressure"), nb::arg("ph") = 7.0, nb::arg("relative_humidity") = 0.0,
           nb::arg("water_loading") = 0.0)
      .def("slope", &Isotherm::slope, nb::arg("pressure"), nb::arg("ph") = 7.0, nb::arg("relative_humidity") = 0.0,
           nb::arg("water_loading") = 0.0)
      .def("psi_for_pressure", &Isotherm::psiForPressure, nb::arg("pressure"))
      .def(
          "inverse_pressure_for_psi",
          [](const Isotherm& self, double reducedGrandPotential, double cachedPressure)
          {
            double cachedPressureValue = cachedPressure;
            double inversePressure = self.inversePressureForPsi(reducedGrandPotential, cachedPressureValue);
            return nb::make_tuple(inversePressure, cachedPressureValue);
          },
          nb::arg("reduced_grand_potential"), nb::arg("cached_pressure") = 0.0)
      .def("randomize", &Isotherm::randomize, nb::arg("maximum_loading"))
      .def("is_unphysical", &Isotherm::isUnphysical);

  nb::class_<MultiSiteIsotherm>(m, "MultiSiteIsotherm")
      .def(nb::init<>())
      .def(nb::init<std::vector<Isotherm>>(), nb::arg("sites"))
      .def_rw("sites", &MultiSiteIsotherm::sites)
      .def_prop_ro("number_of_sites", [](const MultiSiteIsotherm& self) { return self.sites.size(); })
      .def_rw("number_of_parameters", &MultiSiteIsotherm::numberOfParameters)
      .def("add", &MultiSiteIsotherm::add, nb::arg("site"))
      .def("print", &MultiSiteIsotherm::print)
      .def("__repr__", &MultiSiteIsotherm::repr)
      .def("set_temperature", &MultiSiteIsotherm::setTemperature, nb::arg("temperature"))
      .def("depends_on_temperature", &MultiSiteIsotherm::dependsOnTemperature)
      .def(
          "value", [](const MultiSiteIsotherm& self, double pressure, double pH, double relativeHumidity,
                      double waterLoading) { return self.value(pressure, pH, relativeHumidity, waterLoading); },
          nb::arg("pressure"), nb::arg("ph") = 7.0, nb::arg("relative_humidity") = 0.0, nb::arg("water_loading") = 0.0)
      .def(
          "value_site",
          [](const MultiSiteIsotherm& self, std::size_t site, double pressure, double pH)
          { return self.value(site, pressure, pH); }, nb::arg("site"), nb::arg("pressure"), nb::arg("ph") = 7.0)
      .def(
          "psi_for_pressure", [](const MultiSiteIsotherm& self, double pressure) { return self.psiForPressure(pressure); },
          nb::arg("pressure"))
      .def(
          "psi_for_pressure_site", [](const MultiSiteIsotherm& self, std::size_t site, double pressure)
          { return self.psiForPressure(site, pressure); }, nb::arg("site"), nb::arg("pressure"))
      .def(
          "inverse_pressure_for_psi",
          [](const MultiSiteIsotherm& self, double reducedGrandPotential, double cachedPressure)
          {
            double cachedPressureValue = cachedPressure;
            double inversePressure = self.inversePressureForPsi(reducedGrandPotential, cachedPressureValue);
            return nb::make_tuple(inversePressure, cachedPressureValue);
          },
          nb::arg("reduced_grand_potential"), nb::arg("cached_pressure") = 0.0)
      .def(
          "inverse_pressure_for_psi_site",
          [](const MultiSiteIsotherm& self, std::size_t site, double reducedGrandPotential, double cachedPressure)
          {
            double cachedPressureValue = cachedPressure;
            double inversePressure = self.inversePressureForPsi(site, reducedGrandPotential, cachedPressureValue);
            return nb::make_tuple(inversePressure, cachedPressureValue);
          },
          nb::arg("site"), nb::arg("reduced_grand_potential"), nb::arg("cached_pressure") = 0.0)
      .def("randomized", &MultiSiteIsotherm::randomized, nb::arg("maximum_loading"))
      .def("fitness", &MultiSiteIsotherm::fitness)
      .def("get_parameters", &MultiSiteIsotherm::getParameters)
      .def("set_parameters", &MultiSiteIsotherm::setParameters, nb::arg("parameters"));

  nb::class_<Chemisorption> chemisorption(m, "Chemisorption");
  nb::enum_<Chemisorption::Type>(chemisorption, "Type", nb::is_arithmetic())
      .value("None_", Chemisorption::Type::None)
      .value("FirstOrder", Chemisorption::Type::FirstOrder)
      .value("PseudoNth", Chemisorption::Type::PseudoNth)
      .value("Avrami", Chemisorption::Type::Avrami)
      .value("General", Chemisorption::Type::General)
      .value("Elovich", Chemisorption::Type::Elovich);
  chemisorption.def(nb::init<>())
      .def_rw("type", &Chemisorption::type)
      .def_rw("rate_coefficient", &Chemisorption::rateCoefficient)
      .def_rw("order", &Chemisorption::order)
      .def_rw("maximum_loading", &Chemisorption::maximumLoading)
      .def_rw("heat_of_chemisorption", &Chemisorption::heatOfChemisorption)
      .def_rw("adsorption_rate_coefficient", &Chemisorption::adsorptionRateCoefficient)
      .def_rw("desorption_rate_coefficient", &Chemisorption::desorptionRateCoefficient)
      .def_rw("pore_concentration_order", &Chemisorption::poreConcentrationOrder)
      .def_rw("capacity_order", &Chemisorption::capacityOrder)
      .def_rw("desorption_order", &Chemisorption::desorptionOrder)
      .def_rw("release_rate_coefficient", &Chemisorption::releaseRateCoefficient)
      .def_rw("release_order", &Chemisorption::releaseOrder)
      .def_rw("elovich_alpha", &Chemisorption::elovichAlpha)
      .def_rw("elovich_beta", &Chemisorption::elovichBeta)
      .def_rw("film_mass_transfer_coefficient", &Chemisorption::filmMassTransferCoefficient)
      .def_rw("pore_diffusivity", &Chemisorption::poreDiffusivity)
      .def_rw("use_pore_surface_transport", &Chemisorption::usePoreSurfaceTransport)
      .def_rw("isotherm", &Chemisorption::isotherm)
      .def("rate", &Chemisorption::rate, nb::arg("equilibrium_loading"), nb::arg("loading"),
           nb::arg("concentration") = 0.0, nb::arg("temperature") = 298.15)
      .def("uses_surface_pore_transport", &Chemisorption::usesSurfacePoreTransport)
      .def("__repr__", &Chemisorption::repr);

  nb::class_<MultiSiteChemisorption>(m, "MultiSiteChemisorption")
      .def(nb::init<>())
      .def(nb::init<std::vector<Chemisorption>>(), nb::arg("sites"))
      .def_rw("sites", &MultiSiteChemisorption::sites)
      .def_rw("number_of_sites", &MultiSiteChemisorption::numberOfSites)
      .def("add", &MultiSiteChemisorption::add, nb::arg("site"))
      .def("enabled", &MultiSiteChemisorption::enabled)
      .def("uses_surface_pore_transport", &MultiSiteChemisorption::usesSurfacePoreTransport)
      .def("maximum_loading", &MultiSiteChemisorption::maximumLoading)
      .def("__repr__", &MultiSiteChemisorption::repr);

  nb::class_<Component>(m, "Component")
      .def(nb::init<std::size_t, std::string>(), nb::arg("id"), nb::arg("name"))
      .def(nb::init<std::size_t, std::string, std::vector<Isotherm>, double, double, double, bool, double, double>(),
           nb::arg("id"), nb::arg("name"), nb::arg("isotherms"), nb::arg("yi0"), nb::arg("kl"), nb::arg("diffusion"),
           nb::arg("is_carrier_gas") = false, nb::arg("molecular_weight") = 1.0, nb::arg("heat_of_adsorption") = 0.0)
      .def(nb::init<std::size_t, std::string, MultiSiteIsotherm, double, double, double, bool, double, double>(),
           nb::arg("id"), nb::arg("name"), nb::arg("isotherm"), nb::arg("yi0"), nb::arg("kl"), nb::arg("diffusion"),
           nb::arg("is_carrier_gas") = false, nb::arg("molecular_weight") = 1.0, nb::arg("heat_of_adsorption") = 0.0)
      .def_rw("id", &Component::id)
      .def_rw("name", &Component::name)
      .def_rw("filename", &Component::filename)
      .def_rw("isotherm", &Component::isotherm)
      .def_rw("yi0", &Component::initialGasMoleFraction)
      .def_rw("inlet_liquid_concentration", &Component::inletLiquidConcentration)
      .def_rw("initial_liquid_concentration", &Component::initialLiquidConcentration)
      .def_rw("kl", &Component::massTransferCoefficient)
      .def_rw("diffusion", &Component::axialDispersionCoefficient)
      .def_rw("heat_of_adsorption", &Component::heatOfAdsorption)
      .def_rw("chemisorption", &Component::chemisorption)
      .def_rw("is_carrier_gas", &Component::isCarrierGas)
      .def_rw("is_water", &Component::isWater)
      .def_rw("molecular_weight", &Component::molecularWeight)
      .def_rw("gas_heat_capacity", &Component::gasHeatCapacity)
      .def("print", &Component::print)
      .def("__repr__", &Component::repr);

  nb::class_<MixturePrediction> mixturePrediction(m, "MixturePrediction");

  nb::enum_<MixturePrediction::PredictionMethod>(mixturePrediction, "PredictionMethod", nb::is_arithmetic())
      .value("IAST", MixturePrediction::PredictionMethod::IAST)
      .value("SIAST", MixturePrediction::PredictionMethod::SIAST)
      .value("EI", MixturePrediction::PredictionMethod::EI)
      .value("SEI", MixturePrediction::PredictionMethod::SEI)
      .value("SCI", MixturePrediction::PredictionMethod::SCI)
      .value("SPI", MixturePrediction::PredictionMethod::SPI)
      .value("MPD", MixturePrediction::PredictionMethod::MPD);

  nb::enum_<MixturePrediction::IASTMethod>(mixturePrediction, "IASTMethod", nb::is_arithmetic())
      .value("FAST_IAST", MixturePrediction::IASTMethod::FastIAST)
      .value("NESTED_LOOP_BISECTION", MixturePrediction::IASTMethod::NestedLoopBisection);

  nb::enum_<MixturePrediction::PressureScale>(mixturePrediction, "PressureScale", nb::is_arithmetic())
      .value("LOG", MixturePrediction::PressureScale::Log)
      .value("LINEAR", MixturePrediction::PressureScale::Linear);

  nb::enum_<MixturePrediction::DrivingForceInput>(mixturePrediction, "DrivingForceInput", nb::is_arithmetic())
      .value("MOLE_FRACTION", MixturePrediction::DrivingForceInput::MoleFraction)
      .value("CONCENTRATION", MixturePrediction::DrivingForceInput::Concentration);

  mixturePrediction.def(nb::init<const InputReader&>(), nb::arg("input_reader"))
      .def("print", &MixturePrediction::print)
      .def("__repr__", &MixturePrediction::repr)
      .def_rw("display_name", &MixturePrediction::displayName)
      .def_rw("components", &MixturePrediction::components)
      .def_rw("sorted_components", &MixturePrediction::sortedComponents)
      .def_rw("number_of_components", &MixturePrediction::numberOfComponents)
      .def_rw("number_of_sorted_components", &MixturePrediction::numberOfSortedComponents)
      .def_rw("number_of_carrier_gases", &MixturePrediction::numberOfCarrierGases)
      .def_rw("carrier_gas_component", &MixturePrediction::carrierGasComponent)
      .def_rw("prediction_method", &MixturePrediction::predictionMethod)
      .def_rw("iast_method", &MixturePrediction::iastMethod)
      .def_rw("max_isotherm_terms", &MixturePrediction::maxIsothermTerms)
      .def_rw("segregated_sorted_components", &MixturePrediction::segregatedSortedComponents)
      .def_rw("segregated_number_of_sorted_components", &MixturePrediction::segregatedNumberOfSortedComponents)
      .def_rw("equilibrium_site_loadings", &MixturePrediction::equilibriumSiteLoadings)
      .def_rw("water_component", &MixturePrediction::waterComponent)
      .def_rw("relative_humidity", &MixturePrediction::relativeHumidity)
      .def_rw("water_saturation_pressure", &MixturePrediction::waterSaturationPressure)
      .def_rw("firstExplicitIsothermAlpha", &MixturePrediction::firstExplicitIsothermAlpha)
      .def_rw("secondExplicitIsothermAlpha", &MixturePrediction::secondExplicitIsothermAlpha)
      .def_rw("explicitIsothermAlphaProduct", &MixturePrediction::explicitIsothermAlphaProduct)
      .def_rw("adsorbedMoleFractionsScratch", &MixturePrediction::adsorbedMoleFractionsScratch)
      .def_rw("hypotheticalPressure", &MixturePrediction::hypotheticalPressure)
      .def_rw("reducedGrandPotential", &MixturePrediction::reducedGrandPotential)
      .def_rw("g", &MixturePrediction::residualVector)
      .def_rw("correctionVector", &MixturePrediction::correctionVector)
      .def_rw("phi", &MixturePrediction::jacobianMatrix)
      .def_rw("temperature", &MixturePrediction::temperature)
      .def_rw("pressure_start", &MixturePrediction::pressureStart)
      .def_rw("pressure_end", &MixturePrediction::pressureEnd)
      .def_rw("number_of_pressure_points", &MixturePrediction::numberOfPressurePoints)
      .def_rw("pressure_scale", &MixturePrediction::pressureScale)
      .def("run", &MixturePrediction::run)
      .def("init_pressures", &MixturePrediction::initPressures)
      .def("sort_components", &MixturePrediction::sortComponents)
      .def(
          "make_chemisorption_prediction",
          [](const MixturePrediction& self)
          { return MixturePrediction::makeChemisorptionPrediction(self, self.components); })
      .def("compute",
           [](MixturePrediction& self) -> nb::ndarray<nb::numpy, double, nb::ndim<3>>
           {
             // Based on run(), but returns a NumPy array with shape:
             // [numberOfPressurePoints, numberOfComponents, 6].
             std::vector<double> idealGasMolFractions(self.numberOfComponents);
             std::vector<double> adsorbedMolFractions(self.numberOfComponents);
             std::vector<double> numberOfMolecules(self.numberOfComponents);
             std::vector<double> pureComponentLoadings(self.numberOfComponents);
             std::vector<double> cachedPressure(self.numberOfComponents * self.maxIsothermTerms);
             std::vector<double> cachedGrandPotential(self.maxIsothermTerms);

             for (size_t i = 0; i < self.numberOfComponents; ++i)
             {
               idealGasMolFractions[i] = self.components[i].initialGasMoleFraction;
             }

             std::vector<double> pressures = self.initPressures();

             auto* buffer = new std::vector<double>(self.numberOfPressurePoints * self.numberOfComponents * 6, 0.0);
             nb::capsule owner(buffer,
                               [](void* pointer) noexcept { delete static_cast<std::vector<double>*>(pointer); });

             double* data = buffer->data();
             for (size_t i = 0; i < self.numberOfPressurePoints; ++i)
             {
               // Check for an interrupt/error from the Python side.
               if (PyErr_CheckSignals() != 0)
               {
                 throw nb::python_error();
               }

               double gasTemperature = self.temperature;
               self.predictPureComponentLoadings(pressures[i], pureComponentLoadings, gasTemperature);
               self.predictMixture(idealGasMolFractions, pressures[i], adsorbedMolFractions, numberOfMolecules,
                                   cachedPressure, cachedGrandPotential, gasTemperature);

               for (size_t j = 0; j < self.numberOfComponents; j++)
               {
                 const bool hasHypotheticalPressure =
                     self.predictionMethod != MixturePrediction::PredictionMethod::MPD &&
                     adsorbedMolFractions[j] > 0.0;
                 const double pStar = hasHypotheticalPressure
                                          ? idealGasMolFractions[j] * pressures[i] / adsorbedMolFractions[j]
                                          : 0.0;
                 size_t index = (i * self.numberOfComponents + j) * 6;
                 data[index] = pressures[i];
                 data[index + 1] = pureComponentLoadings[j];
                 data[index + 2] = numberOfMolecules[j];
                 data[index + 3] = idealGasMolFractions[j];
                 data[index + 4] = adsorbedMolFractions[j];
                 data[index + 5] = hasHypotheticalPressure
                                       ? self.components[j].isotherm.psiForPressure(pStar)
                                       : 0.0;
               }
             }

             return nb::ndarray<nb::numpy, double, nb::ndim<3>>(
                 buffer->data(), {self.numberOfPressurePoints, self.numberOfComponents, static_cast<size_t>(6)}, owner);
           })
      .def(
          "compute_sorption",
          [](MixturePrediction& self) -> nb::ndarray<nb::numpy, double, nb::ndim<3>>
          {
            // Return physical, chemical, and summed equilibrium loadings without
            // changing the long-standing six-column compute() result.
            MixturePrediction chemical = MixturePrediction::makeChemisorptionPrediction(self, self.components);
            std::vector<double> pressures = self.initPressures();
            const size_t componentCount = self.numberOfComponents;

            std::vector<double> idealGasMolFractions(componentCount, 0.0);
            for (size_t comp = 0; comp < componentCount; ++comp)
            {
              idealGasMolFractions[comp] = self.components[comp].initialGasMoleFraction;
            }

            std::vector<double> physicalPure(componentCount, 0.0);
            std::vector<double> chemicalPure(componentCount, 0.0);
            std::vector<double> physicalAdsorbedFractions(componentCount, 0.0);
            std::vector<double> chemicalAdsorbedFractions(componentCount, 0.0);
            std::vector<double> physicalMixture(componentCount, 0.0);
            std::vector<double> chemicalMixture(componentCount, 0.0);
            std::vector<double> physicalCachedPressure(componentCount * self.maxIsothermTerms, 0.0);
            std::vector<double> physicalCachedGrandPotential(self.maxIsothermTerms, 0.0);
            std::vector<double> chemicalCachedPressure(componentCount * chemical.maxIsothermTerms, 0.0);
            std::vector<double> chemicalCachedGrandPotential(chemical.maxIsothermTerms, 0.0);

            auto* buffer = new std::vector<double>(self.numberOfPressurePoints * componentCount * 7, 0.0);
            nb::capsule owner(buffer,
                              [](void* pointer) noexcept { delete static_cast<std::vector<double>*>(pointer); });

            for (size_t pressureIndex = 0; pressureIndex < self.numberOfPressurePoints; ++pressureIndex)
            {
              checkSignals();

              double physicalTemperature = self.temperature;
              double chemicalTemperature = chemical.temperature;
              self.predictPureComponentLoadings(pressures[pressureIndex], physicalPure, physicalTemperature);
              chemical.predictPureComponentLoadings(pressures[pressureIndex], chemicalPure, chemicalTemperature);
              self.predictMixture(idealGasMolFractions, pressures[pressureIndex], physicalAdsorbedFractions,
                                  physicalMixture, physicalCachedPressure, physicalCachedGrandPotential,
                                  physicalTemperature);
              chemical.predictMixture(idealGasMolFractions, pressures[pressureIndex], chemicalAdsorbedFractions,
                                      chemicalMixture, chemicalCachedPressure, chemicalCachedGrandPotential,
                                      chemicalTemperature);

              for (size_t comp = 0; comp < componentCount; ++comp)
              {
                const size_t index = (pressureIndex * componentCount + comp) * 7;
                (*buffer)[index] = pressures[pressureIndex];
                (*buffer)[index + 1] = physicalPure[comp];
                (*buffer)[index + 2] = chemicalPure[comp];
                (*buffer)[index + 3] = physicalPure[comp] + chemicalPure[comp];
                (*buffer)[index + 4] = physicalMixture[comp];
                (*buffer)[index + 5] = chemicalMixture[comp];
                (*buffer)[index + 6] = physicalMixture[comp] + chemicalMixture[comp];
              }
            }

            return nb::ndarray<nb::numpy, double, nb::ndim<3>>(
                buffer->data(), {self.numberOfPressurePoints, componentCount, static_cast<size_t>(7)}, owner);
          })
      .def("get_max_isotherm_terms", &MixturePrediction::getMaxIsothermTerms)
      .def("set_temperature", &MixturePrediction::setTemperature, nb::arg("temperature"))
      .def(
          "predict_mixture",
          [](MixturePrediction& self, const std::vector<double>& drivingForces, double externalPressure,
             double gasTemperature, std::vector<double> cachedPressure, std::vector<double> cachedGrandPotential,
             double pH, MixturePrediction::DrivingForceInput input)
          {
            if (drivingForces.empty())
            {
              throw std::invalid_argument("driving_forces must not be empty");
            }

            const std::size_t numberOfComponents = drivingForces.size();
            const std::size_t maxIsothermTerms = self.getMaxIsothermTerms();

            if (cachedPressure.empty())
            {
              cachedPressure.assign(numberOfComponents * maxIsothermTerms, 0.0);
            }
            if (cachedGrandPotential.empty())
            {
              cachedGrandPotential.assign(maxIsothermTerms, 0.0);
            }

            if (cachedPressure.size() < numberOfComponents * maxIsothermTerms)
            {
              throw std::invalid_argument("cached_pressure is smaller than number_of_components * max_isotherm_terms");
            }
            if (cachedGrandPotential.size() < maxIsothermTerms)
            {
              throw std::invalid_argument("cached_grand_potential is smaller than max_isotherm_terms");
            }

            std::vector<double> adsorbedMolFractions(numberOfComponents, 0.0);
            std::vector<double> numberOfMolecules(numberOfComponents, 0.0);
            double gasTemperatureValue = gasTemperature;

            std::pair<std::size_t, std::size_t> performance = self.predictMixture(
                std::span<const double>(drivingForces.data(), drivingForces.size()), externalPressure,
                std::span<double>(adsorbedMolFractions.data(), adsorbedMolFractions.size()),
                std::span<double>(numberOfMolecules.data(), numberOfMolecules.size()), cachedPressure,
                cachedGrandPotential, gasTemperatureValue, pH, input);

            return nb::make_tuple(performance, adsorbedMolFractions, numberOfMolecules, cachedPressure,
                                  cachedGrandPotential, gasTemperatureValue);
          },
          nb::arg("driving_forces"), nb::arg("external_pressure"), nb::arg("gas_temperature"),
          nb::arg("cached_pressure") = std::vector<double>(), nb::arg("cached_grand_potential") = std::vector<double>(),
          nb::arg("ph") = 7.0,
          nb::arg("input") = MixturePrediction::DrivingForceInput::MoleFraction)
      .def(
          "set_pressure",
          [](MixturePrediction& self, double pressureStart, double pressureEnd)
          {
            self.pressureStart = pressureStart;
            self.pressureEnd = pressureEnd;
          },
          nb::arg("pressure_start"), nb::arg("pressure_end"))
      .def(
          "set_components_parameters",
          [](MixturePrediction& self, std::vector<double> molfracs, std::vector<double> params)
          {
            size_t index = 0;
            for (size_t i = 0; i < self.numberOfComponents; ++i)
            {
              self.components[i].initialGasMoleFraction = molfracs[i];
              size_t numberOfParameters = self.components[i].isotherm.numberOfParameters;
              std::vector<double> slicedVec(params.begin() + static_cast<std::ptrdiff_t>(index),
                                            params.begin() + static_cast<std::ptrdiff_t>(index + numberOfParameters));
              index += numberOfParameters;
              self.components[i].isotherm.setParameters(slicedVec);
            }
            self.sortedComponents = self.components;
            self.segregatedSortedComponents =
                std::vector<std::vector<Component>>(self.maxIsothermTerms, std::vector<Component>(self.components));
            self.sortComponents();
          },
          nb::arg("molfracs"), nb::arg("params"))
      .def("get_components_parameters",
           [](const MixturePrediction& self)
           {
             std::vector<double> params;
             for (size_t i = 0; i < self.numberOfComponents; ++i)
             {
               std::vector<double> compParams = self.components[i].isotherm.getParameters();
               params.insert(params.end(), compParams.begin(), compParams.end());
             }
             return params;
           });

  nb::class_<Column> column(m, "Column");
  nb::enum_<Column::BoundaryCondition>(column, "BoundaryCondition", nb::is_arithmetic())
      .value("INLET_PRESSURE_INLET_VELOCITY", Column::BoundaryCondition::InletPressureInletVelocity)
      .value("INLET_PRESSURE_OUTLET_PRESSURE", Column::BoundaryCondition::InletPressureOutletPressure)
      .value("INLET_VELOCITY_OUTLET_PRESSURE", Column::BoundaryCondition::InletVelocityOutletPressure)
      .value("FIXED_VELOCITY", Column::BoundaryCondition::FixedVelocity)
      .value("FIXED_PRESSURE_INLET_VELOCITY", Column::BoundaryCondition::FixedPressureInletVelocity)
      .value("MOMENTUM_BALANCE", Column::BoundaryCondition::MomentumBalance);

  nb::enum_<Column::FlowDirection>(column, "FlowDirection", nb::is_arithmetic())
      .value("FORWARD", Column::FlowDirection::Forward)
      .value("REVERSE", Column::FlowDirection::Reverse);

  nb::enum_<Column::FluidPhase>(column, "FluidPhase", nb::is_arithmetic())
      .value("GAS", Column::FluidPhase::Gas)
      .value("LIQUID", Column::FluidPhase::Liquid);
  nb::enum_<Column::PHMode>(column, "PHMode", nb::is_arithmetic())
      .value("FIXED", Column::PHMode::Fixed)
      .value("H_PLUS", Column::PHMode::HPlus)
      .value("OH_MINUS", Column::PHMode::OHMinus);

  column.def(nb::init<const InputReader&>(), nb::arg("input_reader"))
      .def_rw("physisorption_mixtures", &Column::physisorptionMixtures)
      .def_rw("chemisorption_mixtures", &Column::chemisorptionMixtures)
      .def_rw("components", &Column::components)
      .def_rw("reactions", &Column::reactions)
      .def_rw("boundary_condition", &Column::boundaryCondition)
      .def_rw("flow_direction", &Column::flowDirection)
      .def_rw("closed_end", &Column::closedEnd)
      .def_rw("pressure_rate", &Column::pressureRate)
      .def("gas_inventory", &Column::gasInventory)
      .def("adsorbed_inventory", &Column::adsorbedInventory)
      .def_rw("product_end_concentration", &Column::productEndConcentration)
      .def_rw("product_end_temperature", &Column::productEndTemperature)
      .def_rw("fluid_phase", &Column::fluidPhase)
      .def("surface_pore_transport_sites", &Column::surfacePoreTransportSites, nb::arg("component"))
      .def_rw("liquid_density", &Column::liquidDensity)
      .def_rw("ph_mode", &Column::pHMode)
      .def_rw("ph_value", &Column::pHValue)
      .def_rw("pkw", &Column::pKw)
      .def_rw("ph_component", &Column::pHComponent)
      .def_rw("ph", &Column::pH)
      .def_rw("energy_balance", &Column::energyBalance)
      .def_rw("number_of_grid_points", &Column::numberOfGridPoints)
      .def_rw("number_of_components", &Column::numberOfComponents)
      .def_rw("number_of_adsorbents", &Column::numberOfAdsorbents)
      .def_rw("max_isotherm_terms", &Column::maxIsothermTerms)
      .def_ro("max_chemisorption_sites", &Column::maxChemisorptionSites)
      .def_rw("carrier_gas_component", &Column::carrierGasComponent)
      .def_rw("adsorbent_lengths", &Column::adsorbentLengths)
      .def_rw("adsorbent_interface_lengths", &Column::adsorbentInterfaceLengths)
      .def_rw("adsorbent_interface_grid_points", &Column::adsorbentInterfaceGridPoints)
      .def_rw("adsorbent_mix_fractions", &Column::adsorbentMixFractions)
      .def_rw("adsorbent_void_fractions", &Column::adsorbentVoidFractions)
      .def_rw("particle_densities", &Column::particleDensities)
      .def_rw("particle_diameters", &Column::particleDiameters)
      .def_rw("external_temperature", &Column::externalTemperature)
      .def_rw("inlet_pressure", &Column::inletPressure)
      .def_rw("outlet_pressure", &Column::outletPressure)
      .def_rw("pressure_gradient", &Column::pressureGradient)
      .def_rw("column_entrance_velocity", &Column::columnEntranceVelocity)
      .def_rw("column_length", &Column::columnLength)
      .def_rw("column_distances", &Column::columnDistances)
      .def_rw("dynamic_viscosity", &Column::dynamicViscosity)
      .def_rw("influx_temperature", &Column::influxTemperature)
      .def_rw("internal_diameter", &Column::internalDiameter)
      .def_rw("outer_diameter", &Column::outerDiameter)
      .def_rw("wall_density", &Column::wallDensity)
      .def_rw("gas_thermal_conductivity", &Column::gasThermalConductivity)
      .def_rw("wall_thermal_conductivity", &Column::wallThermalConductivity)
      .def_rw("heat_transfer_gas_solid", &Column::heatTransferGasSolid)
      .def_rw("heat_transfer_gas_wall", &Column::heatTransferGasWall)
      .def_rw("heat_transfer_wall_external", &Column::heatTransferWallExternal)
      .def_rw("heat_capacity_gas", &Column::heatCapacityGas)
      .def_rw("heat_capacity_solid", &Column::heatCapacitySolid)
      .def_rw("heat_capacity_wall", &Column::heatCapacityWall)
      .def_rw("time_normalization_factor", &Column::timeNormalizationFactor)
      .def_rw("iast_performance", &Column::iastPerformance)
      .def_rw("cached_pressure", &Column::cachedPressure)
      .def_rw("cached_grand_potential", &Column::cachedGrandPotential)
      .def_rw("interstitial_gas_velocity", &Column::interstitialGasVelocity)
      .def_rw("gas_density", &Column::gasDensity)
      .def_rw("total_concentration", &Column::totalConcentration)
      .def_rw("total_pressure", &Column::totalPressure)
      .def_rw("mole_fraction", &Column::moleFraction)
      .def_rw("partial_pressure", &Column::partialPressure)
      .def_rw("equilibrium_physisorption", &Column::equilibriumPhysisorption)
      .def_rw("equilibrium_chemisorption", &Column::equilibriumChemisorption)
      .def_rw("fraction_of_adsorbent", &Column::fractionOfAdsorbent)
      .def_rw("bulk_species_sink", &Column::bulkSpeciesSink)
      .def_rw("reaction_physisorption_source", &Column::reactionPhysisorptionSource)
      .def_rw("reaction_chemisorption_source", &Column::reactionChemisorptionSource)
      .def_rw("reaction_pore_concentration_source", &Column::reactionPoreConcentrationSource)
      .def_rw("reaction_heat", &Column::reactionHeat)
      .def_rw("state", &Column::state)
      .def_rw("state_dot", &Column::stateDot)
      .def_prop_ro("concentration",
                   [](const Column& self) { return spanToVector(std::span<const double>(self.concentration)); })
      .def_prop_ro("concentration_dot", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.concentrationDot)); })
      .def_prop_ro("physisorption",
                   [](const Column& self) { return spanToVector(std::span<const double>(self.physisorption)); })
      .def_prop_ro("physisorption_dot", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.physisorptionDot)); })
      .def_prop_ro("chemisorption",
                   [](const Column& self) { return spanToVector(std::span<const double>(self.chemisorption)); })
      .def_prop_ro("chemisorption_dot", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.chemisorptionDot)); })
      .def_prop_ro("surface_concentration", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.surfaceConcentration)); })
      .def_prop_ro("surface_concentration_dot", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.surfaceConcentrationDot)); })
      .def_prop_ro("pore_concentration", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.poreConcentration)); })
      .def_prop_ro("pore_concentration_dot", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.poreConcentrationDot)); })
      .def_prop_ro("surface_pore_transport_enabled",
                   [](const Column& self) { return self.surfacePoreTransportEnabled; })
      .def_prop_ro("gas_temperature", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.gasTemperature)); })
      .def_prop_ro("gas_temperature_dot", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.gasTemperatureDot)); })
      .def_prop_ro("solid_temperature", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.solidTemperature)); })
      .def_prop_ro("solid_temperature_dot", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.solidTemperatureDot)); })
      .def_prop_ro("wall_temperature", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.wallTemperature)); })
      .def_prop_ro("wall_temperature_dot", [](const Column& self)
                   { return spanToVector(std::span<const double>(self.wallTemperatureDot)); })
      .def("state_size", &Column::stateSize)
      .def("bind_state_views", &Column::bindStateViews)
      .def("initialize", &Column::initialize)
      .def("compute_adsorbent_blends", &Column::computeAdsorbentBlends)
      .def("set_temperature", &Column::setTemperature, nb::arg("temperature"))
      .def("__repr__", &Column::repr)
      .def("write_json", &Column::writeJSON, nb::arg("file_name"), nb::arg("time") = 0.0)
      .def("read_json", &Column::readJSON, nb::arg("file_name"));

  m.def(
      "update_velocity_and_pressure",
      [](Column& column)
      {
        computeBulkSpeciesSink(column.physisorptionMixtures, column.numberOfGridPoints, column.numberOfComponents,
                               column.numberOfAdsorbents, column.maxChemisorptionSites, column.geometries,
                               column.fractionOfAdsorbent, column.loadingPrefactor, column.concentration,
                               column.physisorptionDot, column.chemisorptionDot, column.surfaceConcentration,
                               column.bulkSpeciesSink, column.reactionPhysisorptionSource,
                               column.reactionChemisorptionSource, column.reactionBulkSource);
        updateVelocityAndPressure(
            column.components, column.boundaryCondition, column.numberOfGridPoints, column.numberOfComponents,
            column.inletPressure, column.outletPressure, column.pressureGradient, column.columnLength,
            column.numberOfAdsorbents, column.columnEntranceVelocity, column.dynamicViscosity, column.columnDistances,
            column.fractionOfAdsorbent, column.geometries, column.pressureDropLaw, column.totalVoidFraction,
            column.interstitialGasVelocity, column.gasDensity, column.totalConcentration, column.totalPressure,
            column.concentration, column.partialPressure, column.moleFraction, column.bulkSpeciesSink,
            column.gasTemperature, column.fluidPhase, column.liquidDensity, column.pHMode, column.pHValue, column.pKw,
            column.pHComponent, column.pH, column.molecularDispersionCoefficient, column.dispersionLaw,
            column.dispersionReferenceTemperature, column.dispersionReferencePressure,
            column.axialDispersionCoefficient, column.convectionScheme, column.inletCondition, nullptr,
            column.flowEnds());
      },
      nb::arg("column"));

  m.def(
      "compute_equilibrium_loadings",
      [](Column& column)
      {
        const MixturePrediction::DrivingForceInput input = column.fluidPhase == Column::FluidPhase::Gas
                                                               ? MixturePrediction::DrivingForceInput::MoleFraction
                                                               : MixturePrediction::DrivingForceInput::Concentration;
        computePhysisorptionEquilibriumLoadings(
            column.physisorptionMixtures, column.numberOfGridPoints, column.numberOfComponents,
            column.numberOfAdsorbents, column.fractionOfAdsorbent, column.hasAdsorbentOfType, column.maxIsothermTerms,
            column.iastPerformance, column.idealGasMolFractions, column.adsorbedMolFractions, column.numberOfMolecules,
            column.totalPressure, column.equilibriumPhysisorption, column.cachedPressure, column.cachedGrandPotential,
            column.moleFraction, column.solidTemperature, input, column.concentration, column.pH);
        computeChemisorptionEquilibriumLoadings(
            column.chemisorptionMixtures, column.numberOfGridPoints, column.numberOfComponents,
            column.numberOfAdsorbents, column.fractionOfAdsorbent, column.hasAdsorbentOfType,
            column.maxChemisorptionSites, column.iastPerformance, column.idealGasMolFractions,
            column.adsorbedMolFractions, column.numberOfMolecules, column.totalPressure,
            column.equilibriumChemisorption, column.cachedChemisorptionPressure,
            column.cachedChemisorptionGrandPotential, column.moleFraction, column.solidTemperature, input,
            column.concentration, column.pH);
      },
      nb::arg("column"));

  m.def("compute_first_derivatives", [](Column& column) { computeDerivatives(column); }, nb::arg("column"));

  m.def(
      "compute_weno",
      [](const std::vector<double>& input, const std::vector<double>& columnDistances)
      {
        std::vector<double> output(input.size(), 0.0);
        computeWENO(input, columnDistances, output);
        return output;
      },
      nb::arg("input"), nb::arg("column_distances"));

  nb::class_<RungeKutta3>(m, "RungeKutta3")
      .def(nb::init<const InputReader&>(), nb::arg("input_reader"))
      .def(nb::init<double, std::size_t>(), nb::arg("time_step"), nb::arg("number_of_init_time_steps") = 0)
      .def_rw("time_step", &RungeKutta3::timeStep)
      .def_rw("number_of_init_time_steps", &RungeKutta3::numberOfInitTimeSteps)
      .def_rw("number_of_steps_taken", &RungeKutta3::numberOfStepsTaken)
      .def(
          "advance",
          [](RungeKutta3& self, Column& column, double startTime, double endTime)
          {
            Timing timings;
            self.advance(column, startTime, endTime, timings);
          },
          nb::arg("column"), nb::arg("start_time"), nb::arg("end_time"));

  nb::class_<ROS34PW2>(m, "ROS34PW2")
      .def(nb::init<const InputReader&>(), nb::arg("input_reader"))
      .def(nb::init<double, double, double, double, double>(), nb::arg("relative_tolerance") = 1.0e-6,
           nb::arg("absolute_tolerance_concentration") = 1.0e-7, nb::arg("absolute_tolerance_loading") = 1.0e-8,
           nb::arg("absolute_tolerance_temperature") = 1.0e-5, nb::arg("maximum_time_step") = 0.0)
      .def_rw("relative_tolerance", &ROS34PW2::relativeTolerance)
      .def_rw("absolute_tolerance_concentration", &ROS34PW2::absoluteToleranceConcentration)
      .def_rw("absolute_tolerance_loading", &ROS34PW2::absoluteToleranceLoading)
      .def_rw("absolute_tolerance_temperature", &ROS34PW2::absoluteToleranceTemperature)
      .def_rw("maximum_time_step", &ROS34PW2::maximumTimeStep)
      .def_ro("time_step", &ROS34PW2::timeStep)
      .def_ro("number_of_steps", &ROS34PW2::numberOfSteps)
      .def_ro("number_of_rejected_steps", &ROS34PW2::numberOfRejectedSteps)
      .def_ro("number_of_evaluations", &ROS34PW2::numberOfEvaluations)
      .def_ro("number_of_jacobians", &ROS34PW2::numberOfJacobians)
      .def_ro("number_of_mixture_predictions", &ROS34PW2::numberOfMixturePredictions)
      .def("reinitialize", &ROS34PW2::reinitialize)
      .def(
          "advance",
          [](ROS34PW2& self, Column& column, double startTime, double endTime)
          {
            Timing timings;
            self.advance(column, startTime, endTime, timings);
          },
          nb::arg("column"), nb::arg("start_time"), nb::arg("end_time"));

  nb::class_<CVODE>(m, "CVODE")
      .def(nb::init<const InputReader&>(), nb::arg("input_reader"))
      .def(nb::init<>())
      .def("reinitialize", nb::overload_cast<>(&CVODE::reinitialize))
      .def("initialize", &CVODE::initialize, nb::arg("column"), nb::arg("start_time") = 0.0)
      .def(
          "advance",
          [](CVODE& self, Column& column, double endTime)
          {
            Timing timings;
            self.advance(column, endTime, timings);
          },
          nb::arg("column"), nb::arg("end_time"));

  nb::enum_<BreakthroughIntegrationScheme>(m, "BreakthroughIntegrationScheme", nb::is_arithmetic())
      .value("SSP_RK", BreakthroughIntegrationScheme::SSP_RK)
      .value("CVODE", BreakthroughIntegrationScheme::CVODE)
      .value("ROS34PW2", BreakthroughIntegrationScheme::ROS34PW2);

  bindBreakthrough(m);

  nb::class_<Fitting> fitting(m, "Fitting");

  nb::enum_<Fitting::PressureScale>(fitting, "PressureScale", nb::is_arithmetic())
      .value("LOG", Fitting::PressureScale::Log)
      .value("LINEAR", Fitting::PressureScale::Linear);

  nb::enum_<Fitting::FittingWeighting>(fitting, "FittingWeighting", nb::is_arithmetic())
      .value("ABSOLUTE", Fitting::FittingWeighting::Absolute)
      .value("RELATIVE", Fitting::FittingWeighting::Relative);

  fitting.def(nb::init<const InputReader&>(), nb::arg("input_reader"))
      .def_rw("number_of_components", &Fitting::numberOfComponents)
      .def_rw("components", &Fitting::components)
      .def_rw("display_name", &Fitting::displayName)
      .def_rw("component_name", &Fitting::componentName)
      .def_rw("filename", &Fitting::filename)
      .def_rw("isotherms", &Fitting::isotherms)
      .def_rw("column_pressure", &Fitting::columnPressure)
      .def_rw("column_loading", &Fitting::columnLoading)
      .def_rw("column_error", &Fitting::columnError)
      .def_rw("maximum_loading", &Fitting::maximumLoading)
      .def_rw("pressure_scale", &Fitting::pressureScale)
      .def_rw("fitting_weighting", &Fitting::fittingWeighting)
      .def_rw("raw_data", &Fitting::rawData)
      .def("read_data", &Fitting::readData, nb::arg("component"))
      .def("run", [](Fitting& self) { self.afterOutput = &checkSignals; self.run(); })
      .def("write_components_json", &Fitting::writeComponentsJson, nb::arg("path"));

  nb::class_<SwingAdsorptionSubStage>(m, "SwingAdsorptionSubStage")
      .def(nb::init<>())
      .def_rw("name", &SwingAdsorptionSubStage::name)
      .def_rw("temperature", &SwingAdsorptionSubStage::temperature)
      .def_rw("pressure", &SwingAdsorptionSubStage::pressure)
      .def_rw("duration", &SwingAdsorptionSubStage::duration)
      .def_rw("flow_direction", &SwingAdsorptionSubStage::flowDirection)
      .def_rw("product_end_mole_fractions", &SwingAdsorptionSubStage::productEndMoleFractions)
      .def_rw("closed_end", &SwingAdsorptionSubStage::closedEnd)
      .def_rw("ramp_time_constant", &SwingAdsorptionSubStage::rampTimeConstant);

  nb::class_<SwingAdsorptionPhaseRecord>(m, "SwingAdsorptionPhaseRecord")
      .def_ro("name", &SwingAdsorptionPhaseRecord::name)
      .def_ro("start_time", &SwingAdsorptionPhaseRecord::startTime)
      .def_ro("end_time", &SwingAdsorptionPhaseRecord::endTime)
      .def_ro("pressure_at_zero", &SwingAdsorptionPhaseRecord::pressureAtZero)
      .def_ro("pressure_at_length", &SwingAdsorptionPhaseRecord::pressureAtLength)
      .def_ro("gas_deviation", &SwingAdsorptionPhaseRecord::gasDeviation)
      .def_ro("gas_at_start", &SwingAdsorptionPhaseRecord::gasAtStart)
      .def_ro("adsorbed_at_start", &SwingAdsorptionPhaseRecord::adsorbedAtStart)
      .def_ro("gas_at_end", &SwingAdsorptionPhaseRecord::gasAtEnd)
      .def_ro("adsorbed_at_end", &SwingAdsorptionPhaseRecord::adsorbedAtEnd)
      .def_ro("stream_amounts", &SwingAdsorptionPhaseRecord::streamAmounts)
      .def_ro("wall_heat", &SwingAdsorptionPhaseRecord::wallHeat)
      .def_ro("exhaust_work", &SwingAdsorptionPhaseRecord::exhaustWork);

  bindSwingAdsorption(m);
  bindOptimization(m);

  m.def("read_input", [](const std::string& fileName) { return InputReader(fileName); }, nb::arg("file_name"));

  m.def(
      "simulation_from_file",
      [](const std::string& fileName) -> nb::object
      {
        InputReader inputReader(fileName);
        if (inputReader.optimization.has_value()) return nb::cast(Optimization(fileName));
        switch (inputReader.simulationType)
        {
          // Breakthrough and SwingAdsorption own a CVODE, which can be neither copied nor moved.
          case InputReader::SimulationType::Breakthrough:
            return nb::cast(new Breakthrough(inputReader), nb::rv_policy::take_ownership);
          case InputReader::SimulationType::MixturePrediction:
            return nb::cast(MixturePrediction(inputReader));
          case InputReader::SimulationType::Fitting:
            return nb::cast(Fitting(inputReader));
          case InputReader::SimulationType::SwingAdsorption:
            return nb::cast(new SwingAdsorption(inputReader), nb::rv_policy::take_ownership);
        }

        throw std::invalid_argument("Unknown SimulationType");
      },
      nb::arg("file_name"));
}
