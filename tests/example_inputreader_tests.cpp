#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "column.h"
#include "component.h"
#include "fitting.h"
#include "inputreader.h"
#include "integrators/compute.h"
#include "integrators/cvode.h"
#include "integrators/rk3.h"
#include "integrators/ros34pw2.h"
#include "integrators/sorption.h"
#include "integrators/transport.h"
#include "isotherm.h"
#include "json.h"
#include "swing_adsorption.h"
#include "utils.h"
#include "temporary_directory.h"

namespace
{
std::string examplePath(const std::string& relativePath)
{
  return (std::filesystem::path{RUPTURA_SOURCE_DIR} / relativePath).string();
}

double langmuir(double saturationLoading, double affinity, double pressure)
{
  const double bp = affinity * pressure;
  return saturationLoading * bp / (1.0 + bp);
}

double langmuirFreundlich(double saturationLoading, double affinity, double exponent, double pressure)
{
  const double bp = affinity * std::pow(pressure, exponent);
  return saturationLoading * bp / (1.0 + bp);
}

std::vector<double> toVector(std::span<const double> values) { return {values.begin(), values.end()}; }

double maxAbsDifference(std::span<const double> left, const std::vector<double>& right)
{
  double maxDifference = 0.0;
  for (size_t i = 0; i < left.size(); ++i)
  {
    maxDifference = std::max(maxDifference, std::abs(left[i] - right[i]));
  }
  return maxDifference;
}

double expectedMassDerivative(const Column& column, size_t grid, size_t comp)
{
  const size_t n = column.numberOfComponents;
  const size_t componentBlockSize = column.concentration.size();
  const double invDz = static_cast<double>(column.numberOfGridPoints) / column.columnLength;
  const double prefactor = column.geometries.front().loadingPrefactor(column.particleDensities.front());

  if (grid == 0)
  {
    return 0.0;
  }

  const double advectiveFluxDifference =
      (column.interstitialGasVelocity[grid] * column.concentration[grid * n + comp] -
       column.interstitialGasVelocity[grid - 1] * column.concentration[(grid - 1) * n + comp]) *
      invDz;

  const size_t index = grid * n + comp;
  double chemisorptionDot = 0.0;
  for (size_t site = 0; site < column.components[comp].chemisorption.numberOfSites; ++site)
  {
    chemisorptionDot += column.chemisorptionDot[site * componentBlockSize + index];
  }
  return -advectiveFluxDifference - prefactor * (column.physisorptionDot[index] + chemisorptionDot);
}

Column loadBeaBreakthroughColumn()
{
  InputReader reader(examplePath("examples/BEA-alkanes-C7/breakthrough/simulation.json"));
  Column column(reader);
  column.initialize();
  // Column state after 100 s of RungeKutta3 on this example (Δt = 1e-3 s); running the example overwrites its own
  // column.json, so the snapshot is kept with the tests.
  column.readJSON(examplePath("tests/data/bea_breakthrough_column.json"));
  // The snapshot is an older state file that also holds the derived fields; readJSON reads the state only.
  std::ifstream snapshotFile(examplePath("tests/data/bea_breakthrough_column.json"));
  const nlohmann::json snapshot = nlohmann::json::parse(snapshotFile);
  for (const auto& [key, field] :
       {std::pair{"interstitialGasVelocity", &column.interstitialGasVelocity},
        std::pair{"gasDensity", &column.gasDensity},
        std::pair{"totalConcentration", &column.totalConcentration},
        std::pair{"totalPressure", &column.totalPressure},
        std::pair{"moleFraction", &column.moleFraction},
        std::pair{"partialPressure", &column.partialPressure},
        std::pair{"equilibriumPhysisorption", &column.equilibriumPhysisorption},
        std::pair{"bulkSpeciesSink", &column.bulkSpeciesSink},
        std::pair{"cachedPressure", &column.cachedPressure},
        std::pair{"cachedGrandPotential", &column.cachedGrandPotential}})
  {
    *field = snapshot.at(key).get<std::vector<double>>();
  }
  for (const auto& [key, field] : {std::pair{"concentrationDot", column.concentrationDot},
                                   std::pair{"physisorptionDot", column.physisorptionDot}})
  {
    std::ranges::copy(snapshot.at(key).get<std::vector<double>>(), field.begin());
  }
  column.convectionScheme = Column::ConvectionScheme::Upwind;  // the snapshot and expectedMassDerivative are upwind
  return column;
}

void writeGeneralChemisorptionInput(const std::filesystem::path& path, bool usePoreSurfaceTransport,
                                    const std::string& concentrationOrder = "1")
{
  std::ofstream out(path);
  out << R"json(
{
  "SimulationType": "Breakthrough",
  "BreakthroughIntegrator": "RungeKutta3",
  "BoundaryCondition": "InletPressureInletVelocity",
  "Temperature": 300.0,
  "ColumnVoidFraction": 0.4,
  "DynamicViscosity": 1.0e-5,
  "ParticleDiameter": 1.0e-3,
  "Geometry": {
    "Type": "PackedBed",
    "ColumnVoidFraction": 0.4,
    "ParticleDiameter": 1.0e-3
  },
  "ParticleDensity": 1000.0,
  "InletPressure": 100000.0,
  "ColumnEntranceVelocity": 0.1,
  "ColumnLength": 0.1,
  "NumberOfGridPoints": 2,
  "SimulationTime": 0.01,
  "TimeStep": 0.01,
  "Components": [
    {
      "Name": "He",
      "CarrierGas": true,
      "GasPhaseMolFraction": 0.9,
      "MolecularWeight": 0.004
    },
    {
      "Name": "CO2",
      "GasPhaseMolFraction": 0.1,
      "MassTransferCoefficient": 0.0,
      "AxialDispersionCoefficient": 0.0,
      "MolecularWeight": 0.044,
      "ChemisorptionSites": [{
        "Type": "Langmuir",
        "Parameters": [2.0, 1.0e-5],
        "RateEquation": "General",
        "RateEquationParameters": {
          "AdsorptionRateCoefficient": 1.0e-4,
          "DesorptionRateCoefficient": 0.0,
          "PoreConcentrationOrder": )json"
      << concentrationOrder << R"json(,
          "CapacityOrder": 1,
          "DesorptionOrder": 1,
          "FilmMassTransferCoefficient": 2.0e-3,
          "PoreDiffusivity": 1.0e-10,
          "UsePoreSurfaceTransport": )json"
      << (usePoreSurfaceTransport ? "true" : "false") << R"json(
        },
        "HeatOfAdsorption": 42000.0,
        "MaximumLoading": 2.0
      }],
      "PhysisorptionSites": [
        {"Type": "Langmuir", "Parameters": [1.0, 1.0e-5]}
      ]
    }
  ]
}
)json";
}

void writeElovichChemisorptionInput(const std::filesystem::path& path, bool usePoreSurfaceTransport)
{
  writeGeneralChemisorptionInput(path, usePoreSurfaceTransport);

  std::ifstream input(path);
  nlohmann::json data = nlohmann::json::parse(input);
  auto& chemisorption = data["Components"][1]["ChemisorptionSites"][0];
  chemisorption["RateEquation"] = "Elovich";
  chemisorption["RateEquationParameters"] = {
      {"Alpha", 0.25},
      {"Beta", 0.5},
      {"FilmMassTransferCoefficient", 2.0e-3},
      {"PoreDiffusivity", 1.0e-10},
      {"UsePoreSurfaceTransport", usePoreSurfaceTransport},
  };
  input.close();

  std::ofstream output(path);
  output << data;
}

void writeMultiSiteChemisorptionInput(const std::filesystem::path& path, bool secondSiteUsesPoreSurfaceTransport)
{
  writeGeneralChemisorptionInput(path, false);

  std::ifstream input(path);
  nlohmann::json data = nlohmann::json::parse(input);
  auto& component = data["Components"][1];
  nlohmann::json general = component["ChemisorptionSites"][0];
  general["MaximumLoading"] = 1.0;
  general["Parameters"] = {1.0, 1.0e-5};
  nlohmann::json elovich = {
      {"Type", "Langmuir"},
      {"Parameters", {2.0, 2.0e-5}},
      {"RateEquation", "Elovich"},
      {"RateEquationParameters",
       {
           {"Alpha", 0.25},
           {"Beta", 0.5},
           {"FilmMassTransferCoefficient", 2.0e-3},
           {"PoreDiffusivity", 1.0e-10},
           {"UsePoreSurfaceTransport", secondSiteUsesPoreSurfaceTransport},
       }},
      {"HeatOfAdsorption", 42000.0},
      {"MaximumLoading", 2.0},
  };
  component["ChemisorptionSites"] = nlohmann::json::array({general, elovich});
  input.close();

  std::ofstream output(path);
  output << data;
}

void writeReactionInput(const std::filesystem::path& path, const std::string& phase = "Physisorbed",
                        const std::string& style = "GeneralPowerLaw", bool energyBalance = true,
                        const std::string& reactants = "[1]", const std::string& products = "[2]",
                        const std::string& adsorptionConstants = "")
{
  std::ofstream out(path);
  out << R"json(
{
  "SimulationType": "Breakthrough",
  "BreakthroughIntegrator": "RungeKutta3",
  "BoundaryCondition": "InletPressureInletVelocity",
  "Temperature": 300.0,
  "ColumnVoidFraction": 0.4,
  "DynamicViscosity": 1.0e-5,
  "ParticleDiameter": 1.0e-3,
  "Geometry": {
    "Type": "PackedBed",
    "ColumnVoidFraction": 0.4,
    "ParticleDiameter": 1.0e-3
  },
  "ParticleDensity": 1000.0,
  "InletPressure": 100000.0,
  "ColumnEntranceVelocity": 0.1,
  "ColumnLength": 0.1,
  "NumberOfGridPoints": 2,
  "SimulationTime": 0.01,
  "TimeStep": 0.01,
  "energyBalance": )json"
      << (energyBalance ? "true" : "false") << R"json(,
  "heatCapacityGas": 1.0,
  "heatCapacitySolid": 1000.0,
  "heatCapacityWall": 1.0,
  "wallDensity": 1.0,
  "Components": [
    {
      "Name": "He",
      "CarrierGas": true,
      "GasPhaseMolFraction": 0.8,
      "MolecularWeight": 0.004
    },
    {
      "Name": "A",
      "GasPhaseMolFraction": 0.2,
      "MassTransferCoefficient": 0.0,
      "AxialDispersionCoefficient": 0.0,
      "MolecularWeight": 0.044,
      "HeatOfAdsorption": 0.0,
      "PhysisorptionSites": [{"Type": "Langmuir", "Parameters": [1.0, 1.0e-5]}]
    },
    {
      "Name": "B",
      "GasPhaseMolFraction": 0.0,
      "MassTransferCoefficient": 0.0,
      "AxialDispersionCoefficient": 0.0,
      "MolecularWeight": 0.028,
      "HeatOfAdsorption": 0.0,
      "PhysisorptionSites": [{"Type": "Langmuir", "Parameters": [1.0, 1.0e-5]}]
    }
  ],
  "Reactions": [
    {
      "Phase": ")json"
      << phase << R"json(",
      "Style": ")json"
      << style << R"json(",
      "Reactants": )json"
      << reactants << R"json(,
      "Products": )json"
      << products << R"json(,
      "Stoichiometry": {
        "Reactants": [1.0],
        "Products": [1.0]
      },
      "Kinetics": {
        "ForwardRateCoefficient": 1.0,
        "EquilibriumConstant": {"Value": 1.0e9, "Law": "VantHoff"},
        "HeatOfReaction": 1000.0)json"
      << (adsorptionConstants.empty() ? "" : ",\n        \"AdsorptionConstants\": " + adsorptionConstants)
      << R"json(
      }
    }
  ]
}
)json";
}
}  // namespace

TEST(ExampleInputReader, LoadsBeaAlkanesMixturePrediction)
{
  InputReader reader(examplePath("examples/BEA-alkanes-C7/iast/simulation.json"));

  EXPECT_EQ(reader.simulationType, InputReader::SimulationType::MixturePrediction);
  EXPECT_EQ(reader.displayName, "BEA");
  EXPECT_DOUBLE_EQ(reader.temperature, 552.0);
  EXPECT_DOUBLE_EQ(reader.pressureStart, 1000.0);
  EXPECT_DOUBLE_EQ(reader.pressureEnd, 10000000.0);
  EXPECT_EQ(reader.numberOfPressurePoints, 100U);
  EXPECT_EQ(reader.pressureScale, 0U);

  ASSERT_EQ(reader.components.size(), 8U);
  EXPECT_EQ(reader.numberOfCarrierGases, 1U);
  EXPECT_EQ(reader.carrierGasComponent, 0U);
  EXPECT_EQ(reader.maxIsothermTerms, 2U);

  const Component& helium = reader.components[0];
  EXPECT_EQ(helium.name, "Helium");
  EXPECT_TRUE(helium.isCarrierGas);
  EXPECT_DOUBLE_EQ(helium.initialGasMoleFraction, 0.93);
  ASSERT_EQ(helium.isotherm.sites.size(), 1U);
  EXPECT_EQ(helium.isotherm.sites[0].type, Isotherm::Type::Langmuir);
  EXPECT_DOUBLE_EQ(helium.isotherm.sites[0].parameters[0], 1.0);
  EXPECT_DOUBLE_EQ(helium.isotherm.sites[0].parameters[1], 0.0);

  const Component& nC7 = reader.components[1];
  EXPECT_EQ(nC7.name, "nC7");
  EXPECT_DOUBLE_EQ(nC7.initialGasMoleFraction, 0.01);
  ASSERT_EQ(nC7.isotherm.sites.size(), 2U);
  EXPECT_EQ(nC7.isotherm.numberOfParameters, 4U);
  EXPECT_EQ(nC7.isotherm.sites[0].type, Isotherm::Type::Langmuir);
  EXPECT_DOUBLE_EQ(nC7.isotherm.sites[0].parameters[0], 1.09984);
  EXPECT_DOUBLE_EQ(nC7.isotherm.sites[0].parameters[1], 6.55857e-05);
  EXPECT_DOUBLE_EQ(nC7.isotherm.sites[1].parameters[0], 0.19466);
  EXPECT_DOUBLE_EQ(nC7.isotherm.sites[1].parameters[1], 8.90731e-07);

  constexpr double pressure = 100000.0;
  const double expectedLoading = langmuir(1.09984, 6.55857e-05, pressure) + langmuir(0.19466, 8.90731e-07, pressure);
  EXPECT_NEAR(nC7.isotherm.value(pressure), expectedLoading, 1e-12);

  ASSERT_EQ(reader.adsorbentComponents.size(), 1U);
  EXPECT_EQ(reader.adsorbentComponents[0].size(), reader.components.size());
  EXPECT_EQ(reader.columnDistances.size(), reader.numberOfGridPoints + 1);
  EXPECT_DOUBLE_EQ(reader.columnDistances.front(), 0.0);
  EXPECT_DOUBLE_EQ(reader.columnDistances.back(), reader.columnLength);
}

TEST(ExampleInputReader, LoadsCompleteBeaMpdBreakthroughBenchmarkMatrix)
{
  const std::filesystem::path benchmarkDirectory =
      std::filesystem::path(RUPTURA_SOURCE_DIR) / "examples" / "MPD" / "BEA-alkanes" / "breakthrough";
  std::set<std::tuple<size_t, size_t, size_t, int>> combinations;

  for (const std::filesystem::directory_entry& entry : std::filesystem::directory_iterator(benchmarkDirectory))
  {
    const std::filesystem::path inputPath = entry.path() / "simulation.json";
    if (!entry.is_directory() || !std::filesystem::is_regular_file(inputPath)) continue;

    InputReader reader(inputPath.string());
    EXPECT_EQ(reader.simulationType, InputReader::SimulationType::Breakthrough);
    EXPECT_EQ(reader.components.size(), 8U);
    EXPECT_EQ(reader.numberOfCarrierGases, 1U);
    EXPECT_FALSE(reader.autoSimulationTime);
    EXPECT_GT(reader.simulationTime, 0.0);
    EXPECT_TRUE(reader.breakthroughIntegrator == 0U || reader.breakthroughIntegrator == 1U);
    EXPECT_TRUE(reader.numberOfGridPoints == 20U || reader.numberOfGridPoints == 50U ||
                reader.numberOfGridPoints == 100U);

    const int velocityMilliMetresPerSecond = static_cast<int>(std::lround(1000.0 * reader.columnEntranceVelocity));
    EXPECT_TRUE(velocityMilliMetresPerSecond == 19 || velocityMilliMetresPerSecond == 190);
    const auto [_, inserted] = combinations.emplace(reader.mixturePredictionMethod, reader.breakthroughIntegrator,
                                                     reader.numberOfGridPoints, velocityMilliMetresPerSecond);
    EXPECT_TRUE(inserted) << "duplicate benchmark combination in " << inputPath;
  }

  EXPECT_EQ(combinations.size(), 24U);
  for (size_t method : {static_cast<size_t>(MixturePrediction::PredictionMethod::SCI),
                        static_cast<size_t>(MixturePrediction::PredictionMethod::MPD)})
  {
    for (size_t integrator : {0U, 1U})
    {
      for (size_t gridPoints : {20U, 50U, 100U})
      {
        for (int velocity : {19, 190})
        {
          EXPECT_TRUE(combinations.contains({method, integrator, gridPoints, velocity}));
        }
      }
    }
  }
}

TEST(ExampleInputReader, LoadsCoBdpAlkanesBreakthrough)
{
  InputReader reader(examplePath("examples/CoBDP-alkanes-C6/breakthrough/simulation.json"));

  EXPECT_EQ(reader.simulationType, InputReader::SimulationType::Breakthrough);
  EXPECT_EQ(reader.displayName, "CoBDP");
  EXPECT_DOUBLE_EQ(reader.temperature, 443.0);
  EXPECT_DOUBLE_EQ(reader.columnVoidFraction, 0.4);
  EXPECT_DOUBLE_EQ(reader.particleDensity, 703.4);
  EXPECT_DOUBLE_EQ(reader.inletPressure, 2000000.0);
  EXPECT_DOUBLE_EQ(reader.pressureGradient, 0.0);
  EXPECT_DOUBLE_EQ(reader.columnEntranceVelocity, 0.1);
  EXPECT_DOUBLE_EQ(reader.columnLength, 0.3);
  EXPECT_EQ(reader.breakthroughIntegrator, 1U);
  EXPECT_TRUE(reader.autoSimulationTime);
  EXPECT_DOUBLE_EQ(reader.writeInterval, 50.0);
  EXPECT_EQ(reader.numberOfGridPoints, 200U);

  ASSERT_EQ(reader.components.size(), 6U);
  EXPECT_EQ(reader.numberOfCarrierGases, 1U);
  EXPECT_EQ(reader.carrierGasComponent, 0U);
  EXPECT_EQ(reader.maxIsothermTerms, 2U);

  const Component& nC6 = reader.components[1];
  EXPECT_EQ(nC6.name, "nC6");
  EXPECT_DOUBLE_EQ(nC6.initialGasMoleFraction, 0.01);
  EXPECT_DOUBLE_EQ(nC6.massTransferCoefficient, 0.06);
  EXPECT_DOUBLE_EQ(nC6.axialDispersionCoefficient, 0.0);
  ASSERT_EQ(nC6.isotherm.sites.size(), 2U);
  EXPECT_EQ(nC6.isotherm.sites[0].type, Isotherm::Type::Langmuir_Freundlich);
  EXPECT_DOUBLE_EQ(nC6.isotherm.sites[0].parameters[0], 1.1);
  EXPECT_DOUBLE_EQ(nC6.isotherm.sites[0].parameters[1], 0.000214);
  EXPECT_DOUBLE_EQ(nC6.isotherm.sites[0].parameters[2], 0.6);
  EXPECT_DOUBLE_EQ(nC6.isotherm.sites[1].parameters[0], 4.8);
  EXPECT_DOUBLE_EQ(nC6.isotherm.sites[1].parameters[1], 2.39e-05);
  EXPECT_DOUBLE_EQ(nC6.isotherm.sites[1].parameters[2], 1.35);

  constexpr double pressure = 250000.0;
  const double expectedLoading =
      langmuirFreundlich(1.1, 0.000214, 0.6, pressure) + langmuirFreundlich(4.8, 2.39e-05, 1.35, pressure);
  EXPECT_NEAR(nC6.isotherm.value(pressure), expectedLoading, 1e-12);

  ASSERT_EQ(reader.adsorbentComponents.size(), 1U);
  EXPECT_EQ(reader.adsorbentComponents[0].size(), reader.components.size());
  EXPECT_EQ(reader.columnDistances.size(), 201U);
  EXPECT_DOUBLE_EQ(reader.columnDistances.front(), 0.0);
  EXPECT_DOUBLE_EQ(reader.columnDistances.back(), 0.3);
}

TEST(ExampleInputReader, ParsesTheAdaptiveROS34PW2Integrator)
{
  std::ifstream input(examplePath("examples/BEA-alkanes-C7/breakthrough/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();
  data["BreakthroughIntegrator"] = "ROS34PW2";
  data["SimulationTime"] = 1.0;
  data["ROS34PW2RelativeTolerance"] = 1.0e-6;
  data["ROS34PW2AbsoluteToleranceConcentration"] = 1.0e-8;
  data["ROS34PW2AbsoluteToleranceLoading"] = 1.0e-9;
  data["ROS34PW2AbsoluteToleranceTemperature"] = 1.0e-5;
  data["ROS34PW2MaximumTimeStep"] = 0.25;
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_ros34pw2_integrator.json";
  std::ofstream(path) << data;

  {
    InputReader reader(path.string());
    EXPECT_EQ(reader.breakthroughIntegrator, 2U);
    EXPECT_EQ(static_cast<BreakthroughIntegrationScheme>(reader.breakthroughIntegrator),
              BreakthroughIntegrationScheme::ROS34PW2);
    EXPECT_EQ(reader.convectionScheme, 1U);  // WENO3, as for every integrator

    ROS34PW2 integrator(reader);
    EXPECT_DOUBLE_EQ(integrator.relativeTolerance, 1.0e-6);
    EXPECT_DOUBLE_EQ(integrator.absoluteToleranceConcentration, 1.0e-8);
    EXPECT_DOUBLE_EQ(integrator.absoluteToleranceLoading, 1.0e-9);
    EXPECT_DOUBLE_EQ(integrator.absoluteToleranceTemperature, 1.0e-5);
    EXPECT_DOUBLE_EQ(integrator.maximumTimeStep, 0.25);

    Column column(reader);
    column.initialize();
    Timing timings;
    integrator.advance(column, 0.0, reader.simulationTime, timings);
    EXPECT_GE(integrator.numberOfSteps, 4U);  // the maximum step
  }

  // ROS34PW2 chooses its own steps, like CVODE.
  data["TimeStep"] = 0.01;
  std::ofstream(path) << data;
  EXPECT_THROW(
      {
        try
        {
          static_cast<void>(InputReader(path.string()));
        }
        catch (const std::runtime_error& error)
        {
          EXPECT_NE(std::string(error.what()).find("TimeStep is not used by ROS34PW2"), std::string::npos)
              << error.what();
          throw;
        }
      },
      std::runtime_error);
  data.erase("TimeStep");
  data["ROS34PW2RelativeTolerance"] = 0.0;
  std::ofstream(path) << data;
  EXPECT_THROW(InputReader{path.string()}, std::runtime_error);

  // SIRK3 and ROS3 were removed.
  data["ROS34PW2RelativeTolerance"] = 1.0e-6;
  for (const std::string removed : {"SIRK3", "ROS3"})
  {
    data["BreakthroughIntegrator"] = removed;
    std::ofstream(path) << data;
    EXPECT_THROW(InputReader{path.string()}, std::runtime_error) << removed;
  }
}

TEST(ExampleInputReader, ROS34PW2AcceptsReactionsChemisorptionAndPoreTransport)
{
  // The stage matrices of ROS34PW2 approximate the Jacobian; what they leave out is treated explicitly.
  auto expectAccepted = [](const std::filesystem::path& path)
  {
    std::ifstream input(path);
    nlohmann::json data = nlohmann::json::parse(input);
    input.close();
    data["BreakthroughIntegrator"] = "ROS34PW2";
    data.erase("TimeStep");
    data.erase("NumberOfInitTimeSteps");
    std::ofstream(path) << data;
    EXPECT_NO_THROW(static_cast<void>(InputReader(path.string()))) << path;
  };

  const std::filesystem::path reactionPath = testTemporaryDirectory() / "ruptura_ros34pw2_physisorbed_reaction.json";
  writeReactionInput(reactionPath, "Physisorbed", "GeneralPowerLaw", false);
  expectAccepted(reactionPath);

  const std::filesystem::path porePath = testTemporaryDirectory() / "ruptura_ros34pw2_pore_transport.json";
  writeGeneralChemisorptionInput(porePath, true);
  expectAccepted(porePath);
}

TEST(ExampleInputReader, ParsesAndValidatesCvodeMaximumOrder)
{
  std::ifstream input(examplePath("examples/BEA-alkanes-C7/breakthrough/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_cvode_maximum_order.json";

  std::ofstream(path) << data;
  EXPECT_EQ(InputReader(path.string()).cvodeMaximumOrder, 5U);
  EXPECT_EQ(InputReader(path.string()).cvodeLinearSolver, 1U);

  data["CVODEMaximumOrder"] = 3;
  std::ofstream(path) << data;
  const InputReader reader(path.string());
  EXPECT_EQ(reader.cvodeMaximumOrder, 3U);
#if BUILD_SUNDIALS
  EXPECT_EQ(CVODE(reader).maximumOrder, 3);
#endif

  for (int order : {0, 6})
  {
    data["CVODEMaximumOrder"] = order;
    std::ofstream(path) << data;
    EXPECT_THROW(InputReader{path.string()}, std::runtime_error);
  }
}

TEST(ExampleInputReader, ParsesTheCvodePreconditionerOnlyWithSpgmr)
{
  std::ifstream input(examplePath("examples/BEA-alkanes-C7/breakthrough/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_cvode_preconditioner.json";

  std::ofstream(path) << data;
  EXPECT_EQ(InputReader(path.string()).cvodePreconditioner, 0U);

  data["CVODELinearSolver"] = "SPGMR";
  data["CVODEPreconditioner"] = "SorptionJacobian";
  std::ofstream(path) << data;
  const InputReader reader(path.string());
  EXPECT_EQ(reader.cvodePreconditioner, 1U);
#if BUILD_SUNDIALS
  EXPECT_EQ(CVODE(reader).preconditionerType, CVODE::PreconditionerType::SorptionJacobian);
#endif

  data["CVODELinearSolver"] = "Dense";
  std::ofstream(path) << data;
  EXPECT_THROW(InputReader{path.string()}, std::runtime_error);

  data["CVODELinearSolver"] = "SPGMR";
  data["CVODEPreconditioner"] = "Jacobi";
  std::ofstream(path) << data;
  EXPECT_THROW(InputReader{path.string()}, std::runtime_error);
}

TEST(ExampleInputReader, ParsesTheKluLinearSolverForPhysisorptionOnly)
{
  std::ifstream input(examplePath("examples/BEA-alkanes-C7/breakthrough/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();
  data["BreakthroughIntegrator"] = "CVODE";
  data["CVODELinearSolver"] = "KLU";
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_cvode_klu.json";
  std::ofstream(path) << data;
  const InputReader reader(path.string());
  EXPECT_EQ(reader.cvodeLinearSolver, 2U);
#if BUILD_SUNDIALS
  EXPECT_EQ(CVODE(reader).linearSolverType, CVODE::LinearSolverType::KLU);
#endif

  const std::filesystem::path reactionPath = testTemporaryDirectory() / "ruptura_cvode_klu_reaction.json";
  writeReactionInput(reactionPath, "Physisorbed", "GeneralPowerLaw", false);
  std::ifstream reactionInput(reactionPath);
  nlohmann::json reactionData = nlohmann::json::parse(reactionInput);
  reactionInput.close();
  reactionData["BreakthroughIntegrator"] = "CVODE";
  reactionData["CVODELinearSolver"] = "KLU";
  reactionData.erase("TimeStep");
  reactionData.erase("NumberOfInitTimeSteps");
  std::ofstream(reactionPath) << reactionData;
  try
  {
    static_cast<void>(InputReader(reactionPath.string()));
    ADD_FAILURE() << "KLU with a reaction was accepted";
  }
  catch (const std::runtime_error& error)
  {
    EXPECT_NE(std::string(error.what()).find("CVODELinearSolver KLU"), std::string::npos) << error.what();
  }
}

TEST(ExampleInputReader, FittingColumnsAreOneBasedAndDefaultToOneTwoThree)
{
  std::ifstream input(examplePath("examples/BEA-alkanes-C7/fitting/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();
  data.erase("ColumnPressure");
  data.erase("ColumnLoading");
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_fitting_columns.json";

  std::ofstream(path) << data;
  const InputReader reader(path.string());
  EXPECT_EQ(reader.columnPressure, 1U);
  EXPECT_EQ(reader.columnLoading, 2U);
  EXPECT_EQ(reader.columnError, 3U);
  const Fitting fitting(reader);
  EXPECT_EQ(fitting.columnPressure, 0U);
  EXPECT_EQ(fitting.columnLoading, 1U);
  EXPECT_EQ(fitting.columnError, 2U);

  for (int column : {0, -1})
  {
    data["ColumnPressure"] = column;
    std::ofstream(path) << data;
    EXPECT_THROW(InputReader{path.string()}, std::runtime_error);
  }
}

TEST(ExampleInputReader, RejectsNegativeCountsAllZeroFeedAndMissingWallProperties)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_input_validation.json";
  const auto expectRejected = [&path](const nlohmann::json& data, const std::string& expectedMessage)
  {
    std::ofstream(path) << data;
    EXPECT_THROW(
        {
          try
          {
            static_cast<void>(InputReader(path.string()));
          }
          catch (const std::runtime_error& error)
          {
            EXPECT_NE(std::string(error.what()).find(expectedMessage), std::string::npos) << error.what();
            throw;
          }
        },
        std::runtime_error);
  };

  std::ifstream input(examplePath("examples/BEA-alkanes-C7/breakthrough/simulation.json"));
  const nlohmann::json breakthrough = nlohmann::json::parse(input);
  input.close();

  nlohmann::json data = breakthrough;
  data["NumberOfGridPoints"] = -1;
  expectRejected(data, "non-negative integer");

  data = breakthrough;
  for (nlohmann::json& component : data["Components"]) component["GasPhaseMolFraction"] = 0.0;
  expectRejected(data, "must not be zero");

  writeReactionInput(path);
  std::ifstream energyInput(path);
  const nlohmann::json energyBalance = nlohmann::json::parse(energyInput);
  energyInput.close();
  EXPECT_NO_THROW(static_cast<void>(InputReader(path.string())));

  data = energyBalance;
  data.erase("wallDensity");
  expectRejected(data, "wallDensity");

  data = energyBalance;
  data["heatCapacityWall"] = 0.0;
  expectRejected(data, "heatCapacityWall");
}

TEST(SwingAdsorptionInput, ParsesStructuredPhasesAndBuildsSubStages)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_swing_structured_test.json";
  writeGeneralChemisorptionInput(path, false);

  std::ifstream input(path);
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();

  data["SimulationType"] = "SwingAdsorption";
  data.erase("InletPressure");
  data.erase("SimulationTime");
  data["SwingAdsorptionPhases"] = nlohmann::json::array({
      {{"Name", "Adsorption"}, {"Temperature", 310.0}, {"InletPressure", 200000.0}, {"Duration", 0.03}},
      {{"Name", "Depressurization"}, {"InletPressure", 50000.0}, {"Duration", 0.02}},
  });

  std::ofstream output(path);
  output << data;
  output.close();

  InputReader reader(path.string());
  EXPECT_EQ(reader.simulationType, InputReader::SimulationType::SwingAdsorption);
  EXPECT_FALSE(reader.autoSimulationTime);
  EXPECT_DOUBLE_EQ(reader.simulationTime, 0.05);
  EXPECT_DOUBLE_EQ(reader.inletPressure, 200000.0);

  ASSERT_EQ(reader.swingAdsorptionPhases.size(), 2U);
  EXPECT_EQ(reader.swingAdsorptionPhases[0].name, "Adsorption");
  ASSERT_TRUE(reader.swingAdsorptionPhases[0].temperature.has_value());
  EXPECT_DOUBLE_EQ(*reader.swingAdsorptionPhases[0].temperature, 310.0);
  ASSERT_TRUE(reader.swingAdsorptionPhases[0].inletPressure.has_value());
  EXPECT_DOUBLE_EQ(*reader.swingAdsorptionPhases[0].inletPressure, 200000.0);
  EXPECT_DOUBLE_EQ(reader.swingAdsorptionPhases[0].duration, 0.03);
  EXPECT_FALSE(reader.swingAdsorptionPhases[1].temperature.has_value());
  ASSERT_TRUE(reader.swingAdsorptionPhases[1].inletPressure.has_value());
  EXPECT_DOUBLE_EQ(*reader.swingAdsorptionPhases[1].inletPressure, 50000.0);

  SwingAdsorption swing(reader);
  ASSERT_EQ(swing.subStages.size(), 2U);
  EXPECT_EQ(swing.subStages[0].name, "Adsorption");
  EXPECT_DOUBLE_EQ(swing.subStages[0].temperature, 310.0);
  EXPECT_DOUBLE_EQ(swing.subStages[0].pressure, 200000.0);
  EXPECT_DOUBLE_EQ(swing.subStages[0].duration, 0.03);
  EXPECT_EQ(swing.subStages[1].name, "Depressurization");
  EXPECT_DOUBLE_EQ(swing.subStages[1].temperature, reader.temperature);
  EXPECT_DOUBLE_EQ(swing.subStages[1].pressure, 50000.0);
  EXPECT_DOUBLE_EQ(swing.subStages[1].duration, 0.02);
}

TEST(SwingAdsorptionInput, LoadsPsaAndTsaExamples)
{
  InputReader psaReader(examplePath("examples/BEA-alkanes-C7/psa/simulation.json"));
  EXPECT_EQ(psaReader.simulationType, InputReader::SimulationType::SwingAdsorption);
  ASSERT_EQ(psaReader.swingAdsorptionPhases.size(), 2U);
  EXPECT_EQ(psaReader.swingAdsorptionPhases[0].name, "Adsorption");
  EXPECT_EQ(psaReader.swingAdsorptionPhases[1].name, "Blowdown");
  ASSERT_TRUE(psaReader.swingAdsorptionPhases[1].inletPressure.has_value());
  EXPECT_DOUBLE_EQ(*psaReader.swingAdsorptionPhases[1].inletPressure, 1000.0);

  InputReader tsaReader(examplePath("examples/BEA-alkanes-C7/tsa/simulation.json"));
  EXPECT_EQ(tsaReader.simulationType, InputReader::SimulationType::SwingAdsorption);
  ASSERT_EQ(tsaReader.swingAdsorptionPhases.size(), 2U);
  EXPECT_EQ(tsaReader.swingAdsorptionPhases[1].name, "Thermal regeneration");
  ASSERT_TRUE(tsaReader.swingAdsorptionPhases[1].temperature.has_value());
  EXPECT_DOUBLE_EQ(*tsaReader.swingAdsorptionPhases[1].temperature, 673.0);
}

TEST(GeometryInput, LoadsExplicitPackedBedGeometry)
{
  InputReader reader(examplePath("examples/CoBDP-alkanes-C6/breakthrough/simulation.json"));
  const Geometry& shape = reader.geometry;

  EXPECT_EQ(shape.kind, GeometryKind::PackedBed);
  EXPECT_DOUBLE_EQ(shape.voidFraction, reader.columnVoidFraction);
  EXPECT_DOUBLE_EQ(shape.solidToFluidVolumeRatio, 1.5);
  EXPECT_DOUBLE_EQ(shape.contactAreas.solidFluidPerSolidVolume, 6000.0);
  EXPECT_DOUBLE_EQ(shape.contactAreas.fluidSolidPerFluidVolume, 9000.0);
  EXPECT_DOUBLE_EQ(shape.pressureDrop.viscousCoefficient,
                   150.0 * shape.solidToFluidVolumeRatio * shape.solidToFluidVolumeRatio /
                       (reader.particleDiameter * reader.particleDiameter));
  EXPECT_DOUBLE_EQ(shape.pressureDrop.inertialCoefficient,
                   1.75 * shape.solidToFluidVolumeRatio / reader.particleDiameter);

  Column column(reader);
  EXPECT_EQ(column.geometries.front().kind, GeometryKind::PackedBed);
}

TEST(PressureDropLaw, SolvesSignedDarcyForchheimerVelocity)
{
  const PressureDropLaw law{2.0, 3.0};
  const double viscosity = 0.5;
  const double density = 2.0;
  const double pressureGradient = -7.0;

  const double velocity = law.velocity(viscosity, density, pressureGradient);
  EXPECT_GT(velocity, 0.0);
  EXPECT_NEAR(law.gradient(viscosity, density, velocity), -pressureGradient, 1.0e-12);

  const double reverseVelocity = law.velocity(viscosity, density, -pressureGradient);
  EXPECT_NEAR(reverseVelocity, -velocity, 1.0e-12);
  EXPECT_NEAR(law.gradient(viscosity, density, reverseVelocity), pressureGradient, 1.0e-12);
}

TEST(PressureDropLaw, MonolithDarcyVelocityUsesHydraulicPermeability)
{
  MonolithSpec specification;
  specification.channelShape = ChannelShape::Square;
  specification.internalChannelDimension = 1.0e-3;
  specification.outerDiameter = 1.0e-2;
  specification.numberOfChannels = 10;
  const Geometry geometry = makeGeometry(specification);

  const double viscosity = 1.8e-5;
  const double pressureGradient = -576.0;
  EXPECT_NEAR(geometry.pressureDrop.velocity(viscosity, 0.0, pressureGradient), 1.0, 1.0e-12);
}

TEST(GeometryInput, RequiresGeometryForBreakthrough)
{
  std::ifstream input(examplePath("examples/CoBDP-alkanes-C6/breakthrough/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(input);
  data.erase("Geometry");
  input.close();

  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_missing_geometry_test.json";
  std::ofstream output(path);
  output << data;
  output.close();

  EXPECT_THROW(
      {
        try
        {
          static_cast<void>(InputReader(path.string()));
        }
        catch (const std::runtime_error& error)
        {
          EXPECT_NE(std::string(error.what()).find("Geometry is required"), std::string::npos);
          throw;
        }
      },
      std::runtime_error);
}

TEST(GeometryInput, ParsesMonolithSubJsonAndPrecomputesChannelTerms)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_monolith_geometry_test.json";
  writeGeneralChemisorptionInput(path, false);

  std::ifstream input(path);
  nlohmann::json data = nlohmann::json::parse(input);
  data["Geometry"] = {
      {"Type", "Monolith"},      {"ChannelShape", "square"}, {"InternalChannelDimension", 1.0e-3},
      {"OuterDiameter", 1.0e-2}, {"NumberOfChannels", 10},   {"WashcoatThickness", 1.0e-4},
      {"ForchheimerCoefficient", 12.5},
  };
  input.close();

  std::ofstream output(path);
  output << data;
  output.close();

  InputReader reader(path.string());
  const Geometry& shape = reader.geometry;
  const double outerArea = std::acos(-1.0) * 1.0e-2 * 1.0e-2 / 4.0;
  const double openArea = 10.0e-6;

  EXPECT_EQ(shape.kind, GeometryKind::Monolith);
  EXPECT_EQ(channelShapeName(shape.dimensions.channelShape), "square");
  EXPECT_EQ(shape.dimensions.numberOfChannels, 10U);
  EXPECT_DOUBLE_EQ(shape.dimensions.channelArea, 1.0e-6);
  EXPECT_DOUBLE_EQ(shape.dimensions.channelPerimeter, 4.0e-3);
  EXPECT_DOUBLE_EQ(shape.dimensions.hydraulicDiameter, 1.0e-3);
  EXPECT_NEAR(shape.voidFraction, openArea / outerArea, 1.0e-14);
  EXPECT_DOUBLE_EQ(shape.contactAreas.fluidSolidPerFluidVolume, 4000.0);
  EXPECT_DOUBLE_EQ(shape.solidToFluidVolumeRatio, 0.4);
  EXPECT_DOUBLE_EQ(shape.contactAreas.solidFluidPerSolidVolume, 10000.0);
  EXPECT_DOUBLE_EQ(shape.dimensions.poreDiffusionLength, 1.0e-4);
  EXPECT_DOUBLE_EQ(shape.pressureDrop.viscousCoefficient, 32.0 / 1.0e-6);
  EXPECT_DOUBLE_EQ(shape.pressureDrop.inertialCoefficient, 12.5);
  EXPECT_DOUBLE_EQ(reader.columnVoidFraction, shape.voidFraction);

  Column column(reader);
  column.initialize();
  EXPECT_EQ(column.geometries.front().kind, GeometryKind::Monolith);
}

TEST(GeometryInput, LoadsChemisorptionCo2N2MonolithExample)
{
  InputReader reader(examplePath("examples/Chemisorption-CO2-N2/monolith/simulation.json"));
  const Geometry& shape = reader.geometry;

  EXPECT_EQ(reader.simulationType, InputReader::SimulationType::Breakthrough);
  EXPECT_EQ(reader.displayName, "Chemisorption CO2/N2 monolith");
  EXPECT_EQ(shape.kind, GeometryKind::Monolith);
  EXPECT_EQ(channelShapeName(shape.dimensions.channelShape), "square");
  EXPECT_EQ(shape.dimensions.numberOfChannels, 10U);
  EXPECT_DOUBLE_EQ(shape.dimensions.channelArea, 1.0e-6);
  EXPECT_DOUBLE_EQ(shape.dimensions.channelPerimeter, 4.0e-3);
  EXPECT_DOUBLE_EQ(shape.dimensions.hydraulicDiameter, 1.0e-3);
  EXPECT_DOUBLE_EQ(shape.contactAreas.fluidSolidPerFluidVolume, 4000.0);
  EXPECT_DOUBLE_EQ(shape.solidToFluidVolumeRatio, 0.4);
  EXPECT_DOUBLE_EQ(shape.dimensions.poreDiffusionLength, 1.0e-4);
  EXPECT_DOUBLE_EQ(reader.columnVoidFraction, shape.voidFraction);

  ASSERT_EQ(reader.components.size(), 3U);
  EXPECT_EQ(reader.numberOfCarrierGases, 1U);
  EXPECT_EQ(reader.carrierGasComponent, 0U);
  EXPECT_EQ(reader.components[1].name, "CO2");
  EXPECT_EQ(reader.components[2].name, "N2");

  Column column(reader);
  column.initialize();
  EXPECT_EQ(column.geometries.front().kind, GeometryKind::Monolith);
}

TEST(ExampleMassBalance, RecomputesBeaColumnStateDerivatives)
{
  Column column = loadBeaBreakthroughColumn();
  const std::vector<double> savedConcentrationDot = toVector(column.concentrationDot);

  computeDerivatives(column);

  EXPECT_LE(maxAbsDifference(column.concentrationDot, savedConcentrationDot), 1e-10);

  for (size_t comp = 0; comp < column.numberOfComponents; ++comp)
  {
    EXPECT_DOUBLE_EQ(column.concentrationDot[comp], 0.0);
  }

  const size_t n = column.numberOfComponents;
  EXPECT_NEAR(column.concentrationDot[1 * n + 1], expectedMassDerivative(column, 1, 1), 1e-14);
  EXPECT_NEAR(column.concentrationDot[10 * n + 1], expectedMassDerivative(column, 10, 1), 1e-12);
  EXPECT_NEAR(column.concentrationDot[25 * n + 0], expectedMassDerivative(column, 25, 0), 1e-12);
  EXPECT_NEAR(column.concentrationDot[25 * n + 2], expectedMassDerivative(column, 25, 2), 1e-12);
  EXPECT_NEAR(column.concentrationDot[50 * n + 5], expectedMassDerivative(column, 50, 5), 1e-12);

  // Helium only convects here: v_i c_i - v_(i-1) c_(i-1) cancels to 3e-10 relative, so the last digits depend on which
  // product the compiler fuses into an FMA (4.44011296934e-04 or 4.44011297088e-04).
  EXPECT_NEAR(column.concentrationDot[25 * n + 0], 4.4401129693427775e-04, 1e-12);
  EXPECT_NEAR(column.concentrationDot[25 * n + 2], 1.9394951851919610e-03, 1e-14);
  EXPECT_NEAR(column.concentrationDot[50 * n + 5], 2.0346075380352105e-03, 1e-14);
}

TEST(ExampleMixturePrediction, RecomputesBeaBreakthroughEquilibriumLoadings)
{
  Column column = loadBeaBreakthroughColumn();
  const std::vector<double> savedEquilibriumAdsorption = column.equilibriumPhysisorption;

  computePhysisorptionEquilibriumLoadings(
      column.physisorptionMixtures, column.numberOfGridPoints, column.numberOfComponents, column.numberOfAdsorbents,
      column.fractionOfAdsorbent, column.hasAdsorbentOfType, column.maxIsothermTerms, column.iastPerformance,
      column.idealGasMolFractions, column.adsorbedMolFractions, column.numberOfMolecules, column.totalPressure,
      column.equilibriumPhysisorption, column.cachedPressure, column.cachedGrandPotential, column.moleFraction,
      column.gasTemperature, MixturePrediction::DrivingForceInput::MoleFraction, column.concentration, column.pH);

  EXPECT_LE(maxAbsDifference(column.equilibriumPhysisorption, savedEquilibriumAdsorption), 1e-10);

  const size_t n = column.numberOfComponents;
  EXPECT_DOUBLE_EQ(column.equilibriumPhysisorption[0], 0.0);
  EXPECT_NEAR(column.equilibriumPhysisorption[0 * n + 1], 0.070539163250446624, 1e-14);
  EXPECT_NEAR(column.equilibriumPhysisorption[10 * n + 2], 0.044465087898088139, 1e-14);
  EXPECT_NEAR(column.equilibriumPhysisorption[25 * n + 3], 0.027130378763624827, 1e-14);
  EXPECT_NEAR(column.equilibriumPhysisorption[50 * n + 5], 0.01358645524192777, 1e-14);
  EXPECT_NEAR(column.equilibriumPhysisorption[50 * n + 7], 0.0080228059270143568, 1e-14);
}

TEST(ChemisorptionGeneral, DefaultsToBulkConcentrationWithoutPoreSurfaceTransport)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_general_chem_direct_test.json";
  writeGeneralChemisorptionInput(path, false);

  InputReader reader(path.string());
  ASSERT_EQ(reader.components.size(), 2U);
  ASSERT_EQ(reader.components[1].chemisorption.numberOfSites, 1U);
  const Chemisorption& kinetics = reader.components[1].chemisorption.sites[0];
  EXPECT_EQ(kinetics.type, Chemisorption::Type::General);
  EXPECT_DOUBLE_EQ(kinetics.maximumLoading, 2.0);
  EXPECT_DOUBLE_EQ(kinetics.adsorptionRateCoefficient.value, 1.0e-4);
  EXPECT_FALSE(kinetics.usePoreSurfaceTransport);
  EXPECT_FALSE(reader.components[1].chemisorption.usesSurfacePoreTransport());

  Column column(reader);
  column.initialize();

  EXPECT_FALSE(column.surfacePoreTransportEnabled);
  EXPECT_EQ(column.stateSize(), (3 * column.numberOfComponents + 3) * (column.numberOfGridPoints + 1));
  EXPECT_TRUE(column.surfaceConcentration.empty());
  EXPECT_TRUE(column.poreConcentration.empty());

  computeDerivatives(column);
  const size_t adsorbateInlet = 1U;
  EXPECT_GT(column.chemisorptionDot[adsorbateInlet], 0.0);
  EXPECT_TRUE(column.poreConcentrationDot.empty());
  EXPECT_GT(column.bulkSpeciesSink[adsorbateInlet], 0.0);
}

TEST(ChemisorptionGeneral, InitializesSurfacePoreStateAndFilmSinkWhenEnabled)
{
  const std::filesystem::path path =
      testTemporaryDirectory() / "ruptura_general_chem_transport_test.json";
  writeGeneralChemisorptionInput(path, true);

  InputReader reader(path.string());
  ASSERT_EQ(reader.components.size(), 2U);
  ASSERT_EQ(reader.components[1].chemisorption.numberOfSites, 1U);
  EXPECT_TRUE(reader.components[1].chemisorption.sites[0].usePoreSurfaceTransport);
  EXPECT_TRUE(reader.components[1].chemisorption.usesSurfacePoreTransport());

  Column column(reader);
  column.initialize();

  EXPECT_TRUE(column.surfacePoreTransportEnabled);
  EXPECT_EQ(column.stateSize(), (5 * column.numberOfComponents + 3) * (column.numberOfGridPoints + 1));
  EXPECT_EQ(column.surfaceConcentration.size(), column.concentration.size());
  EXPECT_EQ(column.poreConcentration.size(), column.concentration.size());
  EXPECT_LE(maxAbsDifference(column.surfaceConcentration, toVector(column.concentration)), 0.0);
  EXPECT_LE(maxAbsDifference(column.poreConcentration, toVector(column.concentration)), 0.0);

  computeDerivatives(column);
  const size_t adsorbateInlet = 1U;
  EXPECT_GT(column.chemisorptionDot[adsorbateInlet], 0.0);
  // The pore reservoir holds the solid volume, so it loses rho_p per unit chemisorbed loading.
  const double poreLoadingConversion = column.particleDensities.front();
  EXPECT_NEAR(column.poreConcentrationDot[adsorbateInlet],
              -poreLoadingConversion * column.chemisorptionDot[adsorbateInlet], 1.0e-12);
  EXPECT_NEAR(column.bulkSpeciesSink[adsorbateInlet], 0.0, 1.0e-12);

  column.surfaceConcentration[adsorbateInlet] = 0.5 * column.concentration[adsorbateInlet];
  computeBulkSpeciesSink(
      column.physisorptionMixtures, column.numberOfGridPoints, column.numberOfComponents, column.numberOfAdsorbents,
      column.maxChemisorptionSites, column.geometries, column.fractionOfAdsorbent, column.loadingPrefactor,
      column.concentration, column.physisorptionDot, column.chemisorptionDot, column.surfaceConcentration,
      column.bulkSpeciesSink, column.reactionPhysisorptionSource, column.reactionChemisorptionSource);
  EXPECT_GT(column.bulkSpeciesSink[adsorbateInlet], 0.0);
}

TEST(TemperatureLaw, EvaluatesEachLawWithAndWithoutReferenceTemperature)
{
  using Law = TemperatureLaw::Type;
  constexpr double value = 2.5;
  constexpr double temperature = 350.0;
  constexpr double referenceTemperature = 300.0;
  const double inverseDifference = 1.0 / temperature - 1.0 / referenceTemperature;

  EXPECT_DOUBLE_EQ(TemperatureLaw(value)(temperature), value);
  EXPECT_NEAR(TemperatureLaw(Law::VantHoff, value, 12000.0, referenceTemperature)(temperature),
              value * std::exp(12000.0 / R * inverseDifference), 1.0e-14);
  EXPECT_NEAR(TemperatureLaw(Law::VantHoff, value, 12000.0)(temperature),
              value * std::exp(12000.0 / (R * temperature)), 1.0e-14 * value * std::exp(12000.0 / (R * temperature)));
  EXPECT_NEAR(TemperatureLaw(Law::Arrhenius, value, 12000.0, referenceTemperature)(temperature),
              value * std::exp(-12000.0 / R * inverseDifference), 1.0e-14);
  EXPECT_NEAR(TemperatureLaw(Law::Arrhenius, value, 12000.0)(temperature),
              value * std::exp(-12000.0 / (R * temperature)), 1.0e-14 * value * std::exp(-12000.0 / (R * temperature)));
  EXPECT_NEAR(TemperatureLaw(Law::Exponential, value, 0.4, referenceTemperature)(temperature),
              value * std::exp(0.4 * (1.0 - temperature / referenceTemperature)), 1.0e-14);
  EXPECT_NEAR(TemperatureLaw(Law::Linear, value, -0.01, referenceTemperature)(temperature),
              value - 0.01 * (temperature - referenceTemperature), 1.0e-14);
  EXPECT_NEAR(TemperatureLaw(Law::Inverse, value, 0.3, referenceTemperature)(temperature),
              value + 0.3 * (1.0 - referenceTemperature / temperature), 1.0e-14);

  // Every law returns its value at the reference temperature.
  for (Law law : {Law::VantHoff, Law::Arrhenius, Law::Exponential, Law::Linear, Law::Inverse})
  {
    EXPECT_DOUBLE_EQ(TemperatureLaw(law, value, 0.7, referenceTemperature)(referenceTemperature), value);
  }

  EXPECT_EQ(TemperatureLaw::fromName("vanthoff"), Law::VantHoff);
  EXPECT_FALSE(TemperatureLaw::fromName("Polynomial").has_value());
  EXPECT_EQ(TemperatureLaw::describeMask(TemperatureLaw::mask(Law::Linear) | TemperatureLaw::mask(Law::Inverse)),
            "Linear or Inverse");
}

TEST(ChemisorptionRate, GeneralAndElovichUseUnifiedRate)
{
  Chemisorption general;
  general.type = Chemisorption::Type::General;
  general.maximumLoading = 3.0;
  general.adsorptionRateCoefficient = 2.0;
  general.desorptionRateCoefficient = 0.5;
  general.poreConcentrationOrder = 2;
  general.capacityOrder = 1;
  general.desorptionOrder = 1;
  EXPECT_DOUBLE_EQ(general.rate(3.0, 1.0, 4.0, 300.0), 63.5);

  Chemisorption elovich;
  elovich.type = Chemisorption::Type::Elovich;
  elovich.elovichAlpha = 2.0;
  elovich.elovichBeta = 0.5;
  EXPECT_NEAR(elovich.rate(0.0, 4.0, 3.0), 6.0 * std::exp(-2.0), 1.0e-14);
}

TEST(ChemisorptionRate, AvramiMatchesDerivativeOfIntegratedModel)
{
  // The clock-free rate at the loading of q/q* = 1 - exp(-(k t)^n) is the time derivative of that curve (B-PHY-12).
  Chemisorption avrami;
  avrami.type = Chemisorption::Type::Avrami;
  constexpr double rateCoefficient = 3.92e-2;
  avrami.rateCoefficient = rateCoefficient;
  avrami.order = 1.46;

  constexpr double equilibriumLoading = 2.06;
  for (const double elapsedTime : {1.0, 25.0, 80.0})
  {
    const double exponent = std::pow(rateCoefficient * elapsedTime, avrami.order);
    const double loading = equilibriumLoading * (1.0 - std::exp(-exponent));
    const double expected = avrami.order * std::pow(rateCoefficient, avrami.order) *
                            std::pow(elapsedTime, avrami.order - 1.0) * (equilibriumLoading - loading);
    EXPECT_NEAR(avrami.rate(equilibriumLoading, loading), expected, 1.0e-12 * expected) << "t = " << elapsedTime;
  }

  // Release is linear driving force; n = 1 is first order on both sides.
  EXPECT_DOUBLE_EQ(avrami.rate(1.0, 1.5), -0.5 * rateCoefficient);
  avrami.order = 1.0;
  EXPECT_DOUBLE_EQ(avrami.rate(2.0, 0.5), 1.5 * rateCoefficient);
}

TEST(ChemisorptionRate, AvramiFromACleanSorbentFollowsTheShiftedAvramiCurve)
{
  // From q = 0 the floor of 1e-3 on the equivalent Avrami time k t starts the uptake for n > 1 and caps the rate for
  // n < 1. Past the floor the loading follows 1 - exp(-(k t)^n), moved in time by (1 - 1/n) 1e-3 / k.
  constexpr double rateCoefficient = 0.04;
  constexpr double equilibriumLoading = 2.0;
  for (const double order : {0.6, 1.46, 3.0})
  {
    Chemisorption avrami;
    avrami.type = Chemisorption::Type::Avrami;
    avrami.rateCoefficient = rateCoefficient;
    avrami.order = order;
    EXPECT_GT(avrami.rate(equilibriumLoading, 0.0), 0.0) << "n = " << order;

    const double shift = (1.0 - 1.0 / order) * 1.0e-3 / rateCoefficient;
    const double timeStep = 1.0e-4 / rateCoefficient;
    const auto rate = [&](double loading) { return avrami.rate(equilibriumLoading, loading); };
    double loading = 0.0;
    double maximumDeviation = 0.0;
    for (size_t step = 1; step <= 40000; ++step)
    {
      const double k1 = rate(loading);
      const double k2 = rate(loading + 0.5 * timeStep * k1);
      const double k3 = rate(loading + 0.5 * timeStep * k2);
      const double k4 = rate(loading + timeStep * k3);
      loading += timeStep / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
      const double time = static_cast<double>(step) * timeStep;
      if (rateCoefficient * time < 1.0e-2) continue;
      const double expected =
          equilibriumLoading * (1.0 - std::exp(-std::pow(rateCoefficient * (time + shift), order)));
      maximumDeviation = std::max(maximumDeviation, std::abs(loading - expected));
    }
    EXPECT_LT(maximumDeviation, 1.0e-6 * equilibriumLoading) << "n = " << order;
  }
}

TEST(ChemisorptionRate, PseudoNthIsSignPreservingAndDesorbsAboveEquilibrium)
{
  Chemisorption site;
  site.type = Chemisorption::Type::PseudoNth;
  site.rateCoefficient = 0.05;
  site.order = 1.5;

  EXPECT_NEAR(site.rate(2.0, 1.75, 0.0, 298.15), 0.05 * std::pow(0.25, 1.5), 1.0e-15);
  EXPECT_NEAR(site.rate(1.75, 2.0, 0.0, 298.15), -0.05 * std::pow(0.25, 1.5), 1.0e-15);

  site.order = 0.5;
  EXPECT_DOUBLE_EQ(site.rate(1.0, 1.0, 0.0, 298.15), 0.0);

  // The release (q > q*) with a coefficient and an order of its own; the uptake keeps k and n.
  site.releaseRateCoefficient = 0.2;
  site.releaseOrder = 2.0;
  EXPECT_NEAR(site.rate(2.0, 1.75, 0.0, 298.15), 0.05 * std::pow(0.25, 0.5), 1.0e-15);
  EXPECT_NEAR(site.rate(1.75, 2.0, 0.0, 298.15), -0.2 * std::pow(0.25, 2.0), 1.0e-15);
}

TEST(ReactionsInput, ParsesGeneralPowerLawReaction)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_parse.json";
  writeReactionInput(path);

  InputReader reader(path.string());
  ASSERT_EQ(reader.reactions.size(), 1U);
  const Reaction& reaction = reader.reactions[0];
  EXPECT_EQ(reaction.phase, Reaction::Phase::Physisorbed);
  EXPECT_EQ(reaction.style, Reaction::Style::GeneralPowerLaw);
  EXPECT_EQ(reaction.reactants, std::vector<size_t>{1});
  EXPECT_EQ(reaction.products, std::vector<size_t>{2});
  EXPECT_DOUBLE_EQ(reaction.reactantStoichiometry[0], 1.0);
  EXPECT_DOUBLE_EQ(reaction.productStoichiometry[0], 1.0);
  EXPECT_DOUBLE_EQ(reaction.forwardRateCoefficient.value, 1.0);
  EXPECT_TRUE(reaction.forwardRateCoefficient.isConstant());
  EXPECT_DOUBLE_EQ(reaction.equilibriumConstant.value, 1.0e9);
  // The VantHoff law of K without Energy takes the HeatOfReaction: K(T) = 1e9 exp(1000/(R T)).
  EXPECT_EQ(reaction.equilibriumConstant.type, TemperatureLaw::Type::VantHoff);
  EXPECT_TRUE(reaction.equilibriumConstant.energyInherited);
  EXPECT_DOUBLE_EQ(reaction.equilibriumConstant.coefficient, 1000.0);
  EXPECT_DOUBLE_EQ(reaction.heatOfReaction, 1000.0);
  EXPECT_NEAR(reaction.equilibriumConstantAt(400.0), 1.0e9 * std::exp(1000.0 / (R * 400.0)), 1.0e-5);
}

TEST(ReactionsInput, ParsesParticipantNamesAsComponentIndices)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_names.json";
  writeReactionInput(path, "Physisorbed", "GeneralPowerLaw", true, R"json(["A"])json", R"json(["B"])json");

  InputReader reader(path.string());
  ASSERT_EQ(reader.reactions.size(), 1U);
  const Reaction& reaction = reader.reactions[0];
  EXPECT_EQ(reaction.reactants, std::vector<size_t>{1});
  EXPECT_EQ(reaction.products, std::vector<size_t>{2});
}

TEST(ReactionsAdsorbed, AddsAdsorbedSourcesWithoutBulkTransferAndLimitsQmax)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_adsorbed.json";
  writeReactionInput(path);

  InputReader reader(path.string());
  Column column(reader);
  column.initialize();

  const size_t reactant = 1U;
  const size_t product = 2U;
  column.physisorption[reactant] = 0.4;
  column.physisorption[product] = 0.0;

  computeDerivatives(column);
  EXPECT_LT(column.physisorptionDot[reactant], 0.0);
  EXPECT_GT(column.physisorptionDot[product], 0.0);
  EXPECT_NEAR(column.physisorptionDot[reactant], -column.physisorptionDot[product], 1.0e-12);
  EXPECT_NEAR(column.reactionPhysisorptionSource[reactant], column.physisorptionDot[reactant], 1.0e-12);
  EXPECT_NEAR(column.reactionPhysisorptionSource[product], column.physisorptionDot[product], 1.0e-12);
  EXPECT_NEAR(column.bulkSpeciesSink[reactant], 0.0, 1.0e-12);
  EXPECT_NEAR(column.bulkSpeciesSink[product], 0.0, 1.0e-12);

  EXPECT_NEAR(column.solidTemperatureDot[0], column.reactionHeat[0] / column.heatCapacitySolid, 1.0e-12);
  EXPECT_GT(column.solidTemperatureDot[0], 0.0);

  column.physisorption[product] = 1.0;
  computeDerivatives(column);
  EXPECT_NEAR(column.reactionPhysisorptionSource[reactant], 0.0, 1.0e-12);
  EXPECT_NEAR(column.reactionPhysisorptionSource[product], 0.0, 1.0e-12);
}

TEST(ReactionsPore, LangmuirHinshelwoodRequiresAndUsesPoreConcentration)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_lh_pore.json";
  writeReactionInput(path, "PoreConcentration", "LangmuirHinshelwood", false, "[1]", "[2]",
                     R"json({"A": 1.0, "B": 1.0})json");

  InputReader reader(path.string());
  ASSERT_EQ(reader.reactions.size(), 1U);
  EXPECT_TRUE(reactionsRequirePoreConcentration(reader.reactions));

  Column column(reader);
  column.initialize();
  EXPECT_TRUE(column.surfacePoreTransportEnabled);
  EXPECT_EQ(column.poreConcentration.size(), column.concentration.size());

  computeDerivatives(column);
  const size_t reactant = 1U;
  const size_t product = 2U;
  EXPECT_LT(column.poreConcentrationDot[reactant], 0.0);
  EXPECT_GT(column.poreConcentrationDot[product], 0.0);
  EXPECT_LT(column.reactionPoreConcentrationSource[reactant], 0.0);
  EXPECT_GT(column.reactionPoreConcentrationSource[product], 0.0);
  EXPECT_NEAR(column.bulkSpeciesSink[reactant], 0.0, 1.0e-12);
  EXPECT_NEAR(column.bulkSpeciesSink[product], 0.0, 1.0e-12);
}

TEST(ReactionsPore, ReleasesItsHeatPerSolidMass)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_pore_heat.json";
  writeReactionInput(path, "PoreConcentration");

  InputReader reader(path.string());
  Column column(reader);
  column.initialize();
  computeDerivatives(column);

  // The rate (B source) is per solid volume, the heat per kg of solid: Q r over the particle density (B-PHY-11).
  const double rate = column.reactionPoreConcentrationSource[2U];
  ASSERT_GT(rate, 0.0);
  const double heat = 1000.0 * rate / 1000.0;
  EXPECT_NEAR(column.reactionHeat[0], heat, 1.0e-12 * heat);
}

TEST(ReactionsPore, RejectsASiteBeyondThePoreReservoir)
{
  // Without chemisorption sites the pore reservoir has site 0 only; the reader rejects site 1 (R-GEN-4), which the
  // right-hand side used to find on its first evaluation.
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_lh_pore_site.json";
  writeReactionInput(path, "PoreConcentration", "LangmuirHinshelwood", false, "[1]", "[2]",
                     R"json({"A": 1.0, "B": 1.0})json");
  nlohmann::json data;
  {
    std::ifstream input(path);
    data = nlohmann::json::parse(input);
  }
  data["Reactions"][0]["Site"] = 1;
  std::ofstream(path) << data.dump(2);

  EXPECT_THROW(
      {
        try
        {
          static_cast<void>(InputReader(path.string()));
        }
        catch (const std::runtime_error& error)
        {
          EXPECT_NE(std::string(error.what()).find("PoreConcentration reaction 0 uses Site 1"), std::string::npos)
              << error.what();
          throw;
        }
      },
      std::runtime_error);
}

TEST(ReactionsAutoStop, RequiresSlowlyChangingPhaseStates)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_auto_stop.json";
  writeReactionInput(path);

  InputReader reader(path.string());
  Column column(reader);
  column.initialize();

  const size_t reactant = 1U;
  const size_t product = 2U;
  column.physisorption[reactant] = 0.4;
  computeDerivatives(column);
  EXPECT_FALSE(reactionAutoStopReached(column));

  column.physisorption[product] = 1.0;
  computeDerivatives(column);
  EXPECT_TRUE(reactionAutoStopReached(column));

  // 1e-4 max(1, |x|) per second is the bound: just above it the state is still changing.
  column.physisorptionDot[reactant] = 1.1e-4;
  EXPECT_FALSE(reactionAutoStopReached(column));

  // A reaction source alone does not stop the auto-stop: a catalytic column at steady state keeps reacting.
  computeDerivatives(column);
  column.reactionPhysisorptionSource[reactant] = 1.0;
  EXPECT_TRUE(reactionAutoStopReached(column));
}

TEST(ReactionsAutoStop, BreakthroughSchedulesAutoStopForStableReactionState)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_auto_stop_rk3.json";
  writeReactionInput(path);

  InputReader reader(path.string());
  reader.autoSimulationTime = true;
  reader.writeInterval = reader.timeStep;  // one RK3 step per output

  WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_reaction_auto_stop_rk3");
  Breakthrough breakthrough(reader);
  breakthrough.column.physisorption[2U] = 1.0;

  EXPECT_FALSE(breakthrough.advanceToNextOutput());
  EXPECT_FALSE(breakthrough.autoSimulationTime);
  // 10% longer than the first output, rounded up to whole outputs: two outputs.
  EXPECT_DOUBLE_EQ(breakthrough.simulationTime, 2.0 * reader.writeInterval);
  EXPECT_TRUE(breakthrough.advanceToNextOutput());
  EXPECT_DOUBLE_EQ(breakthrough.time, 2.0 * reader.writeInterval);
}

TEST(ReactionsInput, RejectsLHOnAdsorbedPhases)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_lh_bad_phase.json";
  writeReactionInput(path, "Physisorbed", "LangmuirHinshelwood", false);

  EXPECT_THROW(
      {
        try
        {
          static_cast<void>(InputReader(path.string()));
        }
        catch (const std::runtime_error& error)
        {
          EXPECT_NE(std::string(error.what()).find("LH/LHHW"), std::string::npos);
          throw;
        }
      },
      std::runtime_error);
}

TEST(ReactionsRate, LangmuirHinshelwoodUsesCompetitiveCoveragesOfEachComponent)
{
  // 0 + 1 -> 2; component 3 adsorbs without taking part in the reaction.
  Reaction reaction;
  reaction.phase = Reaction::Phase::BulkConcentration;
  reaction.style = Reaction::Style::LangmuirHinshelwood;
  reaction.reactants = {0, 1};
  reaction.products = {2};
  reaction.forwardOrders = {1.0, 0.5};
  reaction.backwardOrders = {1.0};
  reaction.forwardRateCoefficient = 2.0;
  reaction.equilibriumConstant = 4.0;
  reaction.adsorptionConstants = {TemperatureLaw(TemperatureLaw::Type::VantHoff, 0.5, 1000.0), 2.0, 1.0, 3.0};
  const std::vector<double> concentration{1.0, 0.25, 0.5, 2.0};
  const double temperature = 400.0;
  std::vector<double> coverage(concentration.size());

  // theta_j = K_j c_j / (1 + sum_i K_i c_i), with K_0 = 0.5 exp(1000/(R T)).
  const double adsorptionConstant = 0.5 * std::exp(1000.0 / (R * temperature));
  const double denominator = 1.0 + adsorptionConstant * 1.0 + 2.0 * 0.25 + 1.0 * 0.5 + 3.0 * 2.0;
  const double forward = 2.0 * (adsorptionConstant / denominator) * std::sqrt(0.5 / denominator);
  const double backward = 2.0 / 4.0 * (0.5 / denominator);

  // LH is irreversible; LHHW subtracts k- theta_2 with k- = k+/K.
  EXPECT_NEAR(reaction.rate(concentration, temperature, coverage), forward, 1.0e-15);
  reaction.style = Reaction::Style::LangmuirHinshelwoodHougenWatson;
  EXPECT_NEAR(reaction.rate(concentration, temperature, coverage), forward - backward, 1.0e-15);

  // Component 3 occupies sites: without its adsorption the rate rises.
  reaction.adsorptionConstants[3] = 0.0;
  EXPECT_GT(reaction.rate(concentration, temperature, coverage), forward - backward);
}

TEST(ReactionsInput, ParsesAdsorptionConstantsByComponentName)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_lhhw_bulk.json";
  writeReactionInput(path, "BulkConcentration", "LangmuirHinshelwoodHougenWatson", false, "[1]", "[2]",
                     R"json({"A": 1.0e-3, "b": {"Value": 2.0e-4, "Law": "VantHoff", "Energy": 5000.0}})json");

  InputReader reader(path.string());
  ASSERT_EQ(reader.reactions.size(), 1U);
  const Reaction& reaction = reader.reactions[0];
  EXPECT_EQ(reaction.phase, Reaction::Phase::BulkConcentration);
  ASSERT_EQ(reaction.adsorptionConstants.size(), 3U);
  EXPECT_DOUBLE_EQ(reaction.adsorptionConstants[0].value, 0.0);  // the carrier is not named, so it does not adsorb
  EXPECT_DOUBLE_EQ(reaction.adsorptionConstants[1].value, 1.0e-3);
  EXPECT_TRUE(reaction.adsorptionConstants[1].isConstant());
  EXPECT_EQ(reaction.adsorptionConstants[2].type, TemperatureLaw::Type::VantHoff);
  EXPECT_NEAR(reaction.adsorptionConstants[2](400.0), 2.0e-4 * std::exp(5000.0 / (R * 400.0)), 1.0e-15);
}

TEST(ReactionsInput, RejectsInvalidAdsorptionConstants)
{
  // Style, AdsorptionConstants ("" leaves the key out), and part of the expected error.
  const std::vector<std::array<std::string, 3>> cases{
      {"LangmuirHinshelwood", "", "need AdsorptionConstants"},
      {"LangmuirHinshelwood", R"json({"B": 1.0})json", "reactant 'A'"},
      {"LangmuirHinshelwood", R"json({"A": -1.0})json", "non-negative"},
      {"LangmuirHinshelwood", R"json({"A": 1.0, "C": 1.0})json", "'C'"},
      {"LangmuirHinshelwood", R"json({"A": 1.0, "a": 2.0})json", "appears twice"},
      {"GeneralPowerLaw", R"json({"A": 1.0})json", "only to LH/LHHW"}};
  for (const auto& [style, constants, message] : cases)
  {
    SCOPED_TRACE(style + " " + constants);
    const std::filesystem::path path = testTemporaryDirectory() / "ruptura_reaction_bad_adsorption_constants.json";
    writeReactionInput(path, "PoreConcentration", style, false, "[1]", "[2]", constants);
    EXPECT_THROW(
        {
          try
          {
            static_cast<void>(InputReader(path.string()));
          }
          catch (const std::runtime_error& error)
          {
            EXPECT_NE(std::string(error.what()).find(message), std::string::npos) << error.what();
            throw;
          }
        },
        std::runtime_error);
  }
}

TEST(ChemisorptionInput, RejectsFractionalGeneralOrders)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_fractional_chem_order.json";
  writeGeneralChemisorptionInput(path, false, "1.5");

  EXPECT_THROW(
      {
        try
        {
          static_cast<void>(InputReader(path.string()));
        }
        catch (const std::runtime_error& error)
        {
          EXPECT_NE(std::string(error.what()).find("non-negative integer"), std::string::npos);
          throw;
        }
      },
      std::runtime_error);
}

TEST(ChemisorptionInput, AcceptsFractionalAvramiOrder)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_fractional_avrami_order.json";
  writeGeneralChemisorptionInput(path, false);

  std::ifstream input(path);
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();

  auto& site = data["Components"][1]["ChemisorptionSites"][0];
  site["RateEquation"] = "Avrami";
  site["RateEquationParameters"] = {{"RateCoefficient", 3.92e-2}, {"Order", 1.46}};

  std::ofstream output(path);
  output << data;
  output.close();

  InputReader reader(path.string());
  ASSERT_EQ(reader.components[1].chemisorption.numberOfSites, 1U);
  EXPECT_EQ(reader.components[1].chemisorption.sites[0].type, Chemisorption::Type::Avrami);
  EXPECT_DOUBLE_EQ(reader.components[1].chemisorption.sites[0].order, 1.46);
}

TEST(ComponentsInput, RejectsAnObjectOfComponents)
{
  // The list order sets the component indices; a JSON object has none once parsed (B-IO-10).
  const std::filesystem::path validPath = testTemporaryDirectory() / "ruptura_components_list.json";
  writeGeneralChemisorptionInput(validPath, false);
  std::ifstream input(validPath);
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();
  nlohmann::json byName = nlohmann::json::object();
  for (const nlohmann::json& component : data["Components"]) byName[component["Name"].get<std::string>()] = component;
  data["Components"] = byName;

  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_components_object.json";
  std::ofstream(path) << data;
  try
  {
    static_cast<void>(InputReader(path.string()));
    FAIL() << "an object of components was accepted";
  }
  catch (const std::runtime_error& error)
  {
    EXPECT_NE(std::string(error.what()).find("'Components' must be a list"), std::string::npos) << error.what();
  }
}

TEST(ChemisorptionInput, RequiresExactlyTheParametersForTheSelectedModel)
{
  const std::filesystem::path validPath = testTemporaryDirectory() / "ruptura_strict_chem_valid.json";
  writeGeneralChemisorptionInput(validPath, false);

  std::ifstream input(validPath);
  const nlohmann::json valid = nlohmann::json::parse(input);
  input.close();

  auto expectRejected = [&](nlohmann::json data, const std::string& suffix, const std::string& expectedMessage)
  {
    const std::filesystem::path path =
        testTemporaryDirectory() / ("ruptura_strict_chem_" + suffix + ".json");
    std::ofstream output(path);
    output << data;
    output.close();

    EXPECT_THROW(
        {
          try
          {
            static_cast<void>(InputReader(path.string()));
          }
          catch (const std::runtime_error& error)
          {
            EXPECT_NE(std::string(error.what()).find(expectedMessage), std::string::npos);
            throw;
          }
        },
        std::runtime_error);
  };

  nlohmann::json missing = valid;
  missing["Components"][1]["ChemisorptionSites"][0]["RateEquationParameters"].erase("CapacityOrder");
  expectRejected(std::move(missing), "missing", "required key 'CapacityOrder'");

  nlohmann::json extra = valid;
  extra["Components"][1]["ChemisorptionSites"][0]["RateEquationParameters"]["Alpha"] = 1.0;
  expectRejected(std::move(extra), "extra", "unknown input key 'Alpha'");

  nlohmann::json oldAlias = valid;
  auto& oldAliasParameters = oldAlias["Components"][1]["ChemisorptionSites"][0]["RateEquationParameters"];
  oldAliasParameters["Ea_ka"] = 0.0;
  expectRejected(std::move(oldAlias), "old_alias", "unknown input key 'Ea_ka'");

  // Rate parameters are case-insensitive like every key (R-IO-1), and two keys that differ only in case are rejected.
  nlohmann::json lowerCase = valid;
  auto& lowerCaseParameters = lowerCase["Components"][1]["ChemisorptionSites"][0]["RateEquationParameters"];
  lowerCaseParameters["capacityorder"] = lowerCaseParameters["CapacityOrder"];
  lowerCaseParameters.erase("CapacityOrder");
  const std::filesystem::path lowerCasePath = testTemporaryDirectory() / "ruptura_strict_chem_lower_case.json";
  {
    std::ofstream output(lowerCasePath);
    output << lowerCase;
  }
  EXPECT_NO_THROW(static_cast<void>(InputReader(lowerCasePath.string())));

  nlohmann::json caseDuplicate = valid;
  auto& caseDuplicateParameters = caseDuplicate["Components"][1]["ChemisorptionSites"][0]["RateEquationParameters"];
  caseDuplicateParameters["capacityorder"] = caseDuplicateParameters["CapacityOrder"];
  expectRejected(std::move(caseDuplicate), "case_duplicate", "differ only in case");

  nlohmann::json explicitCompleteMixture = valid;
  explicitCompleteMixture["MixturePredictionMethod"] = "EI";
  expectRejected(std::move(explicitCompleteMixture), "ei", "EI is not supported");
}

TEST(ChemisorptionInput, LoadsUpdatedSurfacePoreExample)
{
  InputReader reader(examplePath("examples/Chemisorption-CO2/breakthrough/simulation.json"));
  ASSERT_EQ(reader.components[1].chemisorption.numberOfSites, 2U);
  EXPECT_EQ(reader.components[1].chemisorption.sites[0].type, Chemisorption::Type::General);
  EXPECT_EQ(reader.components[1].chemisorption.sites[1].type, Chemisorption::Type::Elovich);
  EXPECT_TRUE(reader.components[1].chemisorption.sites[0].isotherm.has_value());
  EXPECT_TRUE(reader.components[1].chemisorption.sites[1].isotherm.has_value());
  EXPECT_TRUE(reader.components[1].chemisorption.usesSurfacePoreTransport());
}

TEST(ChemisorptionTransport, FilmPoreAndChemisorptionExchangeConservesMass)
{
  // Per unit bed volume the bulk gas (volume eps), the surface and pore reservoirs (each the solid volume 1 - eps)
  // and the solid (mass rho_p (1 - eps)) only exchange material, so their interphase rates must sum to zero.
  InputReader reader(examplePath("examples/Chemisorption-CO2/breakthrough/simulation.json"));
  Column column(reader);
  column.initialize();
  ASSERT_TRUE(column.surfacePoreTransportEnabled);

  const size_t carbonDioxide = 1;
  const size_t grid = 2;
  const size_t nodes = column.numberOfGridPoints + 1;
  const size_t components = column.numberOfComponents;
  const size_t bulkIndex = grid * components + carbonDioxide;
  column.concentration[bulkIndex] = column.concentration[carbonDioxide];  // the column starts with carrier only
  ASSERT_GT(column.concentration[bulkIndex], 0.0);
  for (size_t site = 0; site < column.maxChemisorptionSites; ++site)
  {
    const size_t siteIndex = site * nodes * components + bulkIndex;
    column.surfaceConcentration[siteIndex] = 0.6 * column.concentration[bulkIndex];
    column.poreConcentration[siteIndex] = 0.3 * column.concentration[bulkIndex];
    column.chemisorption[siteIndex] = 0.0;
  }

  computeDerivatives(column);

  const double voidFraction = column.geometries.front().voidFraction;
  const double solidMass = column.particleDensities.front() * (1.0 - voidFraction);
  double reservoirRate = 0.0;
  double solidRate = column.physisorptionDot[bulkIndex];
  double scale = std::abs(voidFraction * column.bulkSpeciesSink[bulkIndex]);
  for (size_t site = 0; site < column.maxChemisorptionSites; ++site)
  {
    const size_t siteIndex = site * nodes * components + bulkIndex;
    reservoirRate += column.surfaceConcentrationDot[siteIndex] + column.poreConcentrationDot[siteIndex];
    solidRate += column.chemisorptionDot[siteIndex];
    scale += std::abs(column.surfaceConcentrationDot[siteIndex]) + std::abs(column.poreConcentrationDot[siteIndex]) +
             solidMass * std::abs(column.chemisorptionDot[siteIndex]);
  }
  ASSERT_GT(scale, 0.0);

  const double residual =
      -voidFraction * column.bulkSpeciesSink[bulkIndex] + (1.0 - voidFraction) * reservoirRate + solidMass * solidRate;
  EXPECT_LE(std::abs(residual), 1.0e-12 * scale);
}

TEST(EnergyBalance, GasWallExchangeConservesEnergyInPackedBed)
{
  // Per unit column length the gas (volume eps pi d_in^2 / 4) and the wall (volume pi (d_out^2 - d_in^2) / 4) only
  // exchange heat when the temperatures are uniform, the gas is at rest, the solid is at the gas temperature, and
  // the outer wall is insulated.
  const PackedBedTubeSpec specification{0.4, 3.0e-3, 0.025, 0.04};
  const Geometry geometry = makeGeometry(specification);

  constexpr size_t numberOfGridPoints = 2;
  constexpr size_t nodes = numberOfGridPoints + 1;
  constexpr double gasDensityValue = 1.2;
  constexpr double heatCapacityGas = 1000.0;
  constexpr double wallDensity = 4000.0;
  constexpr double heatCapacityWall = 500.0;
  const std::vector<double> velocity(nodes, 0.0);
  const std::vector<double> gasDensity(nodes, gasDensityValue);
  std::vector<double> coeffDiffusion(nodes, 0.0);
  const std::vector<double> physisorptionDot(nodes, 0.0);
  const std::vector<double> gasTemperature(nodes, 320.0);
  const std::vector<double> wallTemperature(nodes, 300.0);
  std::vector<double> gasTemperatureDot(nodes, 0.0);
  std::vector<double> solidTemperatureDot(nodes, 0.0);
  std::vector<double> wallTemperatureDot(nodes, 0.0);

  // The blends of a single adsorbent filling the column (Column::computeAdsorbentBlends).
  const std::vector<Geometry> geometries{geometry};
  const std::vector<double> particleDensity(nodes, 1000.0);
  const std::vector<double> solidFluidContactArea(nodes, geometry.contactAreas.solidFluidPerSolidVolume);
  const std::vector<double> fluidSolidContactArea(nodes, geometry.contactAreas.fluidSolidPerFluidVolume);
  const std::vector<double> heatOfAdsorption(nodes, 0.0);
  const std::vector<double> columnDistances{0.0, 0.05, 0.1};
  computeEnergyDerivatives(numberOfGridPoints, 1, 300.0, geometries, particleDensity, solidFluidContactArea,
                           fluidSolidContactArea,
                           std::vector<double>(nodes, geometries.front().contactAreas.fluidWallPerFluidVolume),
                           heatOfAdsorption, {}, wallDensity, 0.0, 0.0, 10.0, 50.0, 0.0,
                           heatCapacityGas, 900.0,
                           heatCapacityWall, columnDistances, velocity, std::vector<double>(nodes, 1.0), gasDensity,
                           coeffDiffusion, 0,
                           physisorptionDot, {}, gasTemperature, gasTemperatureDot, gasTemperature,
                           solidTemperatureDot, wallTemperature, wallTemperatureDot);

  const double innerArea = std::numbers::pi * specification.internalDiameter * specification.internalDiameter / 4.0;
  const double outerArea = std::numbers::pi * specification.outerDiameter * specification.outerDiameter / 4.0;
  const double wallHeatPerLength = 50.0 * std::numbers::pi * specification.internalDiameter * (320.0 - 300.0);
  for (size_t grid = 1; grid < nodes; ++grid)
  {
    const double gasRate =
        specification.voidFraction * innerArea * gasDensityValue * heatCapacityGas * gasTemperatureDot[grid];
    const double wallRate = (outerArea - innerArea) * wallDensity * heatCapacityWall * wallTemperatureDot[grid];
    EXPECT_NEAR(wallRate, wallHeatPerLength, 1.0e-12 * wallHeatPerLength);
    EXPECT_NEAR(gasRate + wallRate, 0.0, 1.0e-12 * wallHeatPerLength);
  }
}

TEST(ChemisorptionEquilibrium, ComputesCompetitiveSiteLoadingsSeparatelyFromPhysisorption)
{
  std::ifstream input(examplePath("examples/Chemisorption-CO2-N2/breakthrough/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();

  auto& nitrogen = data["Components"][2];
  nitrogen["ChemisorptionSites"] = nlohmann::json::array({
      {
          {"Type", "Langmuir"},
          {"Parameters", {0.40, 1.0e-5}},
          {"RateEquation", "FirstOrder"},
          {"RateEquationParameters", {{"MassTransferCoefficient", 0.02}}},
          {"HeatOfAdsorption", 30000.0},
          {"MaximumLoading", 0.40},
      },
  });

  const std::filesystem::path path =
      testTemporaryDirectory() / "ruptura_competitive_chem_equilibrium.json";
  std::ofstream output(path);
  output << data;
  output.close();

  InputReader reader(path.string());
  Column column(reader);
  column.initialize();

  const size_t carbonDioxide = 1;
  const size_t nitrogenIndex = 2;
  const double pureCarbonDioxide = reader.components[carbonDioxide].chemisorption.sites[0].isotherm->value(
      column.partialPressure[carbonDioxide], 1.0);
  const double pureNitrogen = reader.components[nitrogenIndex].chemisorption.sites[0].isotherm->value(
      column.partialPressure[nitrogenIndex], 1.0);

  EXPECT_GT(column.equilibriumChemisorption[carbonDioxide], 0.0);
  EXPECT_GT(column.equilibriumChemisorption[nitrogenIndex], 0.0);
  EXPECT_LT(column.equilibriumChemisorption[carbonDioxide], pureCarbonDioxide);
  EXPECT_LT(column.equilibriumChemisorption[nitrogenIndex], pureNitrogen);
  EXPECT_NE(column.equilibriumChemisorption[carbonDioxide], column.equilibriumPhysisorption[carbonDioxide]);

  auto secondCarbonDioxideSite = data["Components"][1]["ChemisorptionSites"][0];
  secondCarbonDioxideSite["MaximumLoading"] = 0.20;
  secondCarbonDioxideSite["Parameters"] = {0.20, 1.5e-5};
  data["Components"][1]["ChemisorptionSites"].push_back(secondCarbonDioxideSite);

  const std::filesystem::path missingSitePath =
      testTemporaryDirectory() / "ruptura_component_missing_chem_site.json";
  std::ofstream missingSiteOutput(missingSitePath);
  missingSiteOutput << data;
  missingSiteOutput.close();

  InputReader missingSiteReader(missingSitePath.string());
  Column missingSiteColumn(missingSiteReader);
  missingSiteColumn.initialize();
  const size_t secondSiteOffset = missingSiteColumn.concentration.size();
  EXPECT_EQ(missingSiteColumn.chemisorptionMixtures.front().predictionMethod, MixturePrediction::PredictionMethod::IAST);
  EXPECT_EQ(missingSiteColumn.chemisorptionMixtures.front().maxIsothermTerms, 2U);
  EXPECT_GT(missingSiteColumn.equilibriumChemisorption[secondSiteOffset + carbonDioxide], 0.0);
  EXPECT_DOUBLE_EQ(missingSiteColumn.equilibriumChemisorption[secondSiteOffset + nitrogenIndex], 0.0);

  const double completeMixtureSecondSite = missingSiteColumn.equilibriumChemisorption[secondSiteOffset + carbonDioxide];

  data["MixturePredictionMethod"] = "IAST";
  data["IASTMethod"] = "NestedLoopBisection";
  const std::filesystem::path completeBisectionPath =
      testTemporaryDirectory() / "ruptura_complete_chem_iast_bisection.json";
  std::ofstream completeBisectionOutput(completeBisectionPath);
  completeBisectionOutput << data;
  completeBisectionOutput.close();

  InputReader completeBisectionReader(completeBisectionPath.string());
  Column completeBisectionColumn(completeBisectionReader);
  completeBisectionColumn.initialize();
  EXPECT_EQ(completeBisectionColumn.chemisorptionMixtures.front().predictionMethod, MixturePrediction::PredictionMethod::IAST);
  EXPECT_EQ(completeBisectionColumn.chemisorptionMixtures.front().iastMethod,
            MixturePrediction::IASTMethod::NestedLoopBisection);
  EXPECT_GT(completeBisectionColumn.equilibriumChemisorption[carbonDioxide], 0.0);
  EXPECT_GT(completeBisectionColumn.equilibriumChemisorption[nitrogenIndex], 0.0);
  EXPECT_GT(completeBisectionColumn.equilibriumChemisorption[secondSiteOffset + carbonDioxide], 0.0);
  EXPECT_DOUBLE_EQ(completeBisectionColumn.equilibriumChemisorption[secondSiteOffset + nitrogenIndex], 0.0);

  const std::vector<std::pair<std::string, std::string>> segregatedMethods{{"SIAST", "FastIAST"},
                                                                           {"SIAST", "NestedLoopBisection"},
                                                                           {"SEI", "FastIAST"},
                                                                           {"SCI", "FastIAST"},
                                                                           {"SPI", "FastIAST"}};
  for (const auto& [method, iastMethod] : segregatedMethods)
  {
    data["MixturePredictionMethod"] = method;
    data["IASTMethod"] = iastMethod;
    const std::filesystem::path segregatedPath =
        testTemporaryDirectory() / ("ruptura_segregated_chem_" + method + "_" + iastMethod + ".json");
    std::ofstream segregatedOutput(segregatedPath);
    segregatedOutput << data;
    segregatedOutput.close();

    InputReader segregatedReader(segregatedPath.string());
    Column segregatedColumn(segregatedReader);
    segregatedColumn.initialize();

    MixturePrediction::PredictionMethod expectedMethod = MixturePrediction::PredictionMethod::SEI;
    if (method == "SIAST") expectedMethod = MixturePrediction::PredictionMethod::SIAST;
    if (method == "SCI") expectedMethod = MixturePrediction::PredictionMethod::SCI;
    if (method == "SPI") expectedMethod = MixturePrediction::PredictionMethod::SPI;
    EXPECT_EQ(segregatedColumn.chemisorptionMixtures.front().predictionMethod, expectedMethod);
    EXPECT_GT(segregatedColumn.equilibriumChemisorption[carbonDioxide], 0.0);
    EXPECT_GT(segregatedColumn.equilibriumChemisorption[nitrogenIndex], 0.0);
    EXPECT_GT(segregatedColumn.equilibriumChemisorption[secondSiteOffset + carbonDioxide], 0.0);
    EXPECT_DOUBLE_EQ(segregatedColumn.equilibriumChemisorption[secondSiteOffset + nitrogenIndex], 0.0);
    EXPECT_NE(segregatedColumn.equilibriumChemisorption[secondSiteOffset + carbonDioxide], completeMixtureSecondSite);
  }
}

TEST(ChemisorptionElovich, ParsesAndSubtractsMassFromBulk)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_elovich_chem_test.json";
  writeElovichChemisorptionInput(path, false);

  InputReader reader(path.string());
  ASSERT_EQ(reader.components[1].chemisorption.numberOfSites, 1U);
  const Chemisorption& kinetics = reader.components[1].chemisorption.sites[0];
  EXPECT_EQ(kinetics.type, Chemisorption::Type::Elovich);
  EXPECT_DOUBLE_EQ(kinetics.elovichAlpha.value, 0.25);
  EXPECT_DOUBLE_EQ(kinetics.elovichBeta, 0.5);
  EXPECT_FALSE(kinetics.usesSurfacePoreTransport());

  Column column(reader);
  column.initialize();
  computeDerivatives(column);

  const size_t adsorbateInlet = 1U;
  EXPECT_NEAR(column.chemisorptionDot[adsorbateInlet], 0.25 * column.concentration[adsorbateInlet], 1.0e-12);
  EXPECT_GT(column.bulkSpeciesSink[adsorbateInlet], 0.0);
}

TEST(MultiSiteChemisorption, ParsesIndependentSitesAndSumsTheirBulkSink)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_multisite_chem_direct_test.json";
  writeMultiSiteChemisorptionInput(path, false);

  InputReader reader(path.string());
  const MultiSiteChemisorption& kinetics = reader.components[1].chemisorption;
  ASSERT_EQ(kinetics.numberOfSites, 2U);
  ASSERT_EQ(kinetics.sites.size(), 2U);
  EXPECT_EQ(kinetics.sites[0].type, Chemisorption::Type::General);
  EXPECT_EQ(kinetics.sites[1].type, Chemisorption::Type::Elovich);
  EXPECT_DOUBLE_EQ(kinetics.maximumLoading(), 3.0);
  ASSERT_TRUE(kinetics.sites[0].isotherm.has_value());
  ASSERT_TRUE(kinetics.sites[1].isotherm.has_value());

  Column column(reader);
  column.initialize();
  ASSERT_EQ(column.maxChemisorptionSites, 2U);
  EXPECT_FALSE(column.surfacePoreTransportEnabled);
  EXPECT_EQ(column.chemisorption.size(), 2 * column.concentration.size());
  EXPECT_EQ(column.stateSize(), (4 * column.numberOfComponents + 3) * (column.numberOfGridPoints + 1));

  computeDerivatives(column);

  const size_t componentBlockSize = column.concentration.size();
  const size_t adsorbateInlet = 1U;
  const size_t secondSiteInlet = componentBlockSize + adsorbateInlet;
  ASSERT_GT(column.equilibriumChemisorption[adsorbateInlet], 0.0);
  ASSERT_GT(column.equilibriumChemisorption[secondSiteInlet], 0.0);
  EXPECT_NEAR(column.chemisorptionDot[adsorbateInlet],
              1.0e-4 * column.concentration[adsorbateInlet] * column.equilibriumChemisorption[adsorbateInlet], 1.0e-12);
  EXPECT_NEAR(column.chemisorptionDot[secondSiteInlet], 0.25 * column.concentration[adsorbateInlet], 1.0e-12);

  const double loadingPrefactor = column.geometries.front().loadingPrefactor(column.particleDensities.front());
  EXPECT_NEAR(column.bulkSpeciesSink[adsorbateInlet],
              loadingPrefactor * (column.physisorptionDot[adsorbateInlet] + column.chemisorptionDot[adsorbateInlet] +
                                  column.chemisorptionDot[secondSiteInlet]),
              1.0e-12);
}

TEST(MultiSiteChemisorption, KeepsDirectAndPoreTransportSiteBalancesIndependent)
{
  const std::filesystem::path path =
      testTemporaryDirectory() / "ruptura_multisite_chem_mixed_transport_test.json";
  writeMultiSiteChemisorptionInput(path, true);

  InputReader reader(path.string());
  Column column(reader);
  column.initialize();

  const size_t componentBlockSize = column.concentration.size();
  const size_t adsorbateInlet = 1U;
  const size_t secondSiteInlet = componentBlockSize + adsorbateInlet;
  ASSERT_TRUE(column.surfacePoreTransportEnabled);
  ASSERT_EQ(column.surfaceConcentration.size(), 2 * componentBlockSize);
  ASSERT_EQ(column.poreConcentration.size(), 2 * componentBlockSize);
  EXPECT_EQ(column.stateSize(), (8 * column.numberOfComponents + 3) * (column.numberOfGridPoints + 1));

  computeDerivatives(column);

  EXPECT_GT(column.chemisorptionDot[adsorbateInlet], 0.0);
  EXPECT_GT(column.chemisorptionDot[secondSiteInlet], 0.0);
  EXPECT_DOUBLE_EQ(column.surfaceConcentrationDot[adsorbateInlet], 0.0);
  EXPECT_DOUBLE_EQ(column.poreConcentrationDot[adsorbateInlet], 0.0);

  const double loadingPrefactor = column.geometries.front().loadingPrefactor(column.particleDensities.front());
  // The pore reservoir holds the solid volume, so it loses rho_p per unit chemisorbed loading.
  EXPECT_NEAR(column.poreConcentrationDot[secondSiteInlet],
              -column.particleDensities.front() * column.chemisorptionDot[secondSiteInlet], 1.0e-12);
  EXPECT_NEAR(column.bulkSpeciesSink[adsorbateInlet],
              loadingPrefactor * (column.physisorptionDot[adsorbateInlet] + column.chemisorptionDot[adsorbateInlet]),
              1.0e-12);

  column.surfaceConcentration[secondSiteInlet] = 0.5 * column.concentration[adsorbateInlet];
  computeBulkSpeciesSink(
      column.physisorptionMixtures, column.numberOfGridPoints, column.numberOfComponents, column.numberOfAdsorbents,
      column.maxChemisorptionSites, column.geometries, column.fractionOfAdsorbent, column.loadingPrefactor,
      column.concentration, column.physisorptionDot, column.chemisorptionDot, column.surfaceConcentration,
      column.bulkSpeciesSink, column.reactionPhysisorptionSource, column.reactionChemisorptionSource);
  EXPECT_GT(column.bulkSpeciesSink[adsorbateInlet],
            loadingPrefactor * (column.physisorptionDot[adsorbateInlet] + column.chemisorptionDot[adsorbateInlet]));

  const std::filesystem::path restartPath =
      testTemporaryDirectory() / "ruptura_multisite_chem_restart_test.json";
  column.writeJSON(restartPath.string());
  Column restored(reader);
  restored.initialize();
  restored.readJSON(restartPath.string());
  EXPECT_EQ(toVector(restored.chemisorption), toVector(column.chemisorption));
  EXPECT_EQ(toVector(restored.surfaceConcentration), toVector(column.surfaceConcentration));
  EXPECT_EQ(toVector(restored.poreConcentration), toVector(column.poreConcentration));
}

#if BUILD_SUNDIALS
TEST(MultiSiteChemisorption, PropagatesMixedSitesWithCvode)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_multisite_chem_cvode_test.json";
  writeMultiSiteChemisorptionInput(path, true);

  InputReader reader(path.string());
  Column column(reader);
  column.initialize();

  CVODE integrator;
  Timing timings;
  integrator.initialize(column);
  EXPECT_NO_THROW(integrator.advance(column, 1.0e-5, timings));

  const size_t adsorbateInlet = 1U;
  const size_t secondSiteInlet = column.concentration.size() + adsorbateInlet;
  EXPECT_GT(column.chemisorption[adsorbateInlet], 0.0);
  EXPECT_GT(column.chemisorption[secondSiteInlet], 0.0);
  EXPECT_GE(column.poreConcentration[secondSiteInlet], 0.0);
}

TEST(CVODEIntegrator, ContinuesACallThatReachesTheStepLimit)
{
  // One output interval of 120 s at a step cap of 1e-3 s takes about 120 000 steps, more than one CVode call allows
  // (100 000). The call is continued instead of failing (B-ITG-19).
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_cvode_step_limit.json";
  writeReactionInput(path, "Physisorbed", "GeneralPowerLaw", false);
  nlohmann::json data;
  {
    std::ifstream input(path);
    data = nlohmann::json::parse(input);
  }
  data.erase("Reactions");
  data.erase("TimeStep");
  data["BreakthroughIntegrator"] = "CVODE";
  std::ofstream(path) << data.dump(2);

  InputReader reader(path.string());
  Column column(reader);
  column.initialize();

  CVODE integrator;
  integrator.maximumTimeStep = 1.0e-3;
  Timing timings;
  integrator.initialize(column);
  EXPECT_NO_THROW(integrator.advance(column, 120.0, timings));
  EXPECT_DOUBLE_EQ(integrator.currentTime, 120.0);
  long steps = 0;
  CVodeGetNumSteps(integrator.cvodeMem, &steps);
  EXPECT_GT(steps, 100000);
}
#endif

TEST(ExampleFitting, ScoresKnownBeaLangmuirFitWithoutRunningOptimizer)
{
  InputReader reader(examplePath("examples/BEA-alkanes-C7/fitting/simulation.json"));
  Fitting fitting(reader);
  fitting.filename[0] = examplePath("examples/BEA-alkanes-C7/fitting/Results.dat-BEA-Repeat-552K-nC7");
  fitting.readData(0);

  ASSERT_EQ(fitting.rawData.size(), 12U);
  EXPECT_DOUBLE_EQ(fitting.pressureRange.first, 10.0);
  EXPECT_DOUBLE_EQ(fitting.pressureRange.second, 3000000.0);
  EXPECT_NEAR(fitting.maximumLoading, 1.235003511, 1e-12);

  MultiSiteIsotherm fittedIsotherm({
      Isotherm(Isotherm::Type::Langmuir, {0.19466024781253777, 8.90730767575818e-07}),
      Isotherm(Isotherm::Type::Langmuir, {1.0998368974010369, 6.558568046086507e-05}),
  });

  EXPECT_NEAR(fitting.fitness(fittedIsotherm), 0.005825848539239016, 1e-14);
  EXPECT_GT(fitting.RCorrelation(fittedIsotherm), 0.9999);
}

TEST(ExampleFitting, RelativeWeightingScoresKnownBeaLangmuirFitByRelativeResiduals)
{
  InputReader reader(examplePath("examples/BEA-alkanes-C7/fitting/simulation.json"));
  Fitting fitting(reader);
  fitting.fittingWeighting = Fitting::FittingWeighting::Relative;
  fitting.filename[0] = examplePath("examples/BEA-alkanes-C7/fitting/Results.dat-BEA-Repeat-552K-nC7");
  fitting.readData(0);

  ASSERT_EQ(fitting.rawData.size(), 12U);

  MultiSiteIsotherm fittedIsotherm({
      Isotherm(Isotherm::Type::Langmuir, {0.19466024781253777, 8.90730767575818e-07}),
      Isotherm(Isotherm::Type::Langmuir, {1.0998368974010369, 6.558568046086507e-05}),
  });

  // sqrt(sum(((q - q_fit) / q)^2) / (12 - 4)), evaluated independently with numpy
  EXPECT_NEAR(fitting.fitness(fittedIsotherm), 0.16940224182602387, 1e-13);
}

TEST(ExampleFitting, FittingWeightingDefaultsToAbsoluteAndRelativeSkipsZeroLoadings)
{
  std::ifstream input(examplePath("examples/BEA-alkanes-C7/fitting/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_fitting_weighting.json";
  const std::filesystem::path dataPath = testTemporaryDirectory() / "ruptura_fitting_weighting.dat";
  std::ofstream(dataPath) << "# pressure loading\n10 0.0\n100 0.1\n1000 0.5\n10000 0.9\n";

  std::ofstream(path) << data;
  {
    const InputReader reader(path.string());
    EXPECT_EQ(reader.fittingWeighting, 0U);
    Fitting fitting(reader);
    EXPECT_EQ(fitting.fittingWeighting, Fitting::FittingWeighting::Absolute);
    fitting.columnPressure = 0;
    fitting.columnLoading = 1;
    fitting.filename[0] = dataPath.string();
    fitting.readData(0);
    EXPECT_EQ(fitting.rawData.size(), 4U);
  }

  data["fittingweighting"] = "relative";
  std::ofstream(path) << data;
  {
    const InputReader reader(path.string());
    EXPECT_EQ(reader.fittingWeighting, 1U);
    Fitting fitting(reader);
    EXPECT_EQ(fitting.fittingWeighting, Fitting::FittingWeighting::Relative);
    fitting.columnPressure = 0;
    fitting.columnLoading = 1;
    fitting.filename[0] = dataPath.string();
    // the zero loading is skipped, which leaves 3 points for the 3 Toth parameters
    EXPECT_THROW(fitting.readData(0), std::runtime_error);
  }

  data["fittingweighting"] = "Slope";
  std::ofstream(path) << data;
  EXPECT_THROW(InputReader{path.string()}, std::runtime_error);
}

TEST(ChemisorptionRate, FirstOrderUsesCoverageDependentDesorptionAboveEquilibrium)
{
  // Stadler et al., Front. Chem. Eng. 4 (2022) 1000064, Eqs. 6-10 and Table 3.
  Chemisorption site;
  site.type = Chemisorption::Type::FirstOrder;
  site.rateCoefficient = 0.1125;
  site.desorptionMassTransferCoefficient = 5.38e-4;
  site.desorptionCoverageEnergy = 74000.0;
  site.coverageReferenceLoading = 0.3421;
  const double temperature = 523.15;

  EXPECT_DOUBLE_EQ(site.rate(0.20, 0.10, 0.0, temperature), 0.1125 * (0.20 - 0.10));

  const double desorptionCoefficient = 5.38e-4 * std::exp(74000.0 * (0.15 / 0.3421) / (R * temperature));
  const double expected = desorptionCoefficient * (0.05 - 0.15);
  EXPECT_NEAR(site.rate(0.05, 0.15, 0.0, temperature), expected, 1.0e-12 * std::abs(expected));

  site.desorptionMassTransferCoefficient = 0.0;
  EXPECT_DOUBLE_EQ(site.rate(0.05, 0.15, 0.0, temperature), 0.1125 * (0.05 - 0.15));
}

TEST(ChemisorptionInput, ParsesFirstOrderDesorptionBranchAndRequiresReferenceLoading)
{
  std::ifstream input(examplePath("examples/Chemisorption-CO2-N2/breakthrough/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(input);
  input.close();

  nlohmann::json site = {
      {"Type", "Freundlich"},
      {"Parameters", {0.0140596, 4.54545}},
      {"MaximumLoading", 0.3421},
      {"RateEquation", "FirstOrder"},
      {"RateEquationParameters",
       {{"MassTransferCoefficient", 0.1125},
        {"DesorptionMassTransferCoefficient", 5.38e-4},
        {"DesorptionCoverageEnergy", 74000.0},
        {"CoverageReferenceLoading", 0.3421}}},
  };
  data["Components"][1]["ChemisorptionSites"] = nlohmann::json::array({site});

  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_first_order_desorption.json";
  std::ofstream(path) << data;
  InputReader reader(path.string());
  const Chemisorption& kinetics = reader.components[1].chemisorption.sites[0];
  EXPECT_EQ(kinetics.type, Chemisorption::Type::FirstOrder);
  EXPECT_DOUBLE_EQ(kinetics.rateCoefficient.value, 0.1125);
  EXPECT_DOUBLE_EQ(kinetics.desorptionMassTransferCoefficient, 5.38e-4);
  EXPECT_DOUBLE_EQ(kinetics.desorptionCoverageEnergy, 74000.0);
  EXPECT_DOUBLE_EQ(kinetics.coverageReferenceLoading, 0.3421);

  site["RateEquationParameters"].erase("CoverageReferenceLoading");
  data["Components"][1]["ChemisorptionSites"] = nlohmann::json::array({site});
  std::ofstream(path) << data;
  EXPECT_THROW(InputReader{path.string()}, std::runtime_error);
}

static nlohmann::json makeBulkWaterGasShiftInput()
{
  const auto inert = [](const std::string& name, double fraction, double molarMass)
  {
    return nlohmann::json{{"Name", name},
                          {"GasPhaseMolFraction", fraction},
                          {"MolecularWeight", molarMass},
                          {"AxialDispersionCoefficient", 0.0},
                          {"PhysisorptionSites", {{{"Type", "Henry"}, {"Parameters", {0.0}}}}}};
  };
  return {
      {"SimulationType", "Breakthrough"},
      {"BreakthroughIntegrator", "RungeKutta3"},
      {"BoundaryCondition", "FixedVelocity"},
      {"Temperature", 523.15},
      {"ColumnVoidFraction", 0.4},
      {"DynamicViscosity", 2.65e-5},
      {"ParticleDiameter", 2.0e-4},
      {"ParticleDensity", 800.0},
      {"InletPressure", 8.0e5},
      {"PressureGradient", 0.0},
      {"ColumnEntranceVelocity", 0.1},
      {"ColumnLength", 0.025},
      {"NumberOfGridPoints", 10},
      {"SimulationTime", 1.0e-4},
      {"TimeStep", 1.0e-4},
      {"Geometry", {{"Type", "PackedBed"}, {"ColumnVoidFraction", 0.4}, {"ParticleDiameter", 2.0e-4}}},
      {"Components",
       {{{"Name", "N2"}, {"GasPhaseMolFraction", 0.8}, {"CarrierGas", true}, {"MolecularWeight", 0.028}},
        inert("CO", 0.1, 0.028), inert("H2O", 0.1, 0.018), inert("CO2", 0.0, 0.044), inert("H2", 0.0, 0.002)}},
      {"Reactions",
       {{{"Phase", "BulkConcentration"},
         {"Style", "GeneralPowerLaw"},
         {"Reactants", {"CO", "H2O"}},
         {"Products", {"CO2", "H2"}},
         {"ForwardOrders", {1, 1}},
         {"BackwardOrders", {1, 1}},
         {"Kinetics",
          {{"ForwardRateCoefficient", 2.0e-3}, {"EquilibriumConstant", 80.0}}}}}},
  };
}

TEST(BulkReaction, WaterGasShiftActsOnBulkConcentrationsThroughTheSpeciesSink)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_bulk_wgs.json";
  std::ofstream(path) << makeBulkWaterGasShiftInput();
  InputReader reader(path.string());
  ASSERT_EQ(reader.reactions.size(), 1U);
  EXPECT_EQ(reader.reactions[0].phase, Reaction::Phase::BulkConcentration);

  Column column(reader);
  column.initialize();

  // Put feed gas plus some product at an interior node so both directions of the reaction contribute.
  const size_t components = column.numberOfComponents;
  const size_t grid = 3;
  const double total = 8.0e5 / (R * 523.15);
  const std::array<double, 5> fractions{0.78, 0.08, 0.09, 0.03, 0.02};  // N2, CO, H2O, CO2, H2
  for (size_t comp = 0; comp < components; ++comp)
  {
    column.concentration[grid * components + comp] = fractions[comp] * total;
  }

  computeDerivatives(column);

  const auto c = [&](size_t comp) { return column.concentration[grid * components + comp]; };
  const double rate = 2.0e-3 * (c(1) * c(2) - c(3) * c(4) / 80.0);
  ASSERT_GT(rate, 0.0);
  const std::array<double, 5> stoichiometry{0.0, -1.0, -1.0, 1.0, 1.0};
  for (size_t comp = 0; comp < components; ++comp)
  {
    const size_t index = grid * components + comp;
    EXPECT_NEAR(column.reactionBulkSource[index], stoichiometry[comp] * rate, 1.0e-12 * rate);
    // No sorption: the bulk sink is the negative reaction source, and loadings are untouched.
    EXPECT_NEAR(column.bulkSpeciesSink[index], -stoichiometry[comp] * rate, 1.0e-12 * rate);
    EXPECT_DOUBLE_EQ(column.physisorptionDot[index], 0.0);
  }
}

static nlohmann::json makeBulkWaterGasShiftEnergyInput()
{
  nlohmann::json data = makeBulkWaterGasShiftInput();
  data["energyBalance"] = true;
  data["heatCapacitySolid"] = 1000.0;
  data["heatCapacityWall"] = 500.0;
  data["wallDensity"] = 7800.0;
  data["Reactions"][0]["Kinetics"]["HeatOfReaction"] = 38060.0;
  return data;
}

TEST(BulkReaction, ReleasesItsHeatIntoTheSolidPerSolidMass)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_bulk_wgs_heat.json";
  std::ofstream(path) << makeBulkWaterGasShiftEnergyInput();
  InputReader reader(path.string());

  Column column(reader);
  column.initialize();

  const size_t components = column.numberOfComponents;
  const size_t grid = 3;
  const double total = 8.0e5 / (R * 523.15);
  const std::array<double, 5> fractions{0.78, 0.08, 0.09, 0.03, 0.02};  // N2, CO, H2O, CO2, H2
  for (size_t comp = 0; comp < components; ++comp)
  {
    column.concentration[grid * components + comp] = fractions[comp] * total;
  }

  computeDerivatives(column);

  // The rate (CO2 source) is per fluid volume, the heat per kg of solid: the source per bed volume, eps Q r, over
  // the solid mass per bed volume, (1 - eps) rho_p.
  const double rate = column.reactionBulkSource[grid * components + 3];
  ASSERT_GT(rate, 0.0);
  const double heat = 0.4 * 38060.0 * rate / ((1.0 - 0.4) * 800.0);
  EXPECT_NEAR(column.reactionHeat[grid], heat, 1.0e-12 * heat);
  // Gas and solid start at the same temperature and nothing adsorbs, so the reaction heat alone heats the solid.
  EXPECT_NEAR(column.solidTemperatureDot[grid], heat / 1000.0, 1.0e-12 * heat / 1000.0);
}

TEST(BulkReaction, RejectsASingleBedRestrictionAndAMasslessSolidWithTheEnergyBalance)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_bulk_wgs_rejected.json";

  nlohmann::json massless = makeBulkWaterGasShiftEnergyInput();
  massless["ParticleDensity"] = 0.0;
  std::ofstream(path) << massless;
  EXPECT_THROW(InputReader{path.string()}, std::runtime_error);

  nlohmann::json restrictedOnSingleBed = makeBulkWaterGasShiftInput();
  restrictedOnSingleBed["Reactions"][0]["Adsorbents"] = {"catalyst"};
  std::ofstream(path) << restrictedOnSingleBed;
  EXPECT_THROW(InputReader{path.string()}, std::runtime_error);
}

TEST(SwingAdsorptionInput, RepeatsCyclesWithPhaseFeedCompositionAndVelocity)
{
  nlohmann::json data = makeBulkWaterGasShiftInput();
  data.erase("Reactions");
  data.erase("SimulationTime");
  data["SimulationType"] = "SwingAdsorption";
  data["NumberOfCycles"] = 3;
  data["SwingAdsorptionPhases"] = {
      {{"Name", "Adsorption"}, {"InletPressure", 8.0e5}, {"Duration", 4.0e-4}},
      {{"Name", "Regeneration"},
       {"InletPressure", 1.0e5},
       {"ColumnEntranceVelocity", 0.4},
       {"GasPhaseMolFractions", {{"N2", 3.0}, {"H2O", 2.0}}},
       {"Duration", 6.0e-4}},
  };

  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_swing_cycles.json";
  std::ofstream(path) << data;
  InputReader reader(path.string());

  ASSERT_EQ(reader.swingAdsorptionPhases.size(), 6U);
  EXPECT_NEAR(reader.simulationTime, 3.0e-3, 1.0e-15);
  EXPECT_EQ(reader.swingAdsorptionPhases[0].name, "Adsorption (cycle 1)");
  EXPECT_EQ(reader.swingAdsorptionPhases[5].name, "Regeneration (cycle 3)");
  EXPECT_TRUE(reader.swingAdsorptionPhases[4].gasPhaseMolFractions.empty());
  EXPECT_FALSE(reader.swingAdsorptionPhases[4].columnEntranceVelocity.has_value());

  const InputReader::SwingAdsorptionPhase& regeneration = reader.swingAdsorptionPhases[3];
  ASSERT_EQ(regeneration.gasPhaseMolFractions.size(), reader.components.size());
  EXPECT_DOUBLE_EQ(regeneration.gasPhaseMolFractions[0], 0.6);  // N2, normalized from 3 : 2
  EXPECT_DOUBLE_EQ(regeneration.gasPhaseMolFractions[1], 0.0);  // CO not listed
  EXPECT_DOUBLE_EQ(regeneration.gasPhaseMolFractions[2], 0.4);  // H2O
  EXPECT_DOUBLE_EQ(*regeneration.columnEntranceVelocity, 0.4);

  SwingAdsorption swing(reader);
  ASSERT_EQ(swing.subStages.size(), 6U);
  EXPECT_DOUBLE_EQ(swing.subStages[0].velocity, 0.1);
  EXPECT_DOUBLE_EQ(swing.subStages[1].velocity, 0.4);
  EXPECT_EQ(swing.subStages[1].moleFractions, regeneration.gasPhaseMolFractions);
}

/**
 * \brief Writes `data` to a temporary input file and returns the message the InputReader rejects it with.
 */
static std::string inputRejectionMessage(const nlohmann::json& data, const std::string& fileName)
{
  const std::filesystem::path path = testTemporaryDirectory() / fileName;
  std::ofstream(path) << data;
  try
  {
    InputReader reader(path.string());
  }
  catch (const std::runtime_error& error)
  {
    return error.what();
  }
  return {};
}

static nlohmann::json makeTimeTestInput()
{
  nlohmann::json data = makeBulkWaterGasShiftInput();
  data.erase("Reactions");
  return data;
}

TEST(TimeInput, RejectsStepBasedKeysWithTheConvertedTimes)
{
  // The same cases as tests/test_convert.py, which checks that convert.py writes these times.
  nlohmann::json rk3 = makeTimeTestInput();
  rk3.erase("SimulationTime");
  rk3["TimeStep"] = 0.002;
  rk3["NumberOfTimeSteps"] = 750000;
  rk3["WriteEvery"] = 1000;
  rk3["PrintEvery"] = 50000;
  const std::string rk3Message = inputRejectionMessage(rk3, "ruptura_step_keys_rk3.json");
  EXPECT_NE(rk3Message.find(R"(with:    "TimeStep": 0.002, "SimulationTime": 1500, "WriteInterval": 2)"),
            std::string::npos)
      << rk3Message;
  EXPECT_NE(rk3Message.find("PrintEvery has no replacement"), std::string::npos) << rk3Message;
  EXPECT_NE(rk3Message.find("python convert.py"), std::string::npos) << rk3Message;

  nlohmann::json cvode = rk3;
  cvode["BreakthroughIntegrator"] = "CVODE";
  const std::string cvodeMessage = inputRejectionMessage(cvode, "ruptura_step_keys_cvode.json");
  EXPECT_NE(cvodeMessage.find(R"(with:    "SimulationTime": 1500, "WriteInterval": 2)"), std::string::npos)
      << cvodeMessage;
  EXPECT_NE(cvodeMessage.find("TimeStep is not used with CVODE"), std::string::npos) << cvodeMessage;

  nlohmann::json swing = makeTimeTestInput();
  swing.erase("SimulationTime");
  swing.erase("TimeStep");
  swing["SimulationType"] = "SwingAdsorption";
  swing["SwingAdsorptionPhases"] = {{{"Name", "Adsorption"}, {"NumberOfTimeSteps", 1000000}},
                                    {{"Name", "Regeneration"}, {"InletPressure", 1.0e5}, {"NumberOfTimeSteps", 2000000}}};
  const std::string swingMessage = inputRejectionMessage(swing, "ruptura_step_keys_swing.json");
  EXPECT_NE(swingMessage.find(R"(Add:     "WriteInterval": 5)"), std::string::npos) << swingMessage;
  EXPECT_NE(swingMessage.find(R"(SwingAdsorptionPhases[0]: replace "NumberOfTimeSteps": 1000000 with "Duration": 500)"),
            std::string::npos)
      << swingMessage;
  EXPECT_NE(swingMessage.find(R"(SwingAdsorptionPhases[1]: replace "NumberOfTimeSteps": 2000000 with "Duration": 1000)"),
            std::string::npos)
      << swingMessage;
  EXPECT_NE(swingMessage.find("former default TimeStep of 5e-4 s"), std::string::npos) << swingMessage;
}

TEST(TimeInput, CvodeRejectsTimeStepAndRampSteps)
{
  nlohmann::json data = makeTimeTestInput();
  data["BreakthroughIntegrator"] = "CVODE";
  EXPECT_NE(inputRejectionMessage(data, "ruptura_cvode_time_step.json").find("TimeStep is not used by CVODE"),
            std::string::npos);

  data.erase("TimeStep");
  data["NumberOfInitTimeSteps"] = 10;
  EXPECT_NE(inputRejectionMessage(data, "ruptura_cvode_ramp.json").find("NumberOfInitTimeSteps is not used by CVODE"),
            std::string::npos);
}

TEST(TimeInput, SwingAdsorptionTakesItsTimeFromThePhases)
{
  nlohmann::json data = makeTimeTestInput();
  data["SimulationType"] = "SwingAdsorption";
  data["SwingAdsorptionPhases"] = {{{"Name", "Adsorption"}, {"Duration", 3.0e-4}},
                                   {{"Name", "Regeneration"}, {"InletPressure", 1.0e5}, {"Duration", 2.0e-4}}};
  EXPECT_NE(inputRejectionMessage(data, "ruptura_swing_simulation_time.json").find("remove SimulationTime"),
            std::string::npos);

  data.erase("SimulationTime");
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_swing_durations.json";
  std::ofstream(path) << data;
  InputReader reader(path.string());
  EXPECT_FALSE(reader.autoSimulationTime);
  EXPECT_DOUBLE_EQ(reader.simulationTime, 5.0e-4);
}

TEST(TimeInput, WarnsWhenAnIntervalIsNotAWholeNumberOfSteps)
{
  nlohmann::json data = makeTimeTestInput();
  data["WriteInterval"] = 2.5e-4;
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_write_interval_warning.json";
  std::ofstream(path) << data;

  testing::internal::CaptureStderr();
  InputReader reader(path.string());
  const std::string warnings = testing::internal::GetCapturedStderr();
  EXPECT_NE(warnings.find("WriteInterval (0.00025 s) is not a multiple of TimeStep (0.0001 s)"), std::string::npos)
      << warnings;
}

TEST(TimeInput, RungeKuttaShortensOnlyTheLastStepOfAnInterval)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_rk3_intervals.json";
  std::ofstream(path) << makeTimeTestInput();
  InputReader reader(path.string());
  Column column(reader);
  column.initialize();

  RungeKutta3 integrator(3.0e-5);
  Timing timings;
  integrator.advance(column, 0.0, 1.0e-4, timings);  // three whole steps and a shortened one of 1e-5 s
  EXPECT_EQ(integrator.numberOfStepsTaken, 4U);
  integrator.advance(column, 1.0e-4, 1.9e-4, timings);  // three whole steps, up to rounding
  EXPECT_EQ(integrator.numberOfStepsTaken, 7U);
  EXPECT_TRUE(std::ranges::all_of(column.state, [](double value) { return std::isfinite(value); }));
}

TEST(TimeInput, BreakthroughOutputsAtWholeWriteIntervalsAndAtTheEnd)
{
  nlohmann::json data = makeTimeTestInput();
  data["WriteInterval"] = 2.0e-4;
  data["SimulationTime"] = 5.0e-4;
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_output_times.json";
  std::ofstream(path) << data;
  InputReader reader(path.string());

  WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_output_times");
  Breakthrough breakthrough(reader);
  EXPECT_FALSE(breakthrough.advanceToNextOutput());
  EXPECT_DOUBLE_EQ(breakthrough.time, 2.0e-4);
  EXPECT_FALSE(breakthrough.advanceToNextOutput());
  EXPECT_DOUBLE_EQ(breakthrough.time, 4.0e-4);
  EXPECT_TRUE(breakthrough.advanceToNextOutput());
  EXPECT_DOUBLE_EQ(breakthrough.time, 5.0e-4);
  EXPECT_EQ(breakthrough.rk3.numberOfStepsTaken, 5U);
}

TEST(TimeInput, RestartFromTheColumnFileRecomputesTheDerivedFields)
{
  InputReader reader(examplePath("examples/BEA-alkanes-C7/breakthrough/simulation.json"));
  reader.breakthroughIntegrator = static_cast<size_t>(BreakthroughIntegrationScheme::SSP_RK);
  reader.timeStep = 1.0e-3;
  reader.writeInterval = 2.0e-2;

  const std::filesystem::path statePath = testTemporaryDirectory() / "ruptura_restart_column.json";
  Column original(reader);
  {
    WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_restart_original");
    Breakthrough breakthrough(reader);
    breakthrough.advanceToNextOutput();
    breakthrough.column.writeJSON(statePath.string());
    original = breakthrough.column;
  }
  std::ifstream stateFile(statePath);
  const nlohmann::json state = nlohmann::json::parse(stateFile);
  EXPECT_TRUE(state.contains("physisorption"));
  EXPECT_FALSE(state.contains("equilibriumPhysisorption"));

  reader.readColumnFile = statePath.string();
  WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_restart_restored");
  Breakthrough restored(reader);
  EXPECT_EQ(restored.column.state, original.state);
  // The rates of the original run lag the state by one RK3 stage, so the sink and velocity agree only closely.
  for (size_t i = 0; i < original.totalPressure.size(); ++i)
  {
    EXPECT_NEAR(restored.column.totalPressure[i], original.totalPressure[i], 1.0e-6 * original.totalPressure[i]);
    EXPECT_NEAR(restored.column.interstitialGasVelocity[i], original.interstitialGasVelocity[i],
                1.0e-6 * original.interstitialGasVelocity[i]);
  }
  for (size_t i = 0; i < original.equilibriumPhysisorption.size(); ++i)
  {
    EXPECT_NEAR(restored.column.equilibriumPhysisorption[i], original.equilibriumPhysisorption[i], 1.0e-9);
  }
}

TEST(TimeInput, SwingWritesAnOutputAtAPhaseStartUnderThatPhasesConditions)
{
  nlohmann::json data = makeTimeTestInput();
  data.erase("SimulationTime");
  data["SimulationType"] = "SwingAdsorption";
  data["WriteInterval"] = 2.0e-4;
  data["SwingAdsorptionPhases"] = {{{"Name", "Adsorption"}, {"Duration", 2.0e-4}},
                                   {{"Name", "Regeneration"}, {"Temperature", 600.0}, {"Duration", 2.0e-4}}};
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_swing_output_order.json";
  std::ofstream(path) << data;
  InputReader reader(path.string());

  const std::filesystem::path outputDirectory = testTemporaryDirectory() / "ruptura_swing_output_order";
  {
    WorkingDirectoryGuard workingDirectory(outputDirectory);
    SwingAdsorption swing(reader);
    swing.run();
  }

  // column.data: time [min] in column 2, position in column 3, gas temperature in column 6.
  std::ifstream columnData(outputDirectory / "column.data");
  std::vector<std::array<double, 3>> inletRows;
  for (std::string line; std::getline(columnData, line);)
  {
    if (line.empty() || line.front() == '#') continue;
    std::istringstream fields(line);
    std::array<double, 6> values{};
    for (double& value : values) fields >> value;
    if (values[2] == 0.0) inletRows.push_back({values[1] * 60.0, values[2], values[5]});
  }
  ASSERT_EQ(inletRows.size(), 3U);  // the start, the phase switch, and the end
  EXPECT_NEAR(inletRows[1][0], 2.0e-4, 1.0e-12);
  EXPECT_DOUBLE_EQ(inletRows[0][2], 523.15);
  EXPECT_DOUBLE_EQ(inletRows[1][2], 600.0);  // written after the second phase's conditions are applied
  EXPECT_NEAR(inletRows[2][0], 4.0e-4, 1.0e-12);
}

namespace
{
/// Times in s of the snapshots in a column.data file: every snapshot has one row at z = 0 (time in min in column 2).
std::vector<double> snapshotTimes(const std::filesystem::path& columnData)
{
  std::ifstream file(columnData);
  std::vector<double> times;
  for (std::string line; std::getline(file, line);)
  {
    if (line.empty() || line.front() == '#') continue;
    std::istringstream fields(line);
    std::array<double, 3> values{};
    for (double& value : values) fields >> value;
    if (values[2] == 0.0) times.push_back(values[1] * 60.0);
  }
  return times;
}
}  // namespace

TEST(Restart, ContinuesTheClockAndTheOutputFilesUnlessResetClock)
{
  nlohmann::json data = makeTimeTestInput();
  data["Components"][1]["PhysisorptionSites"] = {{{"Type", "Langmuir"}, {"Parameters", {2.0, 1.0e-5}}}};
  data["Components"][1]["MassTransferCoefficient"] = 10.0;
  data["WriteInterval"] = 2.0e-3;
  data["SimulationTime"] = 4.0e-3;

  std::vector<double> uninterrupted;
  {
    WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_restart_clock_whole");
    std::ofstream("simulation.json") << data;
    InputReader reader("simulation.json");
    Breakthrough breakthrough(reader);
    breakthrough.run();
    uninterrupted = breakthrough.column.state;
  }

  // The same 4 ms as a run of 2 ms and its continuation.
  WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_restart_clock_parts");
  data["SimulationTime"] = 2.0e-3;
  std::ofstream("simulation.json") << data;
  {
    InputReader reader("simulation.json");
    Breakthrough first(reader);
    first.run();
  }
  data["ReadColumnFile"] = "column.json";
  std::ofstream("continued.json") << data;
  {
    InputReader reader("continued.json");
    Breakthrough second(reader);
    EXPECT_DOUBLE_EQ(second.time, 2.0e-3);
    EXPECT_EQ(second.numberOfOutputs, 1U);
    second.run();
    EXPECT_DOUBLE_EQ(second.time, 4.0e-3);
    ASSERT_EQ(second.column.state.size(), uninterrupted.size());
    for (size_t i = 0; i < uninterrupted.size(); ++i)
    {
      EXPECT_NEAR(second.column.state[i], uninterrupted[i], 1.0e-9 * std::max(1.0, std::abs(uninterrupted[i])));
    }
  }
  // One header, and every output time once: the continuation does not repeat the state it starts from.
  std::vector<double> times = snapshotTimes("column.data");
  ASSERT_EQ(times.size(), 3U);
  EXPECT_NEAR(times[1], 2.0e-3, 1.0e-12);
  EXPECT_NEAR(times[2], 4.0e-3, 1.0e-12);
  std::ifstream columnData("column.data");
  const std::string contents{std::istreambuf_iterator<char>(columnData), std::istreambuf_iterator<char>()};
  EXPECT_EQ(contents.find("# column 1:"), contents.rfind("# column 1:"));

  // ResetClock starts a new experiment from the state: t = 0, new output files, and the feed of the input, not the
  // one the state holds at node 0 (B-IO-22).
  data["ResetClock"] = true;
  data["Components"][0]["GasPhaseMolFraction"] = 0.9;
  data["Components"][1]["GasPhaseMolFraction"] = 0.0;
  std::ofstream("reset.json") << data;
  {
    InputReader reader("reset.json");
    Breakthrough third(reader);
    EXPECT_DOUBLE_EQ(third.time, 0.0);
    const size_t n = third.numberOfComponents;
    EXPECT_EQ(third.column.concentration[1], 0.0);
    EXPECT_NEAR(third.column.concentration[0] / third.column.concentration[2], 9.0, 1.0e-12);
    EXPECT_GT(third.column.concentration[n + 1], 0.0);  // the first cell keeps the gas of the state
    third.run();
    EXPECT_DOUBLE_EQ(third.time, 2.0e-3);
  }
  times = snapshotTimes("column.data");
  ASSERT_EQ(times.size(), 2U);
  EXPECT_DOUBLE_EQ(times[0], 0.0);
  EXPECT_NEAR(times[1], 2.0e-3, 1.0e-12);

  data.erase("ReadColumnFile");
  std::ofstream("reset.json") << data;
  EXPECT_THROW(InputReader{"reset.json"}, std::runtime_error);
}

TEST(Output, AFileThatCannotBeWrittenStopsTheRun)
{
  nlohmann::json data = makeTimeTestInput();
  data["Components"][1]["Name"] = "CO/x";  // its file would lie in a directory that does not exist

  WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_unwritable_output");
  std::ofstream("simulation.json") << data;
  InputReader reader("simulation.json");
  Breakthrough breakthrough(reader);
  EXPECT_THROW(breakthrough.run(), std::runtime_error);
}

TEST(Output, WriteOutletOnlyWritesTheOutletRowOfEveryOutput)
{
  nlohmann::json data = makeTimeTestInput();
  data["WriteInterval"] = 2.0e-3;
  data["SimulationTime"] = 4.0e-3;
  data["writeoutletonly"] = true;

  WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_write_outlet_only");
  std::ofstream("simulation.json") << data;
  InputReader reader("simulation.json");
  Breakthrough breakthrough(reader);
  breakthrough.run();

  std::vector<std::string> files{"column.data"};
  for (size_t comp = 0; comp < breakthrough.numberOfComponents; ++comp)
  {
    files.push_back("component_" + std::to_string(comp) + "_" + breakthrough.column.components[comp].name + ".data");
  }
  // The outputs at 0, 2, and 4 ms, each the single row at z = L.
  for (const std::string& file : files)
  {
    std::ifstream stream(file);
    size_t rows = 0;
    for (std::string line; std::getline(stream, line);)
    {
      if (line.empty() || line.front() == '#') continue;
      std::istringstream fields(line);
      std::array<double, 3> values{};
      for (double& value : values) fields >> value;
      EXPECT_DOUBLE_EQ(values[2], breakthrough.column.columnDistances.back()) << file;
      ++rows;
    }
    EXPECT_EQ(rows, 3U) << file;
  }
}

TEST(MixturePredictionConvergence, FastIASTThrowsBeyondThePoleOfAnIsotherm)
{
  // BET has a pole at p = 1 / 1e-6 Pa; beyond it the Newton iteration of IAST ends at its step limit without a solution.
  const std::vector<Component> components{
      Component(0, "A", std::vector<Isotherm>{Isotherm(Isotherm::Type::BET, {2.0, 1.0e-3, 1.0e-6})}, 0.5, 0.1, 0.0),
      Component(1, "B", std::vector<Isotherm>{Isotherm(Isotherm::Type::Langmuir, {3.0, 1.0e-6})}, 0.5, 0.1, 0.0)};
  MixturePrediction mixture("pole", components, 0, 0, 300.0, 1.0, 1.0e6, 2, 0, 0, 0);
  const std::vector<double> gasMoleFractions{0.5, 0.5};
  std::vector<double> adsorbedMoleFractions(2), loadings(2);
  double temperature = 300.0;
  for (const auto& [pressure, converges] : {std::pair{5.0e5, true}, std::pair{3.0e6, false}})
  {
    std::vector<double> cachedPressure(2 * mixture.maxIsothermTerms, 0.0);
    std::vector<double> cachedGrandPotential(mixture.maxIsothermTerms, 0.0);
    const auto predict = [&]
    {
      mixture.predictMixture(gasMoleFractions, pressure, adsorbedMoleFractions, loadings, cachedPressure,
                             cachedGrandPotential, temperature);
    };
    if (converges)
    {
      EXPECT_NO_THROW(predict());
    }
    else
    {
      EXPECT_THROW(predict(), std::runtime_error);
    }
  }
}

TEST(Multibed, GasWallAreaFollowsTheVoidFractionOfEachBed)
{
  std::ifstream source(examplePath("examples/Multibed/C6-alkanes-layered/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(source);
  data["Geometry"]["InternalDiameter"] = 0.01;
  data["Geometry"]["OuterDiameter"] = 0.012;
  data["Adsorbents"][0]["ColumnVoidFraction"] = 0.39;
  data["Adsorbents"][1]["ColumnVoidFraction"] = 0.6;
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_multibed_wall_area.json";
  std::ofstream(path) << data;

  InputReader reader(path.string());
  Column column(reader);
  column.initialize();
  // 4 / (eps d_in) of the bed at the node, not that of the first bed.
  EXPECT_DOUBLE_EQ(column.fluidWallContactArea[1], 4.0 / (0.39 * 0.01));
  EXPECT_DOUBLE_EQ(column.fluidWallContactArea[column.numberOfGridPoints], 4.0 / (0.6 * 0.01));
}

TEST(InputValidation, RejectsInputsThatCannotRun)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_input_validation.json";
  const auto loads = [&](const nlohmann::json& data)
  {
    std::ofstream(path) << data;
    try
    {
      InputReader reader(path.string());
    }
    catch (const std::runtime_error&)
    {
      return false;
    }
    return true;
  };

  nlohmann::json data = makeTimeTestInput();
  EXPECT_TRUE(loads(data));
  data["Temperature"] = 0.0;
  EXPECT_FALSE(loads(data));

  data = makeTimeTestInput();
  data["NumberOfGridPoints"] = 1;  // WENO3, the default, needs two cells
  EXPECT_FALSE(loads(data));
  data["ConvectionScheme"] = "Upwind";
  EXPECT_TRUE(loads(data));

  data = makeTimeTestInput();
  data["Components"][1]["MassTransferCoefficient"] = -0.1;
  EXPECT_FALSE(loads(data));

  data = makeTimeTestInput();
  data["energyBalance"] = true;
  data["wallDensity"] = 7800.0;
  data["heatCapacityWall"] = 500.0;
  data["heatCapacityGas"] = 1000.0;
  data["heatCapacitySolid"] = 900.0;
  EXPECT_TRUE(loads(data));
  data["heatCapacitySolid"] = 0.0;
  EXPECT_FALSE(loads(data));
}

TEST(InputKeys, ComponentNamesAsKeysAreCaseInsensitive)
{
  std::ifstream source(examplePath("examples/PSA-H2-activated-carbon/simulation.json"));
  nlohmann::json data = nlohmann::json::parse(source);
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_component_name_keys.json";

  data["SwingAdsorptionPhases"].back()["GasPhaseMolFractions"] = {{"h2", 1.0}};
  std::ofstream(path) << data;
  InputReader reader(path.string());
  EXPECT_EQ(reader.swingAdsorptionPhases.back().gasPhaseMolFractions, (std::vector<double>{0.0, 0.0, 0.0, 1.0}));

  // Both keys name the component H2.
  data["SwingAdsorptionPhases"].back()["GasPhaseMolFractions"] = {{"H2", 0.5}, {"h2", 0.5}};
  std::ofstream(path) << data;
  EXPECT_THROW(InputReader{path.string()}, std::runtime_error);
}

TEST(ExampleFitting, RejectsDataThatIsNotANumber)
{
  InputReader reader(examplePath("examples/BEA-alkanes-C7/fitting/simulation.json"));
  Fitting fitting(reader);
  // The pressure is column 3 and the loading column 8; a decimal comma would be read as 10 and 0.
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_fitting_decimal_comma.dat";
  std::ofstream(path) << "# a comment\n\n1 2 10,5 4 5 6 7 0,3\n";
  fitting.filename[0] = path.string();
  EXPECT_THROW(fitting.readData(0), std::runtime_error);
}
