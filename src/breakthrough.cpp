#include "breakthrough.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <format>
#include <fstream>
#include <print>
#include <ranges>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
std::string componentFileName(const Column& column, size_t component)
{
  return "component_" + std::to_string(component) + "_" + column.components[component].name + ".data";
}

/**
 * \brief True when every fed component leaves the column within 1% of its feed value, which is visibly
 * indistinguishable from a converged breakthrough.
 */
bool breakthroughConverged(const Column& column)
{
  double tolerance = 0.0;
  for (size_t comp = 0; comp < column.numberOfComponents; ++comp)
  {
    const bool gasPhase = static_cast<size_t>(column.fluidPhase) == 0;
    const double feed = gasPhase ? column.components[comp].initialGasMoleFraction
                                 : column.components[comp].inletLiquidConcentration;
    if (feed <= 0.0) continue;

    // Reverse flow leaves at z = 0, whose node 0 holds the gas of the first cell.
    const size_t outletNode = column.flowDirection == Column::FlowDirection::Reverse ? 1 : column.numberOfGridPoints;
    const size_t outlet = outletNode * column.numberOfComponents + comp;
    const double outletValue = gasPhase ? column.moleFraction[outlet] : column.concentration[outlet];
    tolerance = std::max(tolerance, std::abs((outletValue / feed) - 1.0));
  }
  return tolerance < 0.01;
}
}  // namespace

Breakthrough::Breakthrough(const InputReader& inputReader)
    : displayName(inputReader.displayName),
      carrierGasComponent(inputReader.carrierGasComponent),
      numberOfComponents(inputReader.components.size()),
      numberOfGridPoints(inputReader.numberOfGridPoints),
      writeInterval(inputReader.writeInterval),
      simulationTime(inputReader.simulationTime),
      autoSimulationTime(inputReader.autoSimulationTime),
      maxIsothermTerms(inputReader.maxIsothermTerms),
      appendOutput(inputReader.readColumnFile.has_value() && !inputReader.resetClock),
      column(inputReader),
      rk3(inputReader),
      ros34pw2(inputReader),
      cvode(inputReader),
      integrationScheme(BreakthroughIntegrationScheme(inputReader.breakthroughIntegrator))
{
  column.initialize();
  if (inputReader.readColumnFile.has_value())
  {
    const std::vector<double> feed(column.concentration.begin(),
                                   column.concentration.begin() + static_cast<std::ptrdiff_t>(numberOfComponents));
    const double feedTemperature = column.gasTemperature.empty() ? 0.0 : column.gasTemperature[0];
    const double stateTime = column.readJSON(*inputReader.readColumnFile);
    // With ResetClock a new experiment starts from the state, fed as the input says: node 0 holds the feed, which the
    // state would otherwise carry over from the run that wrote it (B-IO-22). A reverse feed enters at z = L.
    if (inputReader.resetClock && column.flowDirection == Column::FlowDirection::Forward)
    {
      std::copy(feed.begin(), feed.end(), column.concentration.begin());
      if (!column.gasTemperature.empty()) column.gasTemperature[0] = feedTemperature;
    }
    // Without ResetClock the run goes on from the time of the state, for SimulationTime, with its outputs on the same
    // time grid.
    if (!inputReader.resetClock)
    {
      time = stateTime;
      simulationTime += time;
      numberOfOutputs = static_cast<size_t>(std::floor(time / writeInterval + 1.0e-9));
    }
    // The file holds the state (Column::writeJSON): derived fields (velocity, pressure, equilibrium), then the rates
    // and the sink they feed back into.
    precompute(column, timings);
    computeDerivatives(column);
    precompute(column, timings);
  }

  quiet = inputReader.quiet;
  cvode.quiet = quiet;
  if (integrationScheme == BreakthroughIntegrationScheme::CVODE) cvode.initialize(column, time);
}

void Breakthrough::writeOutput()
{
  // The files are started here and not in the constructor, which would empty the results of an earlier run.
  if (!columnStream.is_open())
  {
    const bool append = appendOutput && std::filesystem::exists(outputPrefix + "column.data");
    const auto openMode = append ? std::ios_base::app : std::ios_base::trunc;
    componentStreams.clear();
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      componentStreams.emplace_back(outputPrefix + componentFileName(column, comp), openMode);
    }
    columnStream.open(outputPrefix + "column.data", openMode);
    if (!append) column.writeOutputHeader(componentStreams, columnStream);
    appendOutput = true;
  }

  column.writeJSON(outputPrefix + "column.json", time);
  column.writeOutput(componentStreams, columnStream, time);
  // A snapshot that did not reach its file (a component name with '/', a full disk) stops the run.
  columnStream.flush();
  if (!columnStream) throw std::runtime_error("Error: cannot write the output file 'column.data'");
  for (size_t comp = 0; comp < numberOfComponents; ++comp)
  {
    componentStreams[comp].flush();
    if (!componentStreams[comp])
    {
      throw std::runtime_error("Error: cannot write the output file '" + componentFileName(column, comp) + "'");
    }
  }

  if (!quiet)
  {
    std::print("Output {}, time: {:6.5f} [s]\n", numberOfOutputs, time);
    std::print("    Average number of mixture-prediction steps: {:6.5f}\n",
               column.iastPerformance.second == 0 ? 0.0
                                                  : static_cast<double>(column.iastPerformance.first) /
                                                        static_cast<double>(column.iastPerformance.second));
    // The continuity closures keep sum_j c_j at P/RT; a departure means the gas inventory is no longer consistent.
    if (const double deviation = column.idealGasDeviation(); deviation > 0.0)
    {
      std::print("    Max |R T sum(c) / P - 1|: {:.3e}\n", deviation);
      if (deviation > 1.0e-2 && !warnedIdealGasDeviation)
      {
        std::print("    Warning: R T sum(c) departs from the closure pressure by more than 1 %; the closures do "
                   "not follow changes of the pressure drop\n");
        warnedIdealGasDeviation = true;
      }
    }
  }
  std::fflush(stdout);
  if (afterOutput) afterOutput();
}

void Breakthrough::run()
{
  try
  {
    if (!appendOutput) writeOutput();
    bool finished = false;
    while (!finished)
    {
      finished = advanceToNextOutput();
      writeOutput();
    }
  }
  catch (const std::exception&)
  {
    column.writeJSON("failed_state.json", time);
    throw;
  }

  std::print("Final time: {:6.5f} [s]\n\n", time);
  timings.print();
  if (integrationScheme == BreakthroughIntegrationScheme::CVODE) cvode.printStatistics();
  if (integrationScheme == BreakthroughIntegrationScheme::ROS34PW2) ros34pw2.printStatistics();
}

bool Breakthrough::advanceTo(double endTime, Timing& accumulatedTimings, const StopResidual* stop)
{
  if (integrationScheme == BreakthroughIntegrationScheme::CVODE)
  {
    const bool stopped = cvode.advance(column, endTime, accumulatedTimings, stop);
    time = stopped ? cvode.currentTime : endTime;
    return stopped;
  }

  // Advances from start to end, or with singleStep by one step towards it, and returns the time reached.
  const auto advance = [&](double start, double end, bool singleStep)
  {
    if (integrationScheme == BreakthroughIntegrationScheme::ROS34PW2)
    {
      return ros34pw2.advance(column, start, end, accumulatedTimings, singleStep);
    }
    const double target = singleStep && start + (1.0 + 1.0e-6) * rk3.timeStep < end ? start + rk3.timeStep : end;
    rk3.advance(column, start, target, accumulatedTimings);
    return target;
  };
  if (stop == nullptr)
  {
    advance(time, endTime, false);
    time = endTime;
    return false;
  }

  // RK3 and ROS34PW2 are one-step methods: the step in which the residual turns non-negative is repeated from its
  // start, with its end bisected to the time at which the residual has just turned.
  while (time < endTime)
  {
    const std::vector<double> state(column.state);
    const std::vector<double> rates(column.stateDot);
    const double stepStart = time;
    time = advance(stepStart, endTime, true);
    if ((*stop)(time, column) < 0.0) continue;

    const auto repeatStepTo = [&](double end)
    {
      std::copy(state.begin(), state.end(), column.state.begin());
      std::copy(rates.begin(), rates.end(), column.stateDot.begin());
      column.advancePressureRamp(stepStart);
      precompute(column, accumulatedTimings);
      advance(stepStart, end, false);
    };
    double low = stepStart;
    const double tolerance = 1.0e-6 * (time - stepStart);
    while (time - low > tolerance)
    {
      const double middle = 0.5 * (low + time);
      repeatStepTo(middle);
      ((*stop)(middle, column) < 0.0 ? low : time) = middle;
    }
    repeatStepTo(time);
    return true;
  }
  return false;
}

bool Breakthrough::advanceToNextOutput()
{
  // Output times are computed from their index, so that they do not drift over a long run.
  const double nextOutputTime = static_cast<double>(numberOfOutputs + 1) * writeInterval;
  const bool reachesEnd = !autoSimulationTime && nextOutputTime >= simulationTime - 1.0e-9 * writeInterval;
  advanceTo(reachesEnd ? simulationTime : nextOutputTime, timings);
  ++numberOfOutputs;
  if (reachesEnd) return true;

  if (autoSimulationTime)
  {
    bool converged = false;
    if (column.reactions.empty())
    {
      converged = breakthroughConverged(column);
      if (converged) std::print("\nConvergence criteria reached, running 10% longer\n\n\n");
    }
    else
    {
      // RK3 and ROS34PW2 leave the rates of their last stage behind; CVODE has already evaluated them at the output
      // state.
      if (integrationScheme != BreakthroughIntegrationScheme::CVODE) computeDerivatives(column);
      converged = reactionAutoStopReached(column);
      if (converged) std::print("\nReaction convergence criteria reached, running 10% longer\n\n\n");
    }
    if (converged)
    {
      // 10% longer for display purposes, rounded up to a whole output interval.
      simulationTime = static_cast<double>(numberOfOutputs + (numberOfOutputs + 9) / 10) * writeInterval;
      autoSimulationTime = false;
    }
  }
  return false;
}

void Breakthrough::print() const
{
  std::print("{}", repr());
}

std::string Breakthrough::repr() const
{
  std::string result = std::format(
      "Column properties\n"
      "=======================================================\n"
      "Display-name:                          {}\n",
      displayName);
  result += column.repr();

  result += std::format(
      "Breakthrough settings\n"
      "=======================================================\n");
  result += std::format("Number of adsorbents:          {}\n", column.numberOfAdsorbents);
  result += std::format(
      "Simulation time:               {}\n"
      "Write interval:                {} [s]\n\n\n"
      "Integration details\n"
      "=======================================================\n",
      autoSimulationTime ? std::string{"auto"} : std::format("{} [s]", simulationTime), writeInterval);
  switch (integrationScheme)
  {
    case BreakthroughIntegrationScheme::SSP_RK:
      result += std::format("Time step:                     {} [s]\n", rk3.timeStep);
      break;
    case BreakthroughIntegrationScheme::CVODE:
      result += "Time step:                     adaptive (CVODE)\n";
      break;
    case BreakthroughIntegrationScheme::ROS34PW2:
      result += "Time step:                     adaptive (ROS34PW2)\n";
      break;
  }
  // Explicit and multibed grids are not uniform: the spacing is then given as its range.
  const auto [smallestSpacing, largestSpacing] = std::ranges::minmax(
      std::views::iota(size_t{1}, column.columnDistances.size()) |
      std::views::transform([&](size_t grid) { return gridSpacing(column.columnDistances, grid); }));
  result += std::format(
      "Number of column grid points:  {}\n"
      "Column spacing:                {} [m]\n\n\n",
      numberOfGridPoints,
      largestSpacing - smallestSpacing <= 1.0e-12 * largestSpacing
          ? std::format("{:.6g}", largestSpacing)
          : std::format("{:.6g} to {:.6g}", smallestSpacing, largestSpacing));

  result += std::format(
      "Adsorbent component data\n"
      "=======================================================\n"
      "maximum isotherm terms:        {}\n",
      maxIsothermTerms);
  for (size_t ads = 0; ads < column.numberOfAdsorbents; ++ads)
  {
    result += std::format("Adsorbent {}\n", ads);
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      result += std::format("{}\n", column.physisorptionMixtures[ads].components[comp].repr());
    }
  }

  return result;
}
