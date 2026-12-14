#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#include "inputreader.h"
#include "json.h"
#include "optimization.h"
#include "swing_adsorption.h"
#include "temporary_directory.h"

namespace
{
// The isothermal Skarstrom cycle of experiment T15 of Marx et al. on 10 cells, three times, with H2 as its product:
// feed pressurization, adsorption, counter-current blowdown, and a counter-current purge with the product.
nlohmann::json skarstromInput()
{
  std::ifstream input(std::filesystem::path{RUPTURA_SOURCE_DIR} / "tests/data/marx_t15_reference_settings.json");
  nlohmann::json data = nlohmann::json::parse(input);
  data["NumberOfGridPoints"] = 10;
  data["BreakthroughIntegrator"] = "ROS34PW2";
  data["SimulationType"] = "SwingAdsorption";
  data.erase("SimulationTime");
  data["energyBalance"] = false;
  data["InletPressure"] = 1.0e5;
  data["WriteInterval"] = 1000.0;
  data["NumberOfCycles"] = 3;
  const auto closed = [](double pressure)
  {
    return nlohmann::json{{"Name", "ProductEnd closed"},
                          {"ClosedEnd", "ProductEnd"},
                          {"InletPressure", pressure},
                          {"Duration", 30.0},
                          {"PressureRamp", {{"Shape", "Linear"}, {"TimeConstant", 20.0}}}};
  };
  data["SwingAdsorptionPhases"] = {
      closed(1.0e6),
      {{"Name", "Adsorption"}, {"InletPressure", 1.0e6}, {"ColumnEntranceVelocity", 0.03}, {"Duration", 60.0}},
      closed(1.0e5),
      {{"Name", "Purge"},
       {"InletPressure", 1.0e5},
       {"ColumnEntranceVelocity", 0.05},
       {"FlowDirection", "Reverse"},
       {"GasPhaseMolFractions", "Adsorption"},
       {"Duration", 60.0}}};
  data["Performance"] = {{"Product", "H2"}};
  return data;
}

// The same cycle with the time of adsorption and purge and the purge velocity to optimize, in a campaign of six
// experiments.
nlohmann::json campaignInput(size_t rounds, size_t workers)
{
  nlohmann::json data = skarstromInput();
  for (const size_t phase : {1U, 3U})
  {
    data["SwingAdsorptionPhases"][phase]["Duration"] = {{"Value", 60.0}, {"Optimize", {30.0, 90.0}}, {"Name", "time"}};
  }
  data["SwingAdsorptionPhases"][3]["ColumnEntranceVelocity"] = {{"value", 0.05}, {"optimize", {0.02, 0.2, "log"}}};
  data["Optimization"] = {{"Objectives", {"Productivity", "Recovery"}},
                          {"Constraint", {{"Purity", 0.9}}},
                          {"Rounds", rounds},
                          {"BatchSize", 2},
                          {"StartSize", 4},
                          {"Workers", workers},
                          {"Seed", 7}};
  return data;
}

InputReader readInput(const nlohmann::json& data)
{
  const std::filesystem::path path = testTemporaryDirectory() / "ruptura_optimization.json";
  std::ofstream(path) << data;
  return InputReader(path.string());
}

std::string readFile(const std::filesystem::path& path)
{
  std::ifstream file(path);
  return {std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
}
}  // namespace

TEST(CyclePerformance, IsTheProductOfTheStreamAmountsOverTheFeedAndTheAdsorbent)
{
  nlohmann::json data = skarstromInput();
  data["NumberOfCycles"] = 60;
  data["CyclicSteadyState"] = {{"Tolerance", 2.0e-3}, {"ConsecutiveCycles", 2}};
  const InputReader reader = readInput(data);
  WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_cycle_performance");
  SwingAdsorption swing(reader);
  swing.breakthrough.quiet = true;
  swing.run();
  EXPECT_TRUE(swing.steadyStateReached);

  // The last cycle by hand: the product leaves at z = L in the adsorption, the purge takes its gas at z = L from it,
  // and the feed enters at z = 0, in the pressurization and the adsorption.
  const size_t n = swing.breakthrough.column.numberOfComponents;
  const size_t hydrogen = 3;
  const auto record = swing.phaseRecords.end() - 4;
  const std::vector<double>& adsorption = record[1].streamAmounts;
  const double out = adsorption[3 * n + hydrogen];
  const double total = std::reduce(adsorption.begin() + static_cast<std::ptrdiff_t>(3 * n), adsorption.end());
  const double net = out - record[3].streamAmounts[2 * n + hydrogen];
  const double fed = record[0].streamAmounts[hydrogen] + adsorption[hydrogen];
  const double adsorbent = (1.0 - reader.columnVoidFraction) * reader.particleDensity * reader.columnLength;
  const std::array<double, 5> performance = swing.performance();
  EXPECT_NEAR(performance[0], out / total, 1.0e-12);
  EXPECT_NEAR(performance[1], net / fed, 1.0e-12);
  EXPECT_NEAR(performance[2], net / (adsorbent * 180.0), 1.0e-9 * performance[2]);
  EXPECT_GT(performance[0], 0.5);
  EXPECT_GT(performance[1], 0.0);
  EXPECT_LT(performance[1], 1.0);
  EXPECT_EQ(performance[3], 0.0);  // isothermal, and no ExhaustPressure
  EXPECT_EQ(performance[4], 0.0);

  // CO2 as the product of the blowdown, which leaves at z = 0: the purge leaves there as well and is not counted.
  data["Performance"] = {{"product", "co2"}, {"end", "feedend"}, {"phases", {"productend CLOSED"}}};
  swing.performanceSpec = readInput(data).performance;
  EXPECT_EQ(swing.performanceSpec.phases, std::vector<std::string>{"ProductEnd closed"});
  const std::vector<double>& blowdown = record[2].streamAmounts;
  const double blownDown = std::reduce(blowdown.begin() + static_cast<std::ptrdiff_t>(n),
                                       blowdown.begin() + static_cast<std::ptrdiff_t>(2 * n));
  EXPECT_NEAR(swing.performance()[0], blowdown[n + 1] / blownDown, 1.0e-12);
}

TEST(OptimizationInput, ReadsMarkedParametersAtTheirValueAndRejectsWhatDoesNotFit)
{
  const InputReader plain = readInput(skarstromInput());
  const InputReader marked = readInput(campaignInput(1, 2));
  // A marked parameter is read at its Value: the input runs by itself as the one without the marks does.
  EXPECT_EQ(marked.swingAdsorptionPhases[1].duration, plain.swingAdsorptionPhases[1].duration);
  EXPECT_EQ(marked.swingAdsorptionPhases[3].columnEntranceVelocity,
            plain.swingAdsorptionPhases[3].columnEntranceVelocity);
  // The two durations with one Name are one variable; the velocity is named by its place in the input.
  ASSERT_EQ(marked.optimizationVariables.size(), 2U);
  EXPECT_EQ(marked.optimizationVariables[0].name, "time");
  EXPECT_EQ(marked.optimizationVariables[0].paths,
            (std::vector<std::string>{"/SwingAdsorptionPhases/1/Duration", "/SwingAdsorptionPhases/3/Duration"}));
  EXPECT_EQ(marked.optimizationVariables[0].lower, 30.0);
  EXPECT_EQ(marked.optimizationVariables[0].upper, 90.0);
  EXPECT_FALSE(marked.optimizationVariables[0].logarithmic);
  EXPECT_EQ(marked.optimizationVariables[1].name, "/SwingAdsorptionPhases/3/ColumnEntranceVelocity");
  EXPECT_TRUE(marked.optimizationVariables[1].logarithmic);
  ASSERT_TRUE(marked.optimization.has_value());
  EXPECT_EQ(marked.optimization->objectives, (std::array<size_t, 2>{2, 1}));
  EXPECT_EQ(marked.optimization->constraints, std::vector<size_t>{0});
  EXPECT_EQ(marked.optimization->constraintTargets, std::vector<double>{0.9});
  EXPECT_FALSE(marked.optimization->asynchronous);
  nlohmann::json netProduct = campaignInput(1, 2);
  netProduct["Optimization"]["Constraint"]["Recovery"] = 0;
  netProduct["Optimization"]["asynchronous"] = true;
  const InputReader twoConstraints = readInput(netProduct);
  EXPECT_EQ(twoConstraints.optimization->constraints, (std::vector<size_t>{0, 1}));
  EXPECT_EQ(twoConstraints.optimization->constraintTargets, (std::vector<double>{0.9, 0.0}));
  EXPECT_TRUE(twoConstraints.optimization->asynchronous);
  EXPECT_EQ(marked.optimization->startSize, 4U);
  EXPECT_FALSE(plain.optimization.has_value());
  EXPECT_TRUE(plain.streamAmounts);  // Performance needs the stream amounts

  const auto rejected = [](const std::function<void(nlohmann::json&)>& change)
  {
    nlohmann::json data = campaignInput(1, 2);
    change(data);
    EXPECT_THROW(readInput(data), std::runtime_error) << data.dump();
  };
  rejected([](nlohmann::json& data) { data["ColumnLength"] = {{"Value", 1.2}, {"Optimize", {2.0, 3.0}}}; });
  rejected([](nlohmann::json& data) { data["ColumnLength"] = {{"Value", 1.2}, {"Optimize", {0.0, 3.0, "Log"}}}; });
  rejected([](nlohmann::json& data) { data["ColumnLength"] = {{"Value", 1.2}, {"Optimize", {1.0}}}; });
  rejected([](nlohmann::json& data) { data["ColumnLength"] = {{"Value", 1.2}, {"Optimize", {1.0, 2.0}}, {"Law", 1}}; });
  rejected([](nlohmann::json& data) { data["SwingAdsorptionPhases"][3]["Duration"]["Value"] = 50.0; });
  rejected([](nlohmann::json& data) { data.erase("Performance"); });
  rejected([](nlohmann::json& data) { data["Performance"]["Product"] = "Argon"; });
  rejected([](nlohmann::json& data) { data["Performance"]["Phases"] = {"Rinse"}; });
  rejected([](nlohmann::json& data) { data["Optimization"]["Objectives"] = {"Recovery", "Recovery"}; });
  rejected([](nlohmann::json& data) { data["Optimization"]["Objectives"] = {"Recovery", "Yield"}; });
  rejected([](nlohmann::json& data) { data["Optimization"]["Constraint"] = {{"Purity", 1.0}}; });
  rejected([](nlohmann::json& data) { data["Optimization"]["Constraint"] = {{"Recovery", -0.1}}; });
  rejected([](nlohmann::json& data) { data["Optimization"]["Constraint"] = {{"Purity", 0.9}, {"PURITY", 0.99}}; });
  rejected([](nlohmann::json& data) { data["Optimization"]["Batch"] = 4; });
  rejected(
      [](nlohmann::json& data)
      {
        data["SwingAdsorptionPhases"][1]["Duration"] = 60.0;
        data["SwingAdsorptionPhases"][3]["Duration"] = 60.0;
        data["SwingAdsorptionPhases"][3]["ColumnEntranceVelocity"] = 0.05;
      });
}

TEST(BayesianOptimization, ParetoFrontAndHypervolumeOfAKnownSet)
{
  const std::vector<std::array<double, 2>> points{{1.0, 3.0}, {2.0, 2.0}, {3.0, 1.0}, {1.5, 1.5}, {2.0, 1.0}};
  EXPECT_EQ(BayesianOptimization::paretoFront(points), (std::vector<bool>{true, true, true, false, false}));
  // The staircase of the front above (0, 0): 3 x 1 + 2 x (2 - 1) + 1 x (3 - 2); above (1, 1) only (2, 2) counts.
  EXPECT_DOUBLE_EQ(BayesianOptimization::hypervolume(points, {0.0, 0.0}), 6.0);
  EXPECT_DOUBLE_EQ(BayesianOptimization::hypervolume(points, {1.0, 1.0}), 1.0);
}

TEST(BayesianOptimization, ABatchStaysInTheCubeSpreadsAndIsTheSameForTheSameSeed)
{
  const std::vector<std::vector<double>> inputs = BayesianOptimization::spaceFilling(20, 3, 1);
  std::vector<std::array<double, 2>> objectives;
  std::vector<std::vector<double>> constraint;
  for (const std::vector<double>& input : inputs)
  {
    EXPECT_TRUE(std::ranges::all_of(input, [](double value) { return value >= 0.0 && value < 1.0; }));
    objectives.push_back({input[0], 1.0 - input[0] + 0.1 * input[1]});
    constraint.push_back({3.0 * input[2]});
  }
  for (const bool constrained : {true, false})
  {
    const auto propose = [&](size_t seed)
    {
      return constrained ? BayesianOptimization::proposeBatch(inputs, objectives, constraint, {1.5}, 4, seed)
                         : BayesianOptimization::proposeBatch(inputs, objectives, {}, {}, 4, seed);
    };
    const std::vector<std::vector<double>> batch = propose(5);
    ASSERT_EQ(batch.size(), 4U);
    for (size_t first = 0; first < batch.size(); ++first)
    {
      ASSERT_EQ(batch[first].size(), 3U);
      EXPECT_TRUE(std::ranges::all_of(batch[first], [](double value) { return value >= 0.0 && value <= 1.0; }));
      for (size_t second = 0; second < first; ++second)
      {
        double distance = 0.0;
        for (size_t k = 0; k < 3; ++k) distance += std::pow(batch[first][k] - batch[second][k], 2);
        EXPECT_GT(std::sqrt(distance), 1.0e-3);
      }
    }
    EXPECT_EQ(propose(5), batch);
    EXPECT_NE(propose(6), batch);
  }

  // A setup that still runs is believed as the first of the batch is: the next setup is the second of the batch.
  const auto batch = BayesianOptimization::proposeBatch(inputs, objectives, constraint, {1.5}, 2, 5);
  EXPECT_EQ(BayesianOptimization::proposeBatch(inputs, objectives, constraint, {1.5}, 1, 5, {batch[0]}).front(),
            batch[1]);
}

TEST(BayesianOptimization, MovesASetupNextToABoundOntoIt)
{
  // Both objectives grow towards the corner (1, 1) of the square, where the candidates and the simplex do not reach.
  const std::vector<std::vector<double>> inputs = BayesianOptimization::spaceFilling(12, 2, 4);
  std::vector<std::array<double, 2>> objectives;
  for (const std::vector<double>& x : inputs) objectives.push_back({x[0] + 0.2 * x[1], x[1] + 0.2 * x[0]});
  const std::vector<std::vector<double>> batch = BayesianOptimization::proposeBatch(inputs, objectives, {}, {}, 2, 1);
  EXPECT_TRUE(std::ranges::any_of(batch, [](const std::vector<double>& x)
                                  { return std::ranges::any_of(x, [](double value) { return value == 1.0; }); }));
}

TEST(BayesianOptimization, FindsAConstrainedParetoFrontThatSpaceFillingSetupsOfTheSameNumberMiss)
{
  // Two objectives with their best values at opposite corners of a square of which two constraints leave a quarter.
  const auto objectivesAt = [](const std::vector<double>& x)
  { return std::array<double, 2>{-std::hypot(x[0] - 0.9, x[1] - 0.9), -std::hypot(x[0] - 0.6, x[1] - 0.95)}; };
  const auto hypervolumeOf = [&](const std::vector<std::vector<double>>& setups)
  {
    std::vector<std::array<double, 2>> feasible;
    for (const std::vector<double>& x : setups)
    {
      if (x[0] >= 0.5 && x[1] >= 0.5) feasible.push_back(objectivesAt(x));
    }
    return BayesianOptimization::hypervolume(feasible, {-0.5, -0.5});
  };

  std::vector<std::vector<double>> setups = BayesianOptimization::spaceFilling(8, 2, 3);
  for (size_t round = 1; round <= 4; ++round)
  {
    std::vector<std::array<double, 2>> objectives;
    for (const std::vector<double>& x : setups) objectives.push_back(objectivesAt(x));
    for (const std::vector<double>& x :
         BayesianOptimization::proposeBatch(setups, objectives, setups, {0.5, 0.5}, 4, round))
    {
      setups.push_back(x);
    }
  }
  ASSERT_EQ(setups.size(), 24U);
  // The front runs between the two best points: the whole square above the reference has an area of 0.25.
  EXPECT_GT(hypervolumeOf(setups), 1.1 * hypervolumeOf(BayesianOptimization::spaceFilling(24, 2, 3)));
  EXPECT_GT(hypervolumeOf(setups), 0.17);
}

TEST(Optimization, RunsItsExperimentsSideBySideAndContinuesAsACampaignInOneGo)
{
  const auto run = [](const std::string& directory, size_t rounds, size_t workers)
  {
    WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / directory);
    std::ofstream("simulation.json") << campaignInput(rounds, workers);
    Optimization optimization("simulation.json");
    optimization.run();
    return optimization;
  };
  // Four start experiments and one batch of two, then one batch more from the lab notebook.
  const Optimization first = run("ruptura_optimization_continued", 1, 2);
  ASSERT_EQ(first.experiments.size(), 6U);
  const Optimization continued = run("ruptura_optimization_continued", 2, 2);
  const Optimization inOneGo = run("ruptura_optimization_in_one_go", 2, 1);
  ASSERT_EQ(continued.experiments.size(), 8U);
  // The same experiments from one worker as from two at a time, and from a campaign that continued.
  EXPECT_EQ(readFile(testTemporaryDirectory() / "ruptura_optimization_continued/experiments.csv"),
            readFile(testTemporaryDirectory() / "ruptura_optimization_in_one_go/experiments.csv"));

  // The first experiment is the input at its Values, and its directory holds an input that runs by itself.
  const std::filesystem::path directory = testTemporaryDirectory() / "ruptura_optimization_continued";
  EXPECT_EQ(continued.experiments[0].setup, (std::vector<double>{60.0, 0.05}));
  EXPECT_EQ(continued.experiments[0].status, "finished");
  const nlohmann::json input = nlohmann::json::parse(readFile(directory / "round_00/experiment_000/simulation.json"));
  EXPECT_FALSE(input.contains("Optimization"));
  EXPECT_EQ(input["SwingAdsorptionPhases"][1]["Duration"], 60.0);
  const nlohmann::json last = nlohmann::json::parse(readFile(directory / "round_02/experiment_007/simulation.json"));
  EXPECT_EQ(last["SwingAdsorptionPhases"][1]["Duration"], continued.experiments[7].setup[0]);
  EXPECT_EQ(last["SwingAdsorptionPhases"][3]["Duration"], continued.experiments[7].setup[0]);
  EXPECT_TRUE(std::filesystem::exists(directory / "round_02/experiment_007/phases.data"));
  WorkingDirectoryGuard workingDirectory(testTemporaryDirectory() / "ruptura_optimization_by_itself");
  const InputReader reader((directory / "round_00/experiment_000/simulation.json").string(), true);
  SwingAdsorption swing(reader);
  swing.run();
  EXPECT_EQ(swing.performance(), continued.experiments[0].performance);

  for (const Optimization::Experiment& experiment : continued.experiments)
  {
    EXPECT_GE(experiment.setup[0], 30.0);
    EXPECT_LE(experiment.setup[0], 90.0);
    EXPECT_GE(experiment.setup[1], 0.02);
    EXPECT_LE(experiment.setup[1], 0.2);
    EXPECT_NE(experiment.status, "failed");
  }
  const std::vector<bool> front = continued.front();
  EXPECT_GE(std::count(front.begin(), front.end(), true), 1);

  // Asynchronous: one batch of two after the start, the second proposed while the first runs.
  nlohmann::json asynchronous = campaignInput(1, 2);
  asynchronous["Optimization"]["Asynchronous"] = true;
  WorkingDirectoryGuard asynchronousDirectory(testTemporaryDirectory() / "ruptura_optimization_asynchronous");
  std::filesystem::remove("experiments.csv");
  std::ofstream("simulation.json") << asynchronous;
  Optimization campaign("simulation.json");
  campaign.run();
  ASSERT_EQ(campaign.experiments.size(), 6U);
  EXPECT_EQ(campaign.experiments[5].round, 1U);
  EXPECT_TRUE(std::ranges::none_of(campaign.experiments, [](const Optimization::Experiment& experiment)
                                   { return experiment.status == "pending" || experiment.status == "failed"; }));
  EXPECT_NE(campaign.experiments[4].setup, campaign.experiments[5].setup);

  // A parameter that the reader wants as a whole number fails in every experiment, which ends the campaign.
  std::filesystem::current_path(testTemporaryDirectory() / "ruptura_optimization_by_itself");
  nlohmann::json wrong = campaignInput(1, 2);
  wrong["NumberOfGridPoints"] = {{"Value", 10}, {"Optimize", {8, 12}}};
  std::ofstream("simulation.json") << wrong;
  EXPECT_THROW(Optimization("simulation.json").run(), std::runtime_error);

  // The lab notebook of other parameters is not continued.
  std::filesystem::current_path(directory);
  nlohmann::json other = campaignInput(2, 2);
  other["ColumnLength"] = {{"Value", 1.2}, {"Optimize", {1.0, 2.0}}};
  std::ofstream("simulation.json") << other;
  EXPECT_THROW(Optimization("simulation.json").run(), std::runtime_error);
}
