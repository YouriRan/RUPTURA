#include "optimization.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <condition_variable>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <limits>
#include <mutex>
#include <numbers>
#include <numeric>
#include <optional>
#include <print>
#include <random>
#include <ranges>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <utility>

#include "swing_adsorption.h"

namespace
{
using Point = std::vector<double>;

// Uniform in [0, 1): the same numbers with every standard library, which std::uniform_real_distribution does not give.
double uniform(std::mt19937_64& engine) { return static_cast<double>(engine() >> 11) * 0x1.0p-53; }

double normalDistribution(double z) { return 0.5 * std::erfc(-z / std::numbers::sqrt2); }

// Nelder-Mead minimum of a function inside a box, from a simplex of the given size at start.
std::pair<Point, double> minimize(const std::function<double(const Point&)>& function, const Point& start, double step,
                                  const Point& lower, const Point& upper, size_t evaluations)
{
  using Vertex = std::pair<double, Point>;
  const size_t n = start.size();
  const auto evaluate = [&](Point point)
  {
    for (size_t i = 0; i < n; ++i) point[i] = std::clamp(point[i], lower[i], upper[i]);
    const double value = function(point);
    return Vertex{value, std::move(point)};
  };
  std::vector<Vertex> simplex{evaluate(start)};
  for (size_t i = 0; i < n; ++i)
  {
    Point point = start;
    point[i] += point[i] + step <= upper[i] ? step : -step;
    simplex.push_back(evaluate(std::move(point)));
  }
  for (size_t used = n + 1; used < evaluations;)
  {
    std::ranges::sort(simplex, {}, &Vertex::first);
    const Vertex& worst = simplex.back();
    if (worst.first - simplex.front().first <= 1.0e-6 * std::abs(simplex.front().first)) break;
    Point centroid(n, 0.0);
    for (size_t vertex = 0; vertex < n; ++vertex)
    {
      for (size_t i = 0; i < n; ++i) centroid[i] += simplex[vertex].second[i] / static_cast<double>(n);
    }
    const auto along = [&](double factor)
    {
      Point point(n);
      for (size_t i = 0; i < n; ++i) point[i] = centroid[i] + factor * (worst.second[i] - centroid[i]);
      ++used;
      return evaluate(std::move(point));
    };
    Vertex reflected = along(-1.0);
    if (reflected.first < simplex.front().first)
    {
      Vertex expanded = along(-2.0);
      simplex.back() = expanded.first < reflected.first ? std::move(expanded) : std::move(reflected);
    }
    else if (reflected.first < simplex[n - 1].first)
    {
      simplex.back() = std::move(reflected);
    }
    else
    {
      Vertex contracted = along(reflected.first < worst.first ? -0.5 : 0.5);
      if (contracted.first < std::min(reflected.first, worst.first))
      {
        simplex.back() = std::move(contracted);
        continue;
      }
      for (size_t vertex = 1; vertex <= n; ++vertex)  // shrink towards the best vertex
      {
        Point point = simplex[vertex].second;
        for (size_t i = 0; i < n; ++i) point[i] = 0.5 * (point[i] + simplex.front().second[i]);
        simplex[vertex] = evaluate(std::move(point));
        ++used;
      }
    }
  }
  const auto best = std::ranges::min_element(simplex, {}, &Vertex::first);
  return {best->second, best->first};
}

/**
 * Zero-mean Gaussian process on standardized targets with a squared-exponential kernel and a length scale per variable.
 *
 * The hyperparameters maximize the marginal likelihood times a log-normal prior on the length scales around half the
 * unit cube: with a few tens of points in seven or eight dimensions, the likelihood alone can explain the data with
 * one very short length scale and call the other variables irrelevant.
 */
class GaussianProcess
{
 public:
  GaussianProcess(std::vector<Point> points, const std::vector<double>& values) : inputs(std::move(points))
  {
    const double count = static_cast<double>(values.size());
    mean = std::reduce(values.begin(), values.end()) / count;
    double squares = 0.0;
    for (const double value : values) squares += (value - mean) * (value - mean);
    scale = squares > 0.0 ? std::sqrt(squares / count) : 1.0;
    for (const double value : values) targets.push_back((value - mean) / scale);

    // log length scales, log signal variance, log noise variance
    const size_t d = inputs.front().size();
    Point start(d + 2, std::log(0.5));
    Point lower(d + 2, std::log(0.03));
    Point upper(d + 2, std::log(5.0));
    start[d] = 0.0;
    lower[d] = std::log(0.05);
    upper[d] = std::log(20.0);
    start[d + 1] = std::log(1.0e-3);
    lower[d + 1] = std::log(1.0e-6);
    upper[d + 1] = std::log(0.1);
    Point longer = start;
    for (size_t i = 0; i < d; ++i) longer[i] += 1.0;
    const auto likelihood = [this](const Point& candidate) { return negativeLogLikelihood(candidate); };
    const auto first = minimize(likelihood, start, 0.5, lower, upper, 40 * (d + 2));
    const auto second = minimize(likelihood, longer, 0.5, lower, upper, 40 * (d + 2));
    if (!set(first.second <= second.second ? first.first : second.first) && !set(start))
    {
      throw std::runtime_error("Error: the surrogate model of the optimization has no fit to the results so far\n");
    }
  }

  /// Mean and standard deviation at a point, in the units of the values.
  [[nodiscard]] std::pair<double, double> predict(const Point& point) const
  {
    const size_t n = inputs.size();
    std::vector<double> cross(n);
    double predicted = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
      cross[i] = kernel(point, inputs[i]);
      predicted += cross[i] * weights[i];
    }
    double explained = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
      for (size_t k = 0; k < i; ++k) cross[i] -= factor[i * n + k] * cross[k];
      cross[i] /= factor[i * n + i];
      explained += cross[i] * cross[i];
    }
    return {mean + scale * predicted, scale * std::sqrt(std::max(variance - explained, 1.0e-12))};
  }

  /// Adds an observation of value at point, with the same hyperparameters.
  void believe(const Point& point, double value)
  {
    inputs.push_back(point);
    targets.push_back((value - mean) / scale);
    set(Point{parameters});
  }

 private:
  [[nodiscard]] double kernel(const Point& first, const Point& second) const
  {
    double distance = 0.0;
    for (size_t i = 0; i < first.size(); ++i)
    {
      const double difference = (first[i] - second[i]) / lengths[i];
      distance += difference * difference;
    }
    return variance * std::exp(-0.5 * distance);
  }

  // The Cholesky factor of the kernel matrix and the weights of the targets; false where it is not positive definite.
  bool set(const Point& candidate)
  {
    const size_t n = inputs.size();
    const size_t d = inputs.front().size();
    parameters = candidate;
    lengths.resize(d);
    for (size_t i = 0; i < d; ++i) lengths[i] = std::exp(parameters[i]);
    variance = std::exp(parameters[d]);
    const double noise = std::exp(parameters[d + 1]);
    factor.assign(n * n, 0.0);
    for (size_t i = 0; i < n; ++i)
    {
      for (size_t j = 0; j <= i; ++j)
      {
        double sum = kernel(inputs[i], inputs[j]) + (i == j ? noise + 1.0e-10 : 0.0);
        for (size_t k = 0; k < j; ++k) sum -= factor[i * n + k] * factor[j * n + k];
        if (i == j && !(sum > 0.0)) return false;
        factor[i * n + j] = i == j ? std::sqrt(sum) : sum / factor[j * n + j];
      }
    }
    weights = targets;
    for (size_t i = 0; i < n; ++i)
    {
      for (size_t k = 0; k < i; ++k) weights[i] -= factor[i * n + k] * weights[k];
      weights[i] /= factor[i * n + i];
    }
    for (size_t i = n; i-- > 0;)
    {
      for (size_t k = i + 1; k < n; ++k) weights[i] -= factor[k * n + i] * weights[k];
      weights[i] /= factor[i * n + i];
    }
    return true;
  }

  double negativeLogLikelihood(const Point& candidate)
  {
    if (!set(candidate)) return 1.0e10;
    const size_t n = inputs.size();
    double value = 0.0;
    for (size_t i = 0; i < n; ++i) value += 0.5 * targets[i] * weights[i] + std::log(factor[i * n + i]);
    for (size_t i = 0; i < lengths.size(); ++i)
    {
      value += 0.5 * (candidate[i] - std::log(0.5)) * (candidate[i] - std::log(0.5));
    }
    return value;
  }

  std::vector<Point> inputs;
  std::vector<double> targets;
  double mean{0.0};
  double scale{1.0};
  Point parameters;
  std::vector<double> lengths;
  double variance{1.0};
  std::vector<double> factor;
  std::vector<double> weights;
};

/**
 * What the brain gets of the lab notebook: the two objectives, both to maximize, and the constraints with their
 * targets.
 *
 * Heat and Work count with a minus sign. A recovery or productivity below zero, of a cycle that uses more product than
 * it makes, counts as zero: keeping its negative value sends the batches to the bounds of the cube. A Purity bound is
 * taken in nines, -log10(1 - purity), up to one nine above the target: what lies far above it only distorts the
 * surrogate. A run short of its bounds keeps of its objectives the product of the fourth powers of the shares of the
 * bounds that it reached, so that cycles far off do not pull the batch to them, while those close to the boundary,
 * where the Pareto front lies, still count. A failed run counts as the worst of the others.
 */
struct Scores
{
  std::vector<std::array<double, 2>> objectives;
  std::vector<std::vector<double>> constraints;  ///< One row per experiment, with a value per constraint.
  std::vector<double> targets;                   ///< One per constraint; empty without constraints.
};

Scores scoresOf(const std::vector<Optimization::Experiment>& experiments, const InputReader::Optimization& settings)
{
  const double notANumber = std::numeric_limits<double>::quiet_NaN();
  const auto worstInPlaceOfMissing = [](auto&& values)
  {
    double worst = std::numeric_limits<double>::infinity();
    for (const double value : values) worst = std::isfinite(value) ? std::min(worst, value) : worst;
    for (double& value : values) value = std::isfinite(value) ? value : (std::isfinite(worst) ? worst : 0.0);
  };

  Scores scores;
  for (const Optimization::Experiment& experiment : experiments)
  {
    const bool failed = experiment.status == "failed";
    std::array<double, 2>& objectives = scores.objectives.emplace_back();
    for (size_t k = 0; k < 2; ++k)
    {
      const size_t which = settings.objectives[k];
      const double value = failed ? notANumber : experiment.performance[which];
      objectives[k] = which >= 3 ? -value : (which >= 1 ? std::max(value, 0.0) : value);
    }
    std::vector<double>& constraints = scores.constraints.emplace_back();
    for (size_t c = 0; c < settings.constraints.size(); ++c)
    {
      const size_t which = settings.constraints[c];
      const double value = failed ? notANumber : experiment.performance[which];
      if (which == 0)
      {
        const double impurity =
            std::max(1.0 - std::clamp(value, 0.0, 1.0), 0.1 * (1.0 - settings.constraintTargets[c]));
        constraints.push_back(failed ? 0.0 : -std::log10(impurity));
      }
      else
      {
        constraints.push_back(which >= 3 ? -value : value);
      }
    }
  }
  for (size_t k = 0; k < 2; ++k)
  {
    worstInPlaceOfMissing(scores.objectives | std::views::transform([k](auto& row) -> double& { return row[k]; }));
  }
  for (size_t c = 0; c < settings.constraints.size(); ++c)
  {
    worstInPlaceOfMissing(scores.constraints | std::views::transform([c](auto& row) -> double& { return row[c]; }));
    const size_t which = settings.constraints[c];
    const double bound = settings.constraintTargets[c];
    scores.targets.push_back(which == 0 ? -std::log10(1.0 - bound) : (which >= 3 ? -bound : bound));
  }

  for (size_t row = 0; row < experiments.size(); ++row)
  {
    double kept = 1.0;
    for (size_t c = 0; c < scores.targets.size(); ++c)
    {
      const double reached = scores.constraints[row][c];
      const double target = scores.targets[c];
      if (reached >= target) continue;
      const double share = target > 0.0 ? std::max(reached, 0.0) / target : target / reached;
      kept *= share * share * share * share;
    }
    kept = std::max(kept, 1.0e-6);
    for (double& objective : scores.objectives[row]) objective = objective >= 0.0 ? objective * kept : objective / kept;
  }
  return scores;
}
}  // namespace

std::vector<std::vector<double>> BayesianOptimization::spaceFilling(size_t numberOfPoints, size_t dimensions,
                                                                    size_t seed)
{
  // shortcut: Halton points fill the cube less evenly beyond some ten variables; a Sobol sequence for more.
  std::mt19937_64 engine(seed);
  std::vector<size_t> primes;
  for (size_t candidate = 2; primes.size() < dimensions; ++candidate)
  {
    if (std::ranges::none_of(primes, [&](size_t prime) { return candidate % prime == 0; })) primes.push_back(candidate);
  }
  Point shift(dimensions);
  for (double& value : shift) value = uniform(engine);
  std::vector<Point> points(numberOfPoints, Point(dimensions));
  for (size_t point = 0; point < numberOfPoints; ++point)
  {
    for (size_t k = 0; k < dimensions; ++k)
    {
      double inverse = shift[k];
      double fraction = 1.0;
      for (size_t index = point + 1; index > 0; index /= primes[k])
      {
        fraction /= static_cast<double>(primes[k]);
        inverse += fraction * static_cast<double>(index % primes[k]);
      }
      points[point][k] = inverse - std::floor(inverse);
    }
  }
  return points;
}

std::vector<bool> BayesianOptimization::paretoFront(const std::vector<std::array<double, 2>>& objectives)
{
  std::vector<bool> front;
  for (const std::array<double, 2>& point : objectives)
  {
    front.push_back(std::ranges::none_of(objectives, [&](const std::array<double, 2>& other)
                                         { return other[0] >= point[0] && other[1] >= point[1] && other != point; }));
  }
  return front;
}

double BayesianOptimization::hypervolume(const std::vector<std::array<double, 2>>& objectives,
                                         std::array<double, 2> reference)
{
  std::vector<std::array<double, 2>> points;
  for (const std::array<double, 2>& point : objectives)
  {
    if (point[0] > reference[0] && point[1] > reference[1]) points.push_back(point);
  }
  std::ranges::sort(points, std::greater{});
  double area = 0.0;
  double highest = reference[1];
  for (const std::array<double, 2>& point : points)
  {
    if (point[1] <= highest) continue;
    area += (point[0] - reference[0]) * (point[1] - highest);
    highest = point[1];
  }
  return area;
}

std::vector<std::vector<double>> BayesianOptimization::proposeBatch(const std::vector<std::vector<double>>& inputs,
                                                                    std::vector<std::array<double, 2>> objectives,
                                                                    std::vector<std::vector<double>> constraints,
                                                                    const std::vector<double>& targets,
                                                                    size_t batchSize, size_t seed,
                                                                    const std::vector<std::vector<double>>& pending)
{
  const size_t m = targets.size();
  if (m == 0) constraints.assign(inputs.size(), {});
  const size_t d = inputs.front().size();
  std::mt19937_64 engine(seed);
  const auto column = [](const auto& rows, size_t k)
  {
    std::vector<double> values;
    for (const auto& row : rows) values.push_back(row[k]);
    return values;
  };
  std::array<GaussianProcess, 2> objectiveModels{GaussianProcess(inputs, column(objectives, 0)),
                                                 GaussianProcess(inputs, column(objectives, 1))};
  std::vector<GaussianProcess> constraintModels;
  for (size_t c = 0; c < m; ++c) constraintModels.emplace_back(inputs, column(constraints, c));
  const std::vector<Point> candidates = spaceFilling(4096, d, engine());
  const Point zeros(d, 0.0);
  const Point ones(d, 1.0);
  const auto feasibility = [&](const Point& point)
  {
    double probability = 1.0;
    for (size_t c = 0; c < m; ++c)
    {
      const auto [predicted, deviation] = constraintModels[c].predict(point);
      probability *= normalDistribution((predicted - targets[c]) / deviation);
    }
    return probability;
  };
  // E[max(y - a, 0)] of a normal y; zero for a at infinity.
  const auto expectedExcess = [](double mean, double deviation, double a)
  {
    if (std::isinf(a)) return 0.0;
    const double z = (mean - a) / deviation;
    return deviation * (z * normalDistribution(z) + std::exp(-0.5 * z * z) / std::sqrt(2.0 * std::numbers::pi));
  };

  std::vector<Point> batch;
  for (size_t step = 0; batch.size() < batchSize; ++step)
  {
    Point best;
    if (step < pending.size())
    {
      best = pending[step];  // still running: believed as a setup of the batch is
    }
    else
    {
      std::vector<std::array<double, 2>> feasible;
      for (size_t row = 0; row < objectives.size(); ++row)
      {
        bool meets = true;
        for (size_t c = 0; c < m; ++c) meets &= constraints[row][c] >= targets[c];
        if (meets) feasible.push_back(objectives[row]);
      }
      std::function<double(const Point&)> acquisition = feasibility;
      if (!feasible.empty())
      {
        // The area that the feasible setups leave undominated above the reference point, as strips (lower, upper]
        // of the first objective above a height of the second, from the front sorted by the first objective.
        std::array<double, 2> low = feasible.front();
        std::array<double, 2> high = feasible.front();
        for (const std::array<double, 2>& row : feasible)
        {
          for (size_t k = 0; k < 2; ++k)
          {
            low[k] = std::min(low[k], row[k]);
            high[k] = std::max(high[k], row[k]);
          }
        }
        const std::vector<bool> optimal = paretoFront(feasible);
        std::vector<std::array<double, 2>> front;
        for (size_t row = 0; row < feasible.size(); ++row)
        {
          if (optimal[row]) front.push_back(feasible[row]);
        }
        std::ranges::sort(front);
        // Below the worst feasible value by a tenth of the range, so that the ends of the front can still gain.
        double left = low[0] - 0.1 * (high[0] - low[0]);
        std::vector<std::array<double, 3>> strips;
        for (const std::array<double, 2>& point : front)
        {
          strips.push_back({left, point[0], point[1]});
          left = point[0];
        }
        strips.push_back({left, std::numeric_limits<double>::infinity(), low[1] - 0.1 * (high[1] - low[1])});
        // The expected improvement of the hypervolume (Emmerich et al., 2006), exact in two dimensions: the
        // surrogates of the objectives are independent, so each strip gives the product of two expected excesses.
        acquisition = [&, strips](const Point& point)
        {
          const auto [first, firstDeviation] = objectiveModels[0].predict(point);
          const auto [second, secondDeviation] = objectiveModels[1].predict(point);
          double improvement = 0.0;
          for (const auto& [lower, upper, height] : strips)
          {
            improvement +=
                (expectedExcess(first, firstDeviation, lower) - expectedExcess(first, firstDeviation, upper)) *
                expectedExcess(second, secondDeviation, height);
          }
          return improvement * feasibility(point);
        };
      }

      // The best of the candidates, improved from the best five.
      std::vector<double> values;
      for (const Point& candidate : candidates) values.push_back(acquisition(candidate));
      std::vector<size_t> order(candidates.size());
      std::iota(order.begin(), order.end(), size_t{0});
      std::ranges::partial_sort(order, order.begin() + 5, [&](size_t a, size_t b) { return values[a] > values[b]; });
      best = candidates[order.front()];
      double bestValue = values[order.front()];
      for (size_t k = 0; k < 5; ++k)
      {
        auto [point, value] = minimize([&](const Point& candidate) { return -acquisition(candidate); },
                                       candidates[order[k]], 0.05, zeros, ones, 30 * d);
        // The simplex seldom ends exactly on a bound of the cube, where the best setups of a process often lie.
        Point snapped = point;
        for (double& x : snapped) x = x < 0.02 ? 0.0 : (x > 0.98 ? 1.0 : x);
        const double snappedValue = acquisition(snapped);
        if (snappedValue >= -value)
        {
          point = std::move(snapped);
          value = -snappedValue;
        }
        if (-value > bestValue)
        {
          best = point;
          bestValue = -value;
        }
      }
      batch.push_back(best);
    }

    std::vector<double> believed;
    for (size_t c = 0; c < m; ++c) believed.push_back(constraintModels[c].predict(best).first);
    for (size_t c = 0; c < m; ++c) constraintModels[c].believe(best, believed[c]);
    constraints.push_back(std::move(believed));
    const std::array<double, 2> believedObjectives{objectiveModels[0].predict(best).first,
                                                   objectiveModels[1].predict(best).first};
    for (size_t k = 0; k < 2; ++k) objectiveModels[k].believe(best, believedObjectives[k]);
    objectives.push_back(believedObjectives);
  }
  return batch;
}

Optimization::Optimization(const std::string& fileName)
{
  const InputReader reader(fileName);
  if (!reader.optimization.has_value()) throw std::runtime_error("Error: the input has no Optimization\n");
  variables = reader.optimizationVariables;
  settings = *reader.optimization;
  std::ifstream file(fileName);
  document = nlohmann::json::parse(file);
  for (auto it = document.begin(); it != document.end();)
  {
    const bool campaign = std::ranges::equal(it.key(), std::string_view{"optimization"}, {},
                                             [](unsigned char character) { return std::tolower(character); });
    it = campaign ? document.erase(it) : std::next(it);
  }
}

std::vector<bool> Optimization::front() const
{
  const Scores scores = scoresOf(experiments, settings);
  std::vector<std::array<double, 2>> feasible;
  std::vector<size_t> rows;
  for (size_t row = 0; row < experiments.size(); ++row)
  {
    bool meets = experiments[row].status != "failed" && experiments[row].status != "pending";
    for (size_t c = 0; c < scores.targets.size(); ++c) meets &= scores.constraints[row][c] >= scores.targets[c];
    if (!meets) continue;
    feasible.push_back(scores.objectives[row]);
    rows.push_back(row);
  }
  const std::vector<bool> optimal = BayesianOptimization::paretoFront(feasible);
  std::vector<bool> result(experiments.size(), false);
  for (size_t index = 0; index < rows.size(); ++index) result[rows[index]] = optimal[index];
  return result;
}

void Optimization::run()
{
  const size_t d = variables.size();
  const auto scaled = [](const InputReader::OptimizationVariable& variable, double value)
  { return variable.logarithmic ? std::log(value) : value; };
  const auto toUnit = [&](const Point& setup)
  {
    Point point(d);
    for (size_t k = 0; k < d; ++k)
    {
      const double lower = scaled(variables[k], variables[k].lower);
      point[k] = (scaled(variables[k], setup[k]) - lower) / (scaled(variables[k], variables[k].upper) - lower);
    }
    return point;
  };
  const auto fromUnit = [&](const Point& point)
  {
    std::vector<double> setup;
    for (size_t k = 0; k < d; ++k)
    {
      const double lower = scaled(variables[k], variables[k].lower);
      const double value = lower + point[k] * (scaled(variables[k], variables[k].upper) - lower);
      // Within the bounds to the last digit, which exp(log()) passes at a bound.
      setup.push_back(
          std::clamp(variables[k].logarithmic ? std::exp(value) : value, variables[k].lower, variables[k].upper));
    }
    return setup;
  };

  std::string names;
  for (const InputReader::OptimizationVariable& variable : variables)
    names += (names.empty() ? "" : ", ") + variable.name;
  const auto& performanceNames = InputReader::performanceNames;
  std::string bounds;
  for (size_t c = 0; c < settings.constraints.size(); ++c)
  {
    bounds += std::format("{} a {} of at {} {}", c == 0 ? ", with" : " and", performanceNames[settings.constraints[c]],
                          settings.constraints[c] >= 3 ? "most" : "least", settings.constraintTargets[c]);
  }
  std::print(
      "Optimization of {} for {} and {}{}\n{} experiments, then {} {} of {}, {} at a time; lab notebook: "
      "experiments.csv\n\n",
      names, performanceNames[settings.objectives[0]], performanceNames[settings.objectives[1]], bounds,
      settings.startSize, settings.rounds, settings.asynchronous ? "asynchronous batches" : "batches",
      settings.batchSize, settings.workers);
  std::fflush(stdout);

  // The lab notebook of an earlier run of this optimization.
  std::string header = "index,round,status";
  for (const InputReader::OptimizationVariable& variable : variables) header += "," + variable.name;
  for (const std::string_view name : InputReader::performanceNames) header += "," + std::string{name};
  experiments.clear();
  if (std::ifstream notebook{"experiments.csv"})
  {
    std::string line;
    std::getline(notebook, line);
    if (line != header)
    {
      throw std::runtime_error(
          "Error: experiments.csv is the lab notebook of an optimization of other parameters; "
          "move it away to start this one\n");
    }
    while (std::getline(notebook, line))
    {
      std::vector<std::string> fields;
      std::istringstream row(line);
      for (std::string field; std::getline(row, field, ',');) fields.push_back(field);
      if (fields.size() != 3 + d + InputReader::performanceNames.size())
      {
        throw std::runtime_error("Error: experiments.csv has a row that does not fit its header: " + line + "\n");
      }
      Experiment& experiment = experiments.emplace_back();
      experiment.round = std::stoul(fields[1]);
      experiment.status = fields[2];
      for (size_t k = 0; k < d; ++k) experiment.setup.push_back(std::stod(fields[3 + k]));
      for (size_t k = 0; k < experiment.performance.size(); ++k)
      {
        experiment.performance[k] = std::stod(fields[3 + d + k]);
      }
    }
  }

  const auto runExperiment = [&](Experiment& experiment, size_t index)
  {
    const std::string directory = std::format("round_{:02}/experiment_{:03}/", experiment.round, index);
    try
    {
      std::filesystem::create_directories(directory);
      nlohmann::json input = document;
      for (size_t k = 0; k < d; ++k)
      {
        for (const std::string& path : variables[k].paths)
        {
          input[nlohmann::json::json_pointer(path)] = experiment.setup[k];
        }
      }
      std::ofstream(directory + "simulation.json") << input.dump(2) << "\n";
      // shortcut: files that the input names are found from the working directory, where the optimization runs, and
      // not from the experiment directory; copy them there when an experiment has to run by itself.
      const InputReader reader(directory + "simulation.json", true);
      SwingAdsorption swing(reader);
      swing.outputDirectory = directory;
      swing.run();
      experiment.performance = swing.performance();
      experiment.status = swing.steadyStateTolerance <= 0.0 ? "finished"
                          : swing.steadyStateReached        ? "converged"
                                                            : "not_converged";
    }
    catch (const std::exception& error)
    {
      // A failed integration is a result of the experiment.
      experiment.status = "failed";
      experiment.performance.fill(std::numeric_limits<double>::quiet_NaN());
      std::ofstream(directory + "error.txt") << error.what() << "\n";
    }
  };

  // The lab notebook, written anew and moved into place so that an interruption leaves the one before, and a line on
  // the campaign so far.
  const auto record = [&](const std::string& what)
  {
    {
      std::ofstream notebook("experiments.csv.new");
      notebook << header << "\n";
      for (size_t index = 0; index < experiments.size(); ++index)
      {
        notebook << std::format("{},{},{}", index, experiments[index].round, experiments[index].status);
        for (const double value : experiments[index].setup) notebook << std::format(",{}", value);
        for (const double value : experiments[index].performance) notebook << std::format(",{}", value);
        notebook << "\n";
      }
      notebook.flush();
      if (!notebook) throw std::runtime_error("Error: cannot write the lab notebook 'experiments.csv'\n");
    }
    std::filesystem::rename("experiments.csv.new", "experiments.csv");

    const std::vector<bool> optimal = front();
    const Scores scores = scoresOf(experiments, settings);
    size_t feasible = 0;
    for (size_t row = 0; row < experiments.size(); ++row)
    {
      bool meets = experiments[row].status != "failed" && experiments[row].status != "pending";
      for (size_t c = 0; c < scores.targets.size(); ++c) meets &= scores.constraints[row][c] >= scores.targets[c];
      feasible += meets;
    }
    std::print("{}: {} experiments, {} {}, {} on the Pareto front\n", what, experiments.size(), feasible,
               scores.targets.empty() ? "finished" : "meet the constraints",
               std::count(optimal.begin(), optimal.end(), true));
    std::fflush(stdout);
  };

  for (size_t round = 0; round <= (settings.asynchronous ? 0 : settings.rounds); ++round)
  {
    if (std::ranges::any_of(experiments, [&](const Experiment& experiment) { return experiment.round == round; }))
    {
      continue;
    }
    // Seeded by the round, so that a campaign that continues gives the experiments of one that ran in one go.
    std::vector<Point> setups;
    if (round == 0)
    {
      Point values(d);
      for (size_t k = 0; k < d; ++k) values[k] = variables[k].value;
      setups = BayesianOptimization::spaceFilling(settings.startSize - 1, d, settings.seed);
      setups.insert(setups.begin(), toUnit(values));
    }
    else
    {
      std::vector<Point> inputs;
      for (const Experiment& experiment : experiments) inputs.push_back(toUnit(experiment.setup));
      const Scores scores = scoresOf(experiments, settings);
      setups = BayesianOptimization::proposeBatch(inputs, scores.objectives, scores.constraints, scores.targets,
                                                  settings.batchSize, settings.seed + round);
    }

    const size_t first = experiments.size();
    for (const Point& point : setups) experiments.push_back({round, "", fromUnit(point), {}});
    // The first experiment is the input at its Values, to the last digit.
    for (size_t k = 0; round == 0 && k < d; ++k) experiments[first].setup[k] = variables[k].value;
    std::atomic<size_t> next{first};
    std::vector<std::thread> workers;
    for (size_t worker = 0; worker < std::min(settings.workers, setups.size()); ++worker)
    {
      workers.emplace_back(
          [&]
          {
            for (size_t index; (index = next++) < experiments.size();) runExperiment(experiments[index], index);
          });
    }
    for (std::thread& worker : workers) worker.join();
    // A start without a single finished run has nothing to learn from: an input that does not run at all.
    if (std::ranges::all_of(experiments, [](const Experiment& experiment) { return experiment.status == "failed"; }))
    {
      std::ifstream reason("round_00/experiment_000/error.txt");
      std::string message;
      std::getline(reason, message);
      throw std::runtime_error(
          "Error: every experiment of the start failed (error.txt in each of round_00), the "
          "first with: " +
          message + "\n");
    }

    record(std::format("round {:2}", round));
    if (afterRound) afterRound();
  }

  if (settings.asynchronous)
  {
    // Each worker that frees up runs a setup proposed from the finished experiments, with those still running (pending
    // in the lab notebook) believed, until the campaign has as many experiments as its rounds of batches. The pending
    // experiments of an interrupted campaign run first.
    const size_t total = settings.startSize + settings.rounds * settings.batchSize;
    std::vector<size_t> waiting;
    for (size_t index = experiments.size(); index-- > 0;)
    {
      if (experiments[index].status == "pending") waiting.push_back(index);
    }
    std::mutex mutex;
    std::condition_variable changed;
    std::exception_ptr error;
    size_t active = settings.workers;
    std::vector<std::thread> workers;
    for (size_t worker = 0; worker < settings.workers; ++worker)
    {
      workers.emplace_back(
          [&]
          {
            std::unique_lock lock(mutex);
            try
            {
              while (!error && (!waiting.empty() || experiments.size() < total))
              {
                size_t index = experiments.size();
                if (!waiting.empty())
                {
                  index = waiting.back();
                  waiting.pop_back();
                }
                else
                {
                  std::vector<Experiment> finished;
                  std::vector<Point> inputs;
                  std::vector<Point> pending;
                  for (const Experiment& experiment : experiments)
                  {
                    if (experiment.status == "pending")
                    {
                      pending.push_back(toUnit(experiment.setup));
                      continue;
                    }
                    finished.push_back(experiment);
                    inputs.push_back(toUnit(experiment.setup));
                  }
                  const Scores scores = scoresOf(finished, settings);
                  const Point point =
                      BayesianOptimization::proposeBatch(inputs, scores.objectives, scores.constraints, scores.targets,
                                                         1, settings.seed + index, pending)
                          .front();
                  const size_t round = (index - settings.startSize) / settings.batchSize + 1;
                  experiments.push_back({round, "pending", fromUnit(point), {}});
                  experiments.back().performance.fill(std::numeric_limits<double>::quiet_NaN());
                }
                Experiment experiment = experiments[index];
                lock.unlock();
                runExperiment(experiment, index);
                lock.lock();
                experiments[index] = std::move(experiment);
                record(std::format("finished {:3}", index));
                changed.notify_all();
              }
            }
            catch (...)
            {
              if (!lock.owns_lock()) lock.lock();
              if (!error) error = std::current_exception();
            }
            --active;
            changed.notify_all();
          });
    }
    // On this thread, and not on the workers, so that a frontend can interrupt the campaign between experiments; the
    // workers then finish the experiments that they run.
    std::unique_lock lock(mutex);
    while (active > 0)
    {
      changed.wait(lock);
      lock.unlock();
      std::exception_ptr interruption;
      try
      {
        if (afterRound) afterRound();
      }
      catch (...)
      {
        interruption = std::current_exception();
      }
      lock.lock();
      if (interruption && !error) error = interruption;
    }
    lock.unlock();
    for (std::thread& worker : workers) worker.join();
    if (error) std::rethrow_exception(error);
  }

  const std::vector<bool> optimal = front();
  std::print("\nPareto-optimal experiments (experiments.csv holds all)\nindex");
  for (const InputReader::OptimizationVariable& variable : variables) std::print(" {}", variable.name);
  for (const std::string_view name : InputReader::performanceNames) std::print(" {}", name);
  std::print("\n");
  for (size_t index = 0; index < experiments.size(); ++index)
  {
    if (!optimal[index]) continue;
    std::print("{}", index);
    for (const double value : experiments[index].setup) std::print(" {:.6g}", value);
    for (const double value : experiments[index].performance) std::print(" {:.6g}", value);
    std::print("\n");
  }
}
