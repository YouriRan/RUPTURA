#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "inputreader.h"
#include "json.h"

/**
 * \brief The brain of an optimization: batch Bayesian optimization of two objectives under any number of constraints.
 *
 * Each objective and each constraint have a Gaussian-process surrogate on the unit cube. A batch is filled one setup at
 * a time. The next setup maximizes the expected improvement of the hypervolume that the setups which meet the
 * constraints dominate (Emmerich et al., IEEE Trans. Evol. Comput. 10 (2006) 421), exact in two dimensions, times the
 * probability that every constraint holds (Gardner et al., ICML 2014), or, before any setup meets the constraints, that
 * probability alone. It is the best of space-filling candidates, refined by Nelder-Mead and moved onto the bounds of
 * the cube where it lies within 0.02 of them and that does not lower the acquisition. The surrogates then take their
 * own prediction at that setup as if it had been measured (Kriging believer; Ginsbourger et al., 2010), so that the
 * next setup of the batch goes elsewhere; setups that still run are taken so first. Without constraints, every setup
 * counts as feasible.
 */
namespace BayesianOptimization
{
/**
 * \brief The next batch of setups on the unit cube.
 *
 * \param inputs Setups of the finished runs on the unit cube.
 * \param objectives Two values per run, both maximized.
 * \param constraints A value per run and constraint, which must reach its entry of targets; empty without targets.
 * \param pending Setups on the unit cube that still run, which the batch avoids.
 */
std::vector<std::vector<double>> proposeBatch(const std::vector<std::vector<double>>& inputs,
                                              std::vector<std::array<double, 2>> objectives,
                                              std::vector<std::vector<double>> constraints,
                                              const std::vector<double>& targets, size_t batchSize, size_t seed,
                                              const std::vector<std::vector<double>>& pending = {});
/// Whether no other point beats a point in both objectives (both maximized), for every point.
std::vector<bool> paretoFront(const std::vector<std::array<double, 2>>& objectives);
/// Area that the points of a two-objective maximization dominate above the reference point.
double hypervolume(const std::vector<std::array<double, 2>>& objectives, std::array<double, 2> reference);
/// Points that fill the unit cube evenly: a Halton sequence with a random shift.
std::vector<std::vector<double>> spaceFilling(size_t numberOfPoints, size_t dimensions, size_t seed);
}  // namespace BayesianOptimization

/**
 * \brief A campaign of swing-adsorption runs that varies the parameters of an input marked with Optimize.
 *
 * Round 0 runs the input at its Values and space-filling setups; every later round runs a batch of
 * BayesianOptimization::proposeBatch. An experiment is the input with a setup in place of the marked parameters, in
 * its own directory round_<r>/experiment_<n>/ under the working directory, where it also runs by itself; Workers of
 * them run at the same time. experiments.csv in the working directory is the lab notebook, one row per experiment with
 * its setup and its SwingAdsorption::performance; a campaign continues from it after an interruption, and gives the
 * same experiments as one that ran in one go. An Asynchronous campaign does not wait for a batch to finish: after the
 * start, each worker that frees up runs a setup of its own, proposed with the experiments that still run (pending in
 * the lab notebook) believed. It keeps the workers busy, but its experiments depend on how long each one runs.
 */
struct Optimization
{
  struct Experiment
  {
    size_t round{0};
    std::string status{};                 ///< finished, converged, not_converged (cyclic steady state), or failed.
    std::vector<double> setup{};          ///< Value of each variable.
    std::array<double, 5> performance{};  ///< In the order of InputReader::performanceNames.
  };

  explicit Optimization(const std::string& fileName);

  void run();
  /// Whether an experiment meets the constraint and no other such experiment beats it in both objectives.
  [[nodiscard]] std::vector<bool> front() const;

  std::vector<InputReader::OptimizationVariable> variables;
  InputReader::Optimization settings;
  nlohmann::json document;              ///< The input without its Optimization.
  std::vector<Experiment> experiments;  ///< The lab notebook.
  void (*afterRound)(){nullptr};        ///< Called after every round, for a frontend that can interrupt the run.
};
