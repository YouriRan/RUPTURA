#include "notebook_templates.h"

#include <fstream>
#include <stdexcept>
#include <vector>

namespace
{
using RupturaNotebooks::Notebook;

std::vector<std::string> notebookSource(const std::string& source)
{
  std::vector<std::string> lines;
  size_t start = 0;
  while (start < source.size())
  {
    const size_t newline = source.find('\n', start);
    if (newline == std::string::npos)
    {
      lines.push_back(source.substr(start));
      return lines;
    }
    lines.push_back(source.substr(start, newline - start + 1));
    start = newline + 1;
  }
  if (source.empty() || source.back() == '\n')
  {
    lines.emplace_back();
  }
  return lines;
}

Notebook markdownCell(const std::string& source)
{
  return Notebook{
      {"cell_type", "markdown"},
      {"metadata", Notebook::object()},
      {"source", notebookSource(source)},
  };
}

Notebook codeCell(const std::string& source)
{
  return Notebook{
      {"cell_type", "code"},          {"execution_count", nullptr},       {"metadata", Notebook::object()},
      {"outputs", Notebook::array()}, {"source", notebookSource(source)},
  };
}

Notebook notebook(const Notebook& cells)
{
  return Notebook{
      {"cells", cells},
      {"metadata",
       Notebook{{"kernelspec", Notebook{{"display_name", "Python 3"}, {"language", "python"}, {"name", "python3"}}},
                {"language_info", Notebook{{"name", "python"}, {"pygments_lexer", "ipython3"}}}}},
      {"nbformat", 4},
      {"nbformat_minor", 5},
  };
}

// The notebook holds no paths: Jupyter starts its kernel in the folder of the notebook, which is the run directory,
// and the plotting code comes from the installed ruptura package. A run directory can then be moved or shared (B-PY-4).
Notebook setupCell()
{
  return codeCell(
      "from pathlib import Path\n"
      "import json\n\n"
      "run_dir = Path.cwd()  # the folder of this notebook, which holds the simulation results\n"
      "simulation_json = run_dir / 'simulation.json'\n"
      "data_dir = run_dir\n"
      "from ruptura.webapp.config import canonicalize  # input keys are case-insensitive\n"
      "simulation_config = canonicalize(json.loads(simulation_json.read_text()))\n\n"
      "from IPython.display import display\n"
      "simulation_config.get('SimulationType')\n");
}

Notebook initialCells(const std::string& title, const std::string& description, std::string_view runId)
{
  Notebook cells = Notebook::array();
  cells.push_back(markdownCell("# " + title + "\n\n" + description + "\n\nSimulation `" + std::string(runId) + "`"));
  cells.push_back(setupCell());
  return cells;
}
}  // namespace

namespace RupturaNotebooks
{
Notebook defaultMixturePredictionNotebook(std::string_view runId)
{
  Notebook cells = initialCells("Mixture prediction analysis",
                                "Run the cells after the simulation has written its component data files.", runId);
  cells.push_back(markdownCell("## Load the mixture-prediction results"));
  cells.push_back(
      codeCell("from ruptura.plot_mixture import MixturePredictionPlotly\n\n"
               "plotter = MixturePredictionPlotly.from_simulation_json(\n"
               "    simulation_json,\n"
               "    data_dir=data_dir,\n"
               ")\n"
               "plotter\n"));
  cells.push_back(markdownCell("## Pure-component isotherms"));
  cells.push_back(codeCell("display(plotter.pure_components(include_carrier_gas=False))\n"));
  cells.push_back(markdownCell("## Mixture loadings"));
  cells.push_back(codeCell("display(plotter.mixture_loading(include_carrier_gas=False))\n"));
  cells.push_back(markdownCell("## Adsorbed-phase mole fractions"));
  cells.push_back(codeCell("display(plotter.mixture_adsorbed_molfractions(include_carrier_gas=False))\n"));
  cells.push_back(markdownCell("## Chemisorption and total loadings"));
  cells.push_back(
      codeCell("if plotter.has_chemisorption():\n"
               "    display(plotter.mixture_chemisorption_loading(include_carrier_gas=False))\n"
               "    display(plotter.mixture_total_loading(include_carrier_gas=False))\n"
               "else:\n"
               "    print('This simulation has no chemisorption equilibrium isotherm.')\n"));
  return notebook(cells);
}

Notebook defaultBreakthroughNotebook(std::string_view runId)
{
  Notebook cells = initialCells("Breakthrough analysis",
                                "Run the cells after the simulation has written `column.data` and its component data "
                                "files.",
                                runId);
  cells.push_back(markdownCell("## Load the breakthrough results"));
  cells.push_back(
      codeCell("from ruptura.plot_breakthrough import BreakthroughPlotly\n\n"
               "plotter = BreakthroughPlotly.from_simulation_json(\n"
               "    simulation_json,\n"
               "    data_dir=data_dir,\n"
               ")\n"
               "plotter\n"));
  cells.push_back(markdownCell("## Breakthrough curves"));
  cells.push_back(
      codeCell("display(plotter.breakthrough(\n"
               "    x_units='min',\n"
               "    y_units='normalized_concentration',\n"
               "    include_carrier_gas=False,\n"
               "    show_markers=True,\n"
               "))\n"));
  cells.push_back(markdownCell("## Temperature history"));
  cells.push_back(
      codeCell("try:\n"
               "    display(plotter.temperature_triplet_time(\n"
               "        x_units='min',\n"
               "        y_units='kelvin',\n"
               "        show_markers=True,\n"
               "    ))\n"
               "except Exception as exc:\n"
               "    print(f'Temperature plot unavailable: {exc}')\n"));
  cells.push_back(markdownCell("## Interactive column explorer"));
  cells.push_back(
      codeCell("explorer = plotter.explorer()\n"
               "explorer.display()\n"));
  return notebook(cells);
}

Notebook defaultFittingNotebook(std::string_view runId)
{
  Notebook cells =
      initialCells("Fitting analysis", "Run the cells after fitting has written the fitted-components JSON file.",
                   runId);
  cells.push_back(markdownCell("## Load the fitting results"));
  cells.push_back(
      codeCell("from ruptura.plot_fitting import FittingPlotly\n\n"
               "display_name = simulation_config.get('DisplayName', '')\n"
               "fitted_json = data_dir / (f'{display_name}_fitted.json' if display_name else "
               "'fitted.json')\n"
               "plotter = FittingPlotly.from_simulation_json(\n"
               "    simulation_json,\n"
               "    fit_json=fitted_json,\n"
               "    data_dir=data_dir,\n"
               ")\n"
               "plotter\n"));
  cells.push_back(markdownCell("## Raw data and fitted isotherms"));
  cells.push_back(codeCell("display(plotter.all_fit_figure(show_fit=True))\n"));
  cells.push_back(markdownCell("Set `show_fit=False` to inspect the raw fitting data by itself."));
  cells.push_back(codeCell("display(plotter.all_fit_figure(show_fit=False))\n"));
  return notebook(cells);
}

Notebook defaultOptimizationNotebook(std::string_view runId)
{
  Notebook cells = Notebook::array();
  cells.push_back(markdownCell(
      "# Optimization analysis\n\n"
      "Run the cells once `experiments.csv`, the lab notebook of the optimization, holds a round; they can be run "
      "again while the campaign goes on. Every experiment has a row with its setup, its status, and the performance "
      "of its last cycle, and its own input and output in `round_<r>/experiment_<n>/`. The figures are saved in "
      "`figures/`.\n\nOptimization `" +
      std::string(runId) + "`"));
  cells.push_back(codeCell(R"py(from pathlib import Path
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import ruptura

run_dir = Path.cwd()  # the folder of this notebook, which holds simulation.json and experiments.csv
figures = run_dir / "figures"
figures.mkdir(exist_ok=True)

PERFORMANCE = ["Purity", "Recovery", "Productivity", "Heat", "Work"]
LABELS = {"Purity": "Purity, $y$ / [-]", "Recovery": "Recovery, $R$ / [-]",
          "Productivity": "Productivity, $Pr$ / mol kg$^{-1}$ s$^{-1}$", "Heat": "Heat, $Q$ / J mol$^{-1}$",
          "Work": "Work, $W$ / J mol$^{-1}$"}

# Input keys are case-insensitive.
document = json.loads((run_dir / "simulation.json").read_text())
settings = next(value for key, value in document.items() if key.lower() == "optimization")
settings = {key.lower(): value for key, value in settings.items()}
proper = {name.lower(): name for name in PERFORMANCE}
objectives = [proper[name.lower()] for name in settings.get("objectives", ["Productivity", "Recovery"])]
constraint = [(proper[name.lower()], bound) for name, bound in settings.get("constraint", {}).items()]

plt.rcParams.update({"figure.figsize": (8, 6), "font.size": 12, "xtick.labelsize": 12, "ytick.labelsize": 12,
                     "axes.labelsize": 14, "legend.fontsize": 14, "axes.titlesize": 16, "axes.labelpad": 6.0,
                     "axes.grid": False})


def variables_of(value, path=""):
    """The parameters marked with Optimize, by their Name or their place: name -> (lower, upper, logarithmic)."""
    found = {}
    keys = {key.lower(): key for key in value} if isinstance(value, dict) else {}
    if "optimize" in keys:
        bounds = value[keys["optimize"]]
        found[value[keys["name"]] if "name" in keys else path] = (bounds[0], bounds[1], len(bounds) == 3)
    elif isinstance(value, dict):
        for key, item in value.items():
            found.update(variables_of(item, f"{path}/{key}"))
    elif isinstance(value, list):
        for index, item in enumerate(value):
            found.update(variables_of(item, f"{path}/{index}"))
    return found


def load_experiments():
    """The lab notebook, with the experiments that meet the constraint and the Pareto-optimal ones marked."""
    data = pd.read_csv(run_dir / "experiments.csv")
    data["feasible"] = data["status"] != "failed"
    for name, bound in constraint:
        data["feasible"] &= (data[name] <= bound) if name in ("Heat", "Work") else (data[name] >= bound)
    # The objectives as the optimization counts them, both maximized: Heat and Work with a minus sign, and a recovery
    # or productivity below zero, of a cycle that uses more product than it makes, as zero.
    for number, name in enumerate(objectives):
        values = data[name].clip(lower=0.0) if name in ("Recovery", "Productivity") else data[name]
        data[f"objective_{number}"] = -values if name in ("Heat", "Work") else values
    data["pareto"] = False
    feasible = data[data["feasible"]]
    scores = feasible[["objective_0", "objective_1"]].to_numpy().tolist()
    data.loc[feasible.index, "pareto"] = ruptura.pareto_front(scores)
    return data


def tick_label(value, _position=None):
    """Plain decimals up to five digits, scientific notation beyond."""
    text = f"{value:.6g}"
    if "e" not in text and len(text.replace("-", "").replace(".", "")) < 6:
        return text
    mantissa, exponent = f"{value:.3e}".split("e")
    mantissa = mantissa.rstrip("0").rstrip(".")
    return f"$10^{{{int(exponent)}}}$" if mantissa == "1" else f"${mantissa} \\times 10^{{{int(exponent)}}}$"


variables = variables_of(document)
load_experiments().tail()
)py"));
  cells.push_back(markdownCell("## Pareto-optimal experiments\n\nThe experiments that meet the constraint and that "
                               "no other such experiment beats in both objectives."));
  cells.push_back(codeCell(R"py(data = load_experiments()
data[data["pareto"]].sort_values(objectives[0])[["index", "round", "status", *variables, *PERFORMANCE]]
)py"));
  cells.push_back(markdownCell("## Objectives of every experiment\n\nThe view holds the experiments that meet the "
                               "constraint. Cycles that use more product than they make, with a recovery below zero, "
                               "and experiments short of the constraint can lie outside it."));
  cells.push_back(codeCell(R"py(data = load_experiments()
first, second = objectives
finished = data[data["status"] != "failed"]
short = finished[~finished["feasible"]]
meeting = finished[finished["feasible"]]
front = data[data["pareto"]].sort_values(first)

fig, ax = plt.subplots()
if len(short):
    ax.plot(short[first], short[second], linestyle="none", marker="o", color="C7", alpha=0.3,
            label="Short of the constraint")
ax.plot(meeting[first], meeting[second], linestyle="none", marker="o", color="C7",
        label="Meets the constraint" if constraint else "Experiment")
ax.plot(front[first], front[second], color="C0", marker="o", label="Pareto front")
ax.plot(data.loc[[0], first], data.loc[[0], second], linestyle="none", marker="s", markersize=12,
        markerfacecolor="none", markeredgecolor="C1", markeredgewidth=2, label="Input at its Values")
for name, limits in ((first, ax.set_xlim), (second, ax.set_ylim)):
    low = 0.0 if name in ("Recovery", "Productivity") else meeting[name].min()
    limits(low, low + 1.15 * (meeting[name].max() - low))
ax.set_xlabel(LABELS[first])
ax.set_ylabel(LABELS[second])
ax.xaxis.set_major_formatter(tick_label)
ax.yaxis.set_major_formatter(tick_label)
ax.legend()
fig.savefig(figures / "pareto_front.pdf", dpi=300)
plt.show()
)py"));
  cells.push_back(markdownCell("## Progress of the campaign\n\nThe hypervolume is the area that the experiments "
                               "that meet the constraint dominate, here above the worst value of each objective "
                               "among them (zero for a recovery or productivity) and relative to its value at "
                               "the end. A curve that still rises says that more rounds would still gain."));
  cells.push_back(codeCell(R"py(data = load_experiments()
points = data[["objective_0", "objective_1"]].to_numpy()
feasible = data["feasible"].to_numpy()
reference = points[feasible].min(axis=0)
history = np.array([ruptura.hypervolume(points[:count][feasible[:count]].tolist(), reference.tolist())
                    for count in range(1, len(data) + 1)])
start = int((data["round"] == 0).sum())

fig, ax = plt.subplots()
ax.plot(np.arange(1, len(data) + 1), history / max(history[-1], 1.0e-300), color="C0", label="Campaign")
ax.axvline(start + 0.5, color="C7", linestyle=":", label="End of the start")
ax.set_xlabel("Experiments, $n$ / [-]")
ax.set_ylabel(r"Hypervolume, $HV/HV_{\mathrm{end}}$ / [-]")
ax.xaxis.set_major_formatter(tick_label)
ax.yaxis.set_major_formatter(tick_label)
ax.legend()
fig.savefig(figures / "hypervolume.pdf", dpi=300)
plt.show()
)py"));
  cells.push_back(markdownCell("## Setups of the Pareto front\n\nEach Pareto-optimal experiment between the bounds "
                               "of its variables, 0 the lower and 1 the upper one. A setup at a bound says that the "
                               "bound, and not the process, sets that result."));
  cells.push_back(codeCell(R"py(data = load_experiments()
front = data[data["pareto"]].sort_values(objectives[0])
names = list(variables)

fig, ax = plt.subplots()
for number, (_, row) in enumerate(front.iterrows()):
    unit = [np.log(row[name] / lower) / np.log(upper / lower) if logarithmic else (row[name] - lower) / (upper - lower)
            for name, (lower, upper, logarithmic) in variables.items()]
    ax.plot(range(len(names)), unit, marker="o", color=f"C{number % 10}",
            label=f"{row[objectives[0]]:.3g}, {row[objectives[1]]:.3g}")
ax.axhline(0.0, color="k", linewidth=0.8)
ax.axhline(1.0, color="k", linewidth=0.8)
ax.set_xticks(range(len(names)), [name.rsplit("/", 1)[-1] for name in names], rotation=30, ha="right")
ax.set_xlabel("Variable")
ax.set_ylabel("Setup between its bounds, $x$ / [-]")
ax.yaxis.set_major_formatter(tick_label)
ax.legend(title=f"{objectives[0]}, {objectives[1]}")
fig.tight_layout()
fig.savefig(figures / "pareto_setups.pdf", dpi=300)
plt.show()
)py"));
  cells.push_back(markdownCell("## Columns and connections\n\nFor an input with `Columns`: the columns, buffers, "
                               "valves, and compressors of the cycle, and then every phase with the connections "
                               "that carry gas in it and the ports at the column ends, for the Pareto-optimal "
                               "experiment with the highest first objective."));
  cells.push_back(codeCell(R"py(from IPython.display import SVG, display

from ruptura.flowsheet import flowsheet_svg

data = load_experiments()
best = data[data["pareto"]].sort_values(objectives[0]).iloc[-1]
experiment = run_dir / f"round_{int(best['round']):02d}" / f"experiment_{int(best['index']):03d}"
setup = json.loads((experiment / "simulation.json").read_text())
if any(key.lower() == "columns" for key in setup):
    display(SVG(flowsheet_svg(setup)))
    phases = next(value for key, value in setup.items() if key.lower() == "swingadsorptionphases")
    for number, phase in enumerate(phases, 1):
        print(next((value for key, value in phase.items() if key.lower() == "name"), f"Phase {number}"))
        display(SVG(flowsheet_svg(setup, number)))
else:
    print("One column: no connections to draw.")
)py"));
  return notebook(cells);
}

Notebook defaultNotebookForSimulation(InputReader::SimulationType simulationType, std::string_view runId,
                                      bool optimization)
{
  if (optimization) return defaultOptimizationNotebook(runId);
  switch (simulationType)
  {
    case InputReader::SimulationType::MixturePrediction:
      return defaultMixturePredictionNotebook(runId);
    case InputReader::SimulationType::Fitting:
      return defaultFittingNotebook(runId);
    default:
      return defaultBreakthroughNotebook(runId);
  }
}

WriteResult writeDefaultNotebook(const std::filesystem::path& notebookPath, InputReader::SimulationType simulationType,
                                 std::string_view runId, bool optimization)
{
  std::error_code existsError;
  if (std::filesystem::exists(notebookPath, existsError)) return WriteResult::AlreadyExists;
  if (existsError)
  {
    throw std::runtime_error("Could not inspect the default analysis notebook path '" + notebookPath.string() +
                             "': " + existsError.message());
  }

  std::ofstream file(notebookPath, std::ios::out | std::ios::binary | std::ios::noreplace);
  if (!file)
  {
    if (std::filesystem::exists(notebookPath)) return WriteResult::AlreadyExists;
    throw std::runtime_error("Could not create the default analysis notebook '" + notebookPath.string() + "'");
  }

  file << defaultNotebookForSimulation(simulationType, runId, optimization).dump(2) << '\n';
  file.close();
  if (!file)
  {
    throw std::runtime_error("Could not finish writing the default analysis notebook '" + notebookPath.string() + "'");
  }
  return WriteResult::Created;
}
}  // namespace RupturaNotebooks
