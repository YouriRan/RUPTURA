#include "sorption.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mdspan>
#include <stdexcept>
#include <string>
#include <vector>

using mdspan2d_const = std::mdspan<const double, std::dextents<size_t, 2>>;
using mdspan2d_mut = std::mdspan<double, std::dextents<size_t, 2>>;
using mdspan3d_const = std::mdspan<const double, std::dextents<size_t, 3>>;
using mdspan3d_mut = std::mdspan<double, std::dextents<size_t, 3>>;

void computePhysisorptionEquilibriumLoadings(
    std::vector<MixturePrediction>& physisorptionMixtures, size_t numberOfGridPoints, size_t numberOfComponents,
    size_t numberOfAdsorbents, std::span<const double> fractionOfAdsorbent, const std::vector<bool>& hasAdsorbentOfType,
    size_t maxIsothermTerms, std::pair<size_t, size_t>& iastPerformance, std::span<double> idealGasMolFractions,
    std::span<double> adsorbedMolFractions, std::span<double> numberOfMolecules, std::span<const double> totalPressure,
    std::span<double> equilibriumPhysisorption, std::span<double> cachedPressure,
    std::span<double> cachedGrandPotential, std::span<const double> moleFraction, std::span<double> solidTemperature,
    MixturePrediction::DrivingForceInput input, std::span<const double> concentration,
    std::span<const double> pH)
{
  for (size_t grid = 0; grid < numberOfGridPoints + 1; ++grid)
  {
    // compute gas-phase mol-fractions
    // force the gas-phase mol-fractions to be positive and normalized
    double sum = 0.0;
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      idealGasMolFractions[comp] = std::max(
          0.0, input == MixturePrediction::DrivingForceInput::MoleFraction
                   ? moleFraction[grid * numberOfComponents + comp]
                   : concentration[grid * numberOfComponents + comp]);
      sum += idealGasMolFractions[comp];
    }
    if (input == MixturePrediction::DrivingForceInput::MoleFraction && sum > 0.0)
    {
      for (size_t comp = 0; comp < numberOfComponents; ++comp)
      {
        idealGasMolFractions[comp] /= sum;
      }
    }
    else if (input == MixturePrediction::DrivingForceInput::MoleFraction)
    {
      for (size_t comp = 0; comp < numberOfComponents; ++comp)
      {
        idealGasMolFractions[comp] = 1.0 / static_cast<double>(numberOfComponents);
      }
    }

    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      equilibriumPhysisorption[grid * numberOfComponents + comp] = 0.0;
    }

    for (size_t ads = 0; ads < numberOfAdsorbents; ++ads)
    {
      if (!hasAdsorbentOfType[grid * numberOfAdsorbents + ads]) continue;

      // use Yi and Pt[i] to compute the loadings in the physisorption mixture via mixture prediction
      std::span<double> spanCachedPressure =
          cachedPressure.subspan((grid * numberOfAdsorbents + ads) * numberOfComponents * maxIsothermTerms,
                                 numberOfComponents * maxIsothermTerms);
      std::span<double> spanCachedGrandPotential =
          cachedGrandPotential.subspan((grid * numberOfAdsorbents + ads) * maxIsothermTerms, maxIsothermTerms);
      iastPerformance += physisorptionMixtures[ads].predictMixture(
          idealGasMolFractions,
          input == MixturePrediction::DrivingForceInput::MoleFraction ? totalPressure[grid] : 1.0,
          adsorbedMolFractions, numberOfMolecules, spanCachedPressure, spanCachedGrandPotential,
          solidTemperature[grid], pH[grid], input);

      for (size_t comp = 0; comp < numberOfComponents; ++comp)
      {
        equilibriumPhysisorption[grid * numberOfComponents + comp] +=
            fractionOfAdsorbent[grid * numberOfAdsorbents + ads] * numberOfMolecules[comp];
      }
    }
  }
}

void computeFilmSurfaceEquilibrium(
    std::vector<MixturePrediction>& physisorptionMixtures, size_t numberOfGridPoints, size_t numberOfComponents,
    size_t numberOfAdsorbents, std::span<const double> fractionOfAdsorbent, const std::vector<bool>& hasAdsorbentOfType,
    size_t maxIsothermTerms, std::pair<size_t, size_t>& iastPerformance, std::span<double> idealGasMolFractions,
    std::span<double> adsorbedMolFractions, std::span<double> numberOfMolecules, std::span<const double> totalPressure,
    std::span<double> equilibriumPhysisorption, std::span<double> cachedPressure,
    std::span<double> cachedGrandPotential, std::span<const double> moleFraction, std::span<double> solidTemperature,
    MixturePrediction::DrivingForceInput input, std::span<const double> concentration, std::span<const double> pH,
    std::span<const double> filmMassTransferCoefficient, std::span<const double> filmUptakeCoefficient,
    std::span<const double> particleLoading, std::span<double> surfaceConcentration,
    std::span<double> surfaceMoleFraction, std::span<double> surfacePressure)
{
  const size_t n = numberOfComponents;
  const bool gas = input == MixturePrediction::DrivingForceInput::MoleFraction;
  std::vector<double> bulk(n), surface(n), accepted(n), direction(n), loading(n), slope(n * n), mixtureSlope(n * n),
      residual(n), previousResidual(n), lower(n), upper(n), matrix(n * n);
  std::vector<size_t> active;

  for (size_t grid = 0; grid < numberOfGridPoints + 1; ++grid)
  {
    const size_t base = grid * n;
    double bulkTotal = 0.0;
    for (size_t comp = 0; comp < n; ++comp)
    {
      bulk[comp] = std::max(0.0, concentration[base + comp]);
      bulkTotal += bulk[comp];
      surface[comp] = bulk[comp];
      surfaceConcentration[base + comp] = concentration[base + comp];
      surfaceMoleFraction[base + comp] = moleFraction[base + comp];
    }
    surfacePressure[grid] = totalPressure[grid];

    // predictMixture takes an adsorbate below 1e-10 (of the gas, or mol/m^3) as absent, so a surface concentration is
    // resolved down to twice that. Where the isotherm at that floor already asks for more than the film brings, the
    // film alone sets the uptake: the surface stays at the floor, which costs at most k_f times the floor of flux.
    const double floor = 2.0e-10 * (gas ? bulkTotal : 1.0);
    active.clear();
    for (size_t comp = 0; comp < n; ++comp)
    {
      if (!(filmMassTransferCoefficient[base + comp] > 0.0 && filmUptakeCoefficient[base + comp] > 0.0)) continue;
      // q* >= 0 bounds the surface concentration from above: k_f (c - c_s) >= -alpha q.
      upper[comp] = bulk[comp] + filmUptakeCoefficient[base + comp] * particleLoading[base + comp] /
                                     filmMassTransferCoefficient[base + comp];
      if (!(upper[comp] > floor)) continue;  // neither the bulk nor the particle holds the component
      lower[comp] = floor;
      surface[comp] = floor;
      active.push_back(comp);
    }
    if (active.empty()) continue;  // the equilibrium of the bulk stands

    // The gas behind the film has the pressure per concentration of the bulk, R T.
    const double pressurePerConcentration = !gas ? 1.0 : bulkTotal > 0.0 ? totalPressure[grid] / bulkTotal : 0.0;
    double previousNorm = std::numeric_limits<double>::infinity();
    double damping = 1.0;
    double pressure = 0.0;
    double total = 0.0;
    bool converged = false;
    // The first evaluation is at the floor, which tells the components that the film limits; the next starts from the
    // bulk, so that the result depends on the state only.
    for (size_t iteration = 0; iteration < 200; ++iteration)
    {
      // The equilibrium loadings and their slopes dq*_i/dc_s,j at the trial surface state.
      total = 0.0;
      for (size_t comp = 0; comp < n; ++comp) total += surface[comp];
      pressure = gas ? pressurePerConcentration * total : 1.0;
      for (size_t comp = 0; comp < n; ++comp)
      {
        idealGasMolFractions[comp] =
            !gas ? surface[comp] : total > 0.0 ? surface[comp] / total : 1.0 / static_cast<double>(n);
      }
      std::fill(loading.begin(), loading.end(), 0.0);
      std::fill(slope.begin(), slope.end(), 0.0);
      for (size_t ads = 0; ads < numberOfAdsorbents; ++ads)
      {
        if (!hasAdsorbentOfType[grid * numberOfAdsorbents + ads] || (gas && !(pressure > 0.0))) continue;
        std::span<double> spanCachedPressure =
            cachedPressure.subspan((grid * numberOfAdsorbents + ads) * n * maxIsothermTerms, n * maxIsothermTerms);
        std::span<double> spanCachedGrandPotential =
            cachedGrandPotential.subspan((grid * numberOfAdsorbents + ads) * maxIsothermTerms, maxIsothermTerms);
        iastPerformance += physisorptionMixtures[ads].predictMixture(
            idealGasMolFractions, pressure, adsorbedMolFractions, numberOfMolecules, spanCachedPressure,
            spanCachedGrandPotential, solidTemperature[grid], pH[grid], input);
        physisorptionMixtures[ads].predictMixtureSensitivities(idealGasMolFractions, pressure, spanCachedPressure,
                                                               solidTemperature[grid], pH[grid], mixtureSlope);
        const double fraction = fractionOfAdsorbent[grid * numberOfAdsorbents + ads];
        for (size_t comp = 0; comp < n; ++comp) loading[comp] += fraction * numberOfMolecules[comp];
        for (size_t entry = 0; entry < n * n; ++entry)
        {
          slope[entry] += fraction * pressurePerConcentration * mixtureSlope[entry];
        }
      }

      // The flux through the film minus the uptake of the particle, scaled by the larger of the two. A component at
      // the floor whose particle would take up more is limited by its film.
      double norm = 0.0;
      bool independent = true;
      converged = true;
      for (size_t comp : active)
      {
        const double film = filmMassTransferCoefficient[base + comp];
        const double uptake = filmUptakeCoefficient[base + comp];
        residual[comp] = film * (bulk[comp] - surface[comp]) - uptake * (loading[comp] - particleLoading[base + comp]);
        if (surface[comp] <= floor && residual[comp] <= 0.0) continue;
        const double scale = film * (bulk[comp] + surface[comp]) +
                             uptake * (std::abs(loading[comp]) + std::abs(particleLoading[base + comp]));
        const double scaled = scale > 0.0 ? std::abs(residual[comp]) / scale : 0.0;
        norm = std::max(norm, scaled);
        converged = converged && (scaled <= 1.0e-12 || upper[comp] - lower[comp] <= 1.0e-14 * upper[comp]);
        for (size_t other : active) independent = independent && (other == comp || slope[comp + other * n] == 0.0);
      }
      if (converged) break;

      if (iteration == 0)
      {
        for (size_t comp : active)
        {
          if (residual[comp] > 0.0 || !independent) surface[comp] = std::clamp(bulk[comp], floor, upper[comp]);
        }
        continue;
      }

      if (independent)
      {
        // The residual of a component falls with its surface concentration, so its sign brackets the root. A Newton
        // step is taken when it stays inside the bracket: in c_s, or else in ln c_s, which follows an isotherm that is
        // steep at low concentration (Freundlich) over the many decades that c_s can lie below c. A step that does not
        // halve the residual gives way to the geometric middle of the bracket.
        for (size_t comp : active)
        {
          if (surface[comp] <= floor && residual[comp] <= 0.0) continue;
          (residual[comp] > 0.0 ? lower : upper)[comp] = surface[comp];
          const double stiffness = filmMassTransferCoefficient[base + comp] +
                                   filmUptakeCoefficient[base + comp] * std::max(0.0, slope[comp + comp * n]);
          const bool slow = iteration > 1 && std::abs(residual[comp]) > 0.5 * std::abs(previousResidual[comp]);
          previousResidual[comp] = residual[comp];
          double next = surface[comp] + residual[comp] / stiffness;
          if (!(next > lower[comp] && next < upper[comp]))
          {
            next = surface[comp] * std::exp(std::clamp(residual[comp] / (stiffness * surface[comp]), -50.0, 50.0));
          }
          if (slow || !(next > lower[comp] && next < upper[comp])) next = std::sqrt(lower[comp] * upper[comp]);
          surface[comp] = next;
        }
        continue;
      }

      // Competing components: a Newton step on all of them, halved from the last accepted state while it does not
      // lower the residual.
      if (norm > previousNorm && damping > 1.0e-6)
      {
        damping *= 0.5;
      }
      else
      {
        const size_t size = active.size();
        accepted = surface;
        previousNorm = norm;
        damping = 1.0;
        for (size_t row = 0; row < size; ++row)
        {
          for (size_t column = 0; column < size; ++column)
          {
            matrix[row * size + column] =
                filmUptakeCoefficient[base + active[row]] * slope[active[row] + active[column] * n] +
                (row == column ? filmMassTransferCoefficient[base + active[row]] : 0.0);
          }
          direction[row] = residual[active[row]];
        }
        // Gaussian elimination with partial pivoting of (K_f + A S) d = r; a vanishing pivot leaves that entry at rest.
        for (size_t pivot = 0; pivot < size; ++pivot)
        {
          size_t best = pivot;
          for (size_t row = pivot + 1; row < size; ++row)
          {
            if (std::abs(matrix[row * size + pivot]) > std::abs(matrix[best * size + pivot])) best = row;
          }
          for (size_t column = 0; column < size && best != pivot; ++column)
          {
            std::swap(matrix[pivot * size + column], matrix[best * size + column]);
          }
          if (best != pivot) std::swap(direction[pivot], direction[best]);
          const double diagonal = matrix[pivot * size + pivot];
          if (!(std::abs(diagonal) > 0.0)) continue;
          for (size_t row = pivot + 1; row < size; ++row)
          {
            const double factor = matrix[row * size + pivot] / diagonal;
            for (size_t column = pivot; column < size; ++column)
            {
              matrix[row * size + column] -= factor * matrix[pivot * size + column];
            }
            direction[row] -= factor * direction[pivot];
          }
        }
        for (size_t row = size; row-- > 0;)
        {
          double sum = direction[row];
          for (size_t column = row + 1; column < size; ++column) sum -= matrix[row * size + column] * direction[column];
          const double diagonal = matrix[row * size + row];
          direction[row] = std::abs(diagonal) > 0.0 ? sum / diagonal : 0.0;
        }
      }
      for (size_t row = 0; row < active.size(); ++row)
      {
        const size_t comp = active[row];
        surface[comp] = std::clamp(accepted[comp] + damping * direction[row], floor, upper[comp]);
      }
    }
    if (!converged)
    {
      throw std::runtime_error("Error: the film balance of the particle (ParticleTransport "
                               "FilmMassTransferCoefficient) did not converge at node " + std::to_string(grid));
    }

    for (size_t comp = 0; comp < n; ++comp)
    {
      equilibriumPhysisorption[base + comp] = loading[comp];
      surfaceConcentration[base + comp] = surface[comp];
      if (gas && total > 0.0) surfaceMoleFraction[base + comp] = surface[comp] / total;
    }
    // Behind a film the particle takes up what the film brings (or gives what it takes away, with c_s above c), which
    // also holds where the film limits; a surface at the floor is not above the bulk.
    for (size_t comp : active)
    {
      if (surface[comp] <= floor) surfaceConcentration[base + comp] = std::min(floor, bulk[comp]);
      equilibriumPhysisorption[base + comp] =
          particleLoading[base + comp] + filmMassTransferCoefficient[base + comp] *
                                             (bulk[comp] - surfaceConcentration[base + comp]) /
                                             filmUptakeCoefficient[base + comp];
    }
    if (gas) surfacePressure[grid] = pressure;
  }
}

void computePhysisorptionEquilibriumSensitivities(
    std::vector<MixturePrediction>& physisorptionMixtures, size_t numberOfGridPoints, size_t numberOfComponents,
    size_t numberOfAdsorbents, std::span<const double> fractionOfAdsorbent, const std::vector<bool>& hasAdsorbentOfType,
    size_t maxIsothermTerms, std::span<double> idealGasMolFractions, std::span<double> mixtureSensitivity,
    std::span<const double> totalPressure, std::span<const double> cachedPressure, std::span<const double> moleFraction,
    std::span<const double> solidTemperature, MixturePrediction::DrivingForceInput input,
    std::span<const double> concentration, std::span<const double> pH,
    std::span<double> equilibriumPhysisorptionSensitivity, bool pressureOfTheGas)
{
  const size_t blockSize = numberOfComponents * numberOfComponents;
  const bool gas = input == MixturePrediction::DrivingForceInput::MoleFraction;
  std::fill(equilibriumPhysisorptionSensitivity.begin(), equilibriumPhysisorptionSensitivity.end(), 0.0);

  for (size_t grid = 0; grid < numberOfGridPoints + 1; ++grid)
  {
    // the driving forces of computePhysisorptionEquilibriumLoadings
    double sum = 0.0;
    double totalConcentration = 0.0;
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      idealGasMolFractions[comp] = std::max(
          0.0, gas ? moleFraction[grid * numberOfComponents + comp] : concentration[grid * numberOfComponents + comp]);
      sum += idealGasMolFractions[comp];
      totalConcentration += std::max(0.0, concentration[grid * numberOfComponents + comp]);
    }
    for (size_t comp = 0; gas && comp < numberOfComponents; ++comp)
    {
      idealGasMolFractions[comp] =
          sum > 0.0 ? idealGasMolFractions[comp] / sum : 1.0 / static_cast<double>(numberOfComponents);
    }
    // dp_j/dc_l = (P / C)(delta_jl - y_j) for gas; zero when the node holds no gas.
    const double pressurePerConcentration =
        gas && sum > 0.0 && totalConcentration > 0.0 ? totalPressure[grid] / totalConcentration : 0.0;

    std::span<double> block = equilibriumPhysisorptionSensitivity.subspan(grid * blockSize, blockSize);
    for (size_t ads = 0; ads < numberOfAdsorbents; ++ads)
    {
      if (!hasAdsorbentOfType[grid * numberOfAdsorbents + ads]) continue;

      physisorptionMixtures[ads].predictMixtureSensitivities(
          idealGasMolFractions, gas ? totalPressure[grid] : 1.0,
          cachedPressure.subspan((grid * numberOfAdsorbents + ads) * numberOfComponents * maxIsothermTerms,
                                 numberOfComponents * maxIsothermTerms),
          solidTemperature[grid], pH[grid], mixtureSensitivity);

      const double fraction = fractionOfAdsorbent[grid * numberOfAdsorbents + ads];
      for (size_t i = 0; i < numberOfComponents; ++i)
      {
        double compositionSlope = 0.0;
        for (size_t j = 0; j < numberOfComponents && !pressureOfTheGas; ++j)
        {
          compositionSlope += mixtureSensitivity[i + j * numberOfComponents] * idealGasMolFractions[j];
        }
        for (size_t l = 0; l < numberOfComponents; ++l)
        {
          const double slope = mixtureSensitivity[i + l * numberOfComponents];
          block[i + l * numberOfComponents] +=
              fraction * (gas ? pressurePerConcentration * (slope - compositionSlope) : slope);
        }
      }
    }
  }
}

void computeChemisorptionEquilibriumLoadings(
    std::vector<MixturePrediction>& chemisorptionMixtures, size_t numberOfGridPoints, size_t numberOfComponents,
    size_t numberOfAdsorbents, std::span<const double> fractionOfAdsorbent, const std::vector<bool>& hasAdsorbentOfType,
    size_t maxChemisorptionSites, std::pair<size_t, size_t>& iastPerformance, std::span<double> idealGasMolFractions,
    std::span<double> adsorbedMolFractions, std::span<double> numberOfMolecules, std::span<const double> totalPressure,
    std::span<double> equilibriumChemisorption, std::span<double> cachedPressure,
    std::span<double> cachedGrandPotential, std::span<const double> moleFraction, std::span<double> solidTemperature,
    MixturePrediction::DrivingForceInput input, std::span<const double> concentration,
    std::span<const double> pH)
{
  std::fill(equilibriumChemisorption.begin(), equilibriumChemisorption.end(), 0.0);
  const size_t componentBlockSize = (numberOfGridPoints + 1) * numberOfComponents;

  for (size_t grid = 0; grid < numberOfGridPoints + 1; ++grid)
  {
    double sum = 0.0;
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      idealGasMolFractions[comp] = std::max(
          0.0, input == MixturePrediction::DrivingForceInput::MoleFraction
                   ? moleFraction[grid * numberOfComponents + comp]
                   : concentration[grid * numberOfComponents + comp]);
      sum += idealGasMolFractions[comp];
    }
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      if (input == MixturePrediction::DrivingForceInput::MoleFraction)
      {
        idealGasMolFractions[comp] =
            sum > 0.0 ? idealGasMolFractions[comp] / sum : 1.0 / static_cast<double>(numberOfComponents);
      }
    }

    for (size_t ads = 0; ads < numberOfAdsorbents; ++ads)
    {
      if (!hasAdsorbentOfType[grid * numberOfAdsorbents + ads]) continue;

      MixturePrediction& mixture = chemisorptionMixtures[ads];
      std::span<double> spanCachedPressure =
          cachedPressure.subspan((grid * numberOfAdsorbents + ads) * numberOfComponents * maxChemisorptionSites,
                                 numberOfComponents * maxChemisorptionSites);
      std::span<double> spanCachedGrandPotential = cachedGrandPotential.subspan(
          (grid * numberOfAdsorbents + ads) * maxChemisorptionSites, maxChemisorptionSites);
      iastPerformance += mixture.predictMixture(
          idealGasMolFractions,
          input == MixturePrediction::DrivingForceInput::MoleFraction ? totalPressure[grid] : 1.0,
          adsorbedMolFractions, numberOfMolecules, spanCachedPressure, spanCachedGrandPotential,
          solidTemperature[grid], pH[grid], input);

      const double fraction = fractionOfAdsorbent[grid * numberOfAdsorbents + ads];
      for (size_t site = 0; site < mixture.maxIsothermTerms; ++site)
      {
        for (size_t comp = 0; comp < numberOfComponents; ++comp)
        {
          equilibriumChemisorption[site * componentBlockSize + grid * numberOfComponents + comp] +=
              fraction * mixture.equilibriumSiteLoadings[site * numberOfComponents + comp];
        }
      }
    }
  }
}

void computePhysisorption(size_t numberOfGridPoints, size_t numberOfComponents,
                          std::span<const double> massTransferCoefficient,
                          std::span<const double> equilibriumPhysisorption, std::span<const double> physisorption,
                          std::span<double> physisorptionDot)
{
  for (size_t index = 0; index < (numberOfGridPoints + 1) * numberOfComponents; ++index)
  {
    physisorptionDot[index] = massTransferCoefficient[index] * (equilibriumPhysisorption[index] - physisorption[index]);
  }
}

std::vector<size_t> chemisorptionSitesPerComponent(const std::vector<MixturePrediction>& mixtures,
                                                   size_t numberOfComponents)
{
  std::vector<size_t> sites(numberOfComponents, 0);
  for (const MixturePrediction& mixture : mixtures)
  {
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      sites[comp] = std::max(sites[comp], mixture.components[comp].chemisorption.numberOfSites);
    }
  }
  return sites;
}

void computeChemisorption(const std::vector<MixturePrediction>& physisorptionMixtures, size_t numberOfGridPoints,
                          size_t numberOfComponents, size_t numberOfAdsorbents, size_t maxChemisorptionSites,
                          double externalTemperature, std::span<const double> fractionOfAdsorbent,
                          std::span<const double> particleDensities,
                          std::span<const double> equilibriumChemisorption, std::span<const double> concentration,
                          std::span<const double> chemisorption, std::span<double> chemisorptionDot,
                          std::span<const double> poreConcentration, std::span<const double> solidTemperature,
                          std::span<const size_t> sitesOfComponent)
{
  std::fill(chemisorptionDot.begin(), chemisorptionDot.end(), 0.0);
  mdspan3d_const spanEquilibrium(equilibriumChemisorption.data(), maxChemisorptionSites, numberOfGridPoints + 1,
                                 numberOfComponents);
  mdspan3d_const spanChemisorption(chemisorption.data(), maxChemisorptionSites, numberOfGridPoints + 1,
                                   numberOfComponents);
  mdspan3d_mut spanChemisorptionDot(chemisorptionDot.data(), maxChemisorptionSites, numberOfGridPoints + 1,
                                    numberOfComponents);
  mdspan2d_const spanConcentration(concentration.data(), numberOfGridPoints + 1, numberOfComponents);
  mdspan3d_const spanPoreConcentration(poreConcentration.data(), maxChemisorptionSites, numberOfGridPoints + 1,
                                       numberOfComponents);
  constexpr double poreInventoryLimitTime = 1.0e-4;
  const std::vector<size_t> localSites = sitesOfComponent.empty()
                                             ? chemisorptionSitesPerComponent(physisorptionMixtures, numberOfComponents)
                                             : std::vector<size_t>{};
  if (sitesOfComponent.empty()) sitesOfComponent = localSites;

  for (size_t grid = 0; grid < numberOfGridPoints + 1; ++grid)
  {
    const double temperature = solidTemperature.empty() ? externalTemperature : solidTemperature[grid];
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      for (size_t site = 0; site < sitesOfComponent[comp]; ++site)
      {
        double blendedRate = 0.0;
        for (size_t ads = 0; ads < numberOfAdsorbents; ++ads)
        {
          const double fraction = fractionOfAdsorbent[grid * numberOfAdsorbents + ads];
          if (fraction <= 0.0) continue;

          const MultiSiteChemisorption& multisite = physisorptionMixtures[ads].components[comp].chemisorption;
          if (site >= multisite.numberOfSites) continue;
          const Chemisorption& kinetics = multisite.sites[site];
          if (!kinetics.enabled()) continue;

          const double drivingConcentration = kinetics.usesSurfacePoreTransport()
                                                  ? spanPoreConcentration[site, grid, comp]
                                                  : spanConcentration[grid, comp];
          double equilibriumLoading = std::max(0.0, spanEquilibrium[site, grid, comp]);
          if (kinetics.maximumLoading > 0.0)
          {
            equilibriumLoading = std::min(equilibriumLoading, kinetics.maximumLoading);
          }
          double rate =
              kinetics.rate(equilibriumLoading, spanChemisorption[site, grid, comp], drivingConcentration, temperature);
          if (kinetics.usesSurfacePoreTransport())
          {
            // Pore-reservoir concentration removed per unit chemisorbed loading: the reservoir holds the solid
            // volume, so this is the particle density (see computeChemisorptionTransportDerivatives).
            const double gamma = particleDensities[ads];
            if (rate > 0.0 && gamma > 0.0)
            {
              rate = std::min(rate, drivingConcentration / (gamma * poreInventoryLimitTime));
            }
          }

          if (spanChemisorption[site, grid, comp] >= equilibriumLoading)
          {
            rate = std::min(0.0, rate);
          }
          else if (spanChemisorption[site, grid, comp] <= 0.0)
          {
            rate = std::max(0.0, rate);
          }
          blendedRate += fraction * rate;
        }
        spanChemisorptionDot[site, grid, comp] = blendedRate;
      }
    }
  }
}
