#include "jacobian.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <tuple>
#include <utility>

#include "compute.h"
#include "sorption.h"
#include "utils.h"

SorptionJacobian::SorptionJacobian(const Column& column)
    : numberOfComponents(column.numberOfComponents),
      numberOfNodes(column.numberOfGridPoints + 1),
      size(2 * column.numberOfComponents * (column.numberOfGridPoints + 1)),
      // A WENO3 row reaches the concentrations two nodes upstream, up to 5N - 1 positions before the diagonal; with
      // MomentumBalance a row reaches every component of the neighbouring cells through the velocity, up to 3N - 1.
      bandwidth((column.convectionScheme != Column::ConvectionScheme::Upwind              ? 5
                 : column.boundaryCondition == Column::BoundaryCondition::MomentumBalance ? 3
                                                                                          : 2) *
                column.numberOfComponents),
      leadingDimension(3 * bandwidth + 1),
      band(leadingDimension * size, 0.0),
      equilibriumSensitivity((column.numberOfGridPoints + 1) * column.numberOfComponents * column.numberOfComponents),
      mixtureSensitivity(column.numberOfComponents * column.numberOfComponents)
{
}

void SorptionJacobian::gather(std::span<const double> concentration, std::span<const double> loading,
                              std::span<double> nodeMajor) const noexcept
{
  for (size_t node = 0; node < numberOfNodes; ++node)
  {
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      nodeMajor[concentrationIndex(node, comp)] = concentration[node * numberOfComponents + comp];
      nodeMajor[loadingIndex(node, comp)] = loading[node * numberOfComponents + comp];
    }
  }
}

void SorptionJacobian::scatter(std::span<const double> nodeMajor, std::span<double> concentration,
                               std::span<double> loading) const noexcept
{
  for (size_t node = 0; node < numberOfNodes; ++node)
  {
    for (size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      concentration[node * numberOfComponents + comp] = nodeMajor[concentrationIndex(node, comp)];
      loading[node * numberOfComponents + comp] = nodeMajor[loadingIndex(node, comp)];
    }
  }
}

namespace
{
/**
 * \brief Adds the WENO3 convection of computeMassDerivatives to the concentration rows: the derivatives of the face
 *        fluxes with respect to the concentrations of the nodes i - 1, i, and i + 1 of each face i with v_i >= 0, and
 *        of the nodes i, i + 1, and i + 2 of each face with v_i < 0.
 *
 * In the gas phase F_ik = eps_i v_i C_u f_ik / S_i, with C_u the total concentration of the node upstream of the face,
 * f_ik the face value of the mole fraction y_k = c_k / C, and S_i = sum_k f_ik, so that every component couples to
 * every other; in the liquid phase F_ik = eps_i v_i f_ik with f the face value of c_k. Node 0 holds the inlet-face
 * value, and node N + 1 stands for the value at the face z_N for inflow there (outletFace), which changes with c_N by
 * outletSlope. faceConcentration, when given, receives the concentration F_ik / (eps_i v_i) that each face transports.
 */
void addWenoConvection(const Column& column, std::span<const double> concentration, std::span<const double> outletFace,
                       std::span<const double> outletSlope, SorptionJacobian& jacobian,
                       std::span<double> faceConcentration)
{
  const size_t n = column.numberOfComponents;
  const size_t nodes = column.numberOfGridPoints + 1;
  const size_t outlet = column.numberOfGridPoints;
  const bool gas = column.fluidPhase == Column::FluidPhase::Gas;

  // The node concentrations with node N + 1 appended, the reconstructed node values u (mole fractions or
  // concentrations), their face values, and the slopes d f_ik / d u_jk with respect to the three source nodes of the
  // face, in the order of their index.
  std::vector<double> extended(concentration.begin(), concentration.begin() + static_cast<std::ptrdiff_t>(nodes * n));
  extended.insert(extended.end(), outletFace.begin(), outletFace.end());
  std::vector<double> total(nodes + 1, 0.0);
  for (size_t node = 0; node <= nodes; ++node)
  {
    for (size_t comp = 0; comp < n; ++comp) total[node] += std::max(0.0, extended[node * n + comp]);
  }
  std::vector<double> nodeValues((nodes + 1) * n);
  for (size_t node = 0; node <= nodes; ++node)
  {
    for (size_t comp = 0; comp < n; ++comp)
    {
      const double value = extended[node * n + comp];
      nodeValues[node * n + comp] = gas ? (total[node] > 0.0 ? std::max(0.0, value) / total[node] : 0.0) : value;
    }
  }
  const bool anyReverseFace = std::any_of(column.interstitialGasVelocity.begin(), column.interstitialGasVelocity.end(),
                                          [](double velocity) { return velocity < 0.0; });
  std::vector<double> faceValues(nodes * n);
  std::vector<double> faceSlopes(3 * nodes * n);
  std::vector<double> values(nodes), faces(nodes), lower(nodes), centre(nodes), upper(nodes);
  std::vector<double> reverseFaces(nodes), downstream(nodes), reverseCentre(nodes), upstream(nodes);
  for (size_t comp = 0; comp < n; ++comp)
  {
    for (size_t node = 0; node < nodes; ++node) values[node] = nodeValues[node * n + comp];
    computeWENO(values, column.columnDistances, faces);
    computeWENOLinearization(values, column.columnDistances, lower, centre, upper);
    if (anyReverseFace)
    {
      const double inflow = nodeValues[nodes * n + comp];
      computeWENOReverse(values, inflow, column.columnDistances, reverseFaces);
      computeWENOReverseLinearization(values, inflow, column.columnDistances, downstream, reverseCentre, upstream);
    }
    for (size_t node = 0; node < nodes; ++node)
    {
      const bool reverseFace = column.interstitialGasVelocity[node] < 0.0;
      faceValues[node * n + comp] = reverseFace ? reverseFaces[node] : faces[node];
      faceSlopes[3 * (node * n + comp)] = reverseFace ? downstream[node] : lower[node];
      faceSlopes[3 * (node * n + comp) + 1] = reverseFace ? reverseCentre[node] : centre[node];
      faceSlopes[3 * (node * n + comp) + 2] = reverseFace ? upstream[node] : upper[node];
    }
  }

  std::vector<double> block(n * n);
  for (size_t face = 0; face < nodes; ++face)
  {
    double faceSum = 0.0;
    for (size_t comp = 0; comp < n; ++comp) faceSum += faceValues[face * n + comp];
    const double velocity = column.interstitialGasVelocity[face];
    const double superficialVelocity = column.totalVoidFraction[face] * velocity;
    // The source nodes are face - 1 ... face + 1 (slots 0 ... 2) for v >= 0, face ... face + 2 for v < 0; the node
    // upstream of the face is the centre one.
    const size_t first = velocity < 0.0 ? face : face - 1;  // wraps for face 0, whose slot 0 is skipped
    const size_t upwind = velocity < 0.0 ? face + 1 : face;
    for (size_t k = 0; k < n && !faceConcentration.empty(); ++k)
    {
      faceConcentration[face * n + k] = !gas            ? faceValues[face * n + k]
                                        : faceSum > 0.0 ? total[upwind] * faceValues[face * n + k] / faceSum
                                                        : 0.0;
    }
    for (size_t slot = 0; slot < 3; ++slot)
    {
      const size_t source = first + slot;
      if ((velocity >= 0.0 && face == 0 && slot == 0) || source > nodes) continue;
      if (velocity >= 0.0 && source >= nodes) continue;
      // block = dF_face,k / dc_source,m
      std::fill(block.begin(), block.end(), 0.0);
      bool nonzero = false;
      if (gas)
      {
        if (faceSum <= 0.0 || total[source] <= 0.0) continue;
        const double scale = superficialVelocity * total[upwind] / (faceSum * total[source]);
        double weightedSlope = 0.0;
        for (size_t comp = 0; comp < n; ++comp)
        {
          weightedSlope += faceSlopes[3 * (face * n + comp) + slot] * nodeValues[source * n + comp];
        }
        for (size_t k = 0; k < n; ++k)
        {
          const double normalized = faceValues[face * n + k] / faceSum;
          const double slope = faceSlopes[3 * (face * n + k) + slot];
          for (size_t m = 0; m < n; ++m)
          {
            if (extended[source * n + m] <= 0.0) continue;  // the clamp max(0, c)
            const double fractionSlope = slope * ((k == m ? 1.0 : 0.0) - nodeValues[source * n + k]);
            const double sumSlope = faceSlopes[3 * (face * n + m) + slot] - weightedSlope;
            block[k + m * n] =
                (source == upwind ? superficialVelocity * normalized : 0.0) +
                scale * (fractionSlope - normalized * sumSlope);
            nonzero = true;
          }
        }
      }
      else
      {
        for (size_t k = 0; k < n; ++k)
        {
          block[k + k * n] = superficialVelocity * faceSlopes[3 * (face * n + k) + slot];
          nonzero = true;
        }
      }
      if (!nonzero) continue;

      // The flux through face i leaves cell i and enters cell i + 1; node N + 1 is c_N through outletSlope.
      const size_t target = std::min(source, outlet);
      for (const auto& [node, sign] : {std::pair{face, -1.0}, std::pair{face + 1, 1.0}})
      {
        if (node == 0 || node >= nodes) continue;
        const double factor =
            sign / std::max(1e-30, gridSpacing(column.columnDistances, node) * column.totalVoidFraction[node]);
        for (size_t k = 0; k < n; ++k)
        {
          for (size_t m = 0; m < n; ++m)
          {
            if (block[k + m * n] == 0.0) continue;
            const double chain = source == nodes ? outletSlope[m] : 1.0;
            jacobian(jacobian.concentrationIndex(node, k), jacobian.concentrationIndex(target, m)) +=
                factor * block[k + m * n] * chain;
          }
        }
      }
    }
  }
}
}  // namespace

void assembleSorptionJacobian(Column& column, std::span<const double> concentration,
                              std::span<const double> gasTemperature, std::span<const double> solidTemperature,
                              SorptionJacobian& jacobian)
{
  const size_t n = column.numberOfComponents;
  const size_t outlet = column.numberOfGridPoints;
  const bool gas = column.fluidPhase == Column::FluidPhase::Gas;
  // shortcut: TVD and WENO5 take the linearization of WENO3, which W-methods and Newton iterations allow; their own
  // derivatives (WENO5 reaches a node further) are worth it only if these schemes turn out to cost steps.
  const bool weno = column.convectionScheme != Column::ConvectionScheme::Upwind;
  const bool reverse = column.flowDirection == Column::FlowDirection::Reverse;
  // With a film in front of the particle the equilibrium is that of the fluid behind it (the state of the last
  // precompute), and the rates below take the factor of the film.
  const bool film = column.filmResistance;
  computePhysisorptionEquilibriumSensitivities(
      column.physisorptionMixtures, column.numberOfGridPoints, n, column.numberOfAdsorbents, column.fractionOfAdsorbent,
      column.hasAdsorbentOfType, column.maxIsothermTerms, column.idealGasMolFractions, jacobian.mixtureSensitivity,
      film ? std::span<const double>(column.filmSurfacePressure) : std::span<const double>(column.totalPressure),
      column.cachedPressure,
      film ? std::span<const double>(column.filmSurfaceMoleFraction) : std::span<const double>(column.moleFraction),
      solidTemperature,
      gas ? MixturePrediction::DrivingForceInput::MoleFraction : MixturePrediction::DrivingForceInput::Concentration,
      film ? std::span<const double>(column.filmSurfaceConcentration) : concentration, column.pH,
      jacobian.equilibriumSensitivity, column.boundaryCondition == Column::BoundaryCondition::MomentumBalance);
  std::fill(jacobian.band.begin(), jacobian.band.end(), 0.0);

  // Danckwerts inlet: computeMassDerivatives transports the inlet-face value c_b = (u c_in + g c_1) / (u + g) in place
  // of the feed c_in at node 0, with g = D over half the first cell (WENO3) or the first dispersion distance (upwind).
  // In a reverse step node 0 is replaced by the first cell. inletWeights holds u, g, and u + g, with dc_b/dc_in =
  // u / (u + g) and dc_b/dc_1 = g / (u + g).
  std::vector<double> transported(concentration.begin(), concentration.end());
  std::vector<std::array<double, 3>> inletWeights(n, {1.0, 0.0, 1.0});
  const bool danckwerts = column.inletCondition == Column::InletCondition::Danckwerts;
  const double inflowVelocity =
      std::max(0.0, column.totalVoidFraction[0] * column.interstitialGasVelocity[0] / column.totalVoidFraction[1]);
  if (reverse)
  {
    for (size_t comp = 0; comp < n; ++comp)
    {
      transported[comp] = concentration[n + comp];
      inletWeights[comp] = {0.0, 1.0, 1.0};
    }
  }
  else if (danckwerts)
  {
    const double firstSpacing = gridSpacing(column.columnDistances, 1);
    const double inletDistance = weno         ? 0.5 * firstSpacing
                                 : outlet > 1 ? 0.5 * (firstSpacing + gridSpacing(column.columnDistances, 2))
                                              : firstSpacing;
    for (size_t comp = 0; comp < n; ++comp)
    {
      const double inletConductance = column.axialDispersionCoefficient[n + comp] / std::max(1e-30, inletDistance);
      const double sum = inflowVelocity + inletConductance;
      if (sum > 0.0)
      {
        transported[comp] = (inflowVelocity * concentration[comp] + inletConductance * concentration[n + comp]) / sum;
        inletWeights[comp] = {inflowVelocity, inletConductance, sum};
      }
    }
  }

  // Gas that flows in at z = L, as in computeMassDerivatives: the face value c_b of the product-end gas (or of the last
  // cell), with outletSlope = dc_b/dc_N, and the dispersion across that face.
  const double lastSpacing = gridSpacing(column.columnDistances, outlet);
  const double outletDistance = weno         ? 0.5 * lastSpacing
                                : outlet > 1 ? 0.5 * (lastSpacing + gridSpacing(column.columnDistances, outlet - 1))
                                             : lastSpacing;
  const double outletInflowVelocity = std::max(0.0, -column.interstitialGasVelocity[outlet]);
  const bool outletDispersion = danckwerts ? outletInflowVelocity > 0.0 : reverse;
  const bool followsLastCell = column.productEndConcentration.empty();
  std::vector<double> outletFace(transported.begin() + static_cast<std::ptrdiff_t>(outlet * n), transported.end());
  std::vector<double> outletSlope(n, 1.0);
  if (outletInflowVelocity > 0.0 || reverse)
  {
    for (size_t comp = 0; comp < n; ++comp)
    {
      const double last = transported[outlet * n + comp];
      const double reservoir = followsLastCell ? last : column.productEndConcentration[comp];
      if (!danckwerts)
      {
        outletFace[comp] = reservoir;
        outletSlope[comp] = followsLastCell ? 1.0 : 0.0;
        continue;
      }
      if (outletInflowVelocity <= 0.0) continue;
      const double conductance = column.axialDispersionCoefficient[outlet * n + comp] / std::max(1e-30, outletDistance);
      const double sum = outletInflowVelocity + conductance;
      outletFace[comp] = (outletInflowVelocity * reservoir + conductance * last) / sum;
      outletSlope[comp] = followsLastCell ? 1.0 : conductance / sum;
    }
  }

  for (size_t node = 0; node <= outlet; ++node)
  {
    const std::span<const double> sensitivity(jacobian.equilibriumSensitivity.data() + node * n * n, n * n);
    for (size_t comp = 0; comp < n; ++comp)
    {
      // LDF rate r = k (q* - q); the concentration rows lose loadingPrefactor r. Behind a film q* is that of the
      // surface concentration c_s, with k_f (c - c_s) = alpha (q*(c_s) - q): dc_s/dc = k_f / (k_f + alpha dq*/dc_s) and
      // dq*/dq = 1 - dc_s/dc for one component, which scales both entries of the rate (the other components of a
      // mixture are left out of this factor, which a W-method and a Newton iteration allow).
      const size_t c = jacobian.concentrationIndex(node, comp);
      const size_t q = jacobian.loadingIndex(node, comp);
      const double filmCoefficient = film ? column.filmMassTransferCoefficient[node * n + comp] : 0.0;
      const double filmUptake = film ? column.filmUptakeCoefficient[node * n + comp] : 0.0;
      const double rate =
          column.massTransferCoefficient[node * n + comp] *
          (filmCoefficient > 0.0 && filmUptake > 0.0
               ? filmCoefficient / (filmCoefficient + filmUptake * std::max(0.0, sensitivity[comp + comp * n]))
               : 1.0);
      jacobian(q, q) = -rate;
      for (size_t other = 0; other < n; ++other)
      {
        jacobian(q, jacobian.concentrationIndex(node, other)) = rate * sensitivity[comp + other * n];
      }
      if (node == 0)
      {
        // The inlet concentrations are prescribed; those of a forward step follow a pressure ramp.
        if (!reverse) jacobian(c, c) = column.relativePressureRate;
        continue;
      }

      const double prefactor = column.loadingPrefactor[node];
      jacobian(c, q) = prefactor * rate;
      for (size_t other = 0; other < n; ++other)
      {
        jacobian(c, jacobian.concentrationIndex(node, other)) = -prefactor * rate * sensitivity[comp + other * n];
      }

      // Upwind convection with the velocity of the last precompute; fluxes are superficial. Each face takes the node
      // upstream of it, the value at z = L for inflow there. WENO3 convection follows below.
      const double hm = gridSpacing(column.columnDistances, node);
      const size_t upstream = jacobian.concentrationIndex(node - 1, comp);
      if (!weno)
      {
        const double denominator = std::max(1e-30, hm * column.totalVoidFraction[node]);
        const double lowerFlux =
            column.totalVoidFraction[node - 1] * column.interstitialGasVelocity[node - 1] / denominator;
        const double upperFlux = column.totalVoidFraction[node] * column.interstitialGasVelocity[node] / denominator;
        jacobian(c, column.interstitialGasVelocity[node - 1] >= 0.0 ? upstream : c) += lowerFlux;
        if (column.interstitialGasVelocity[node] >= 0.0)
        {
          jacobian(c, c) -= upperFlux;
        }
        else if (node < outlet)
        {
          jacobian(c, jacobian.concentrationIndex(node + 1, comp)) -= upperFlux;
        }
        else
        {
          jacobian(c, c) -= upperFlux * outletSlope[comp];
        }
      }

      // Axial dispersion: three-point second difference, zero gradient at the outlet; with WENO3 the inlet value lies
      // on the inlet face, half a cell from the centre of the first cell.
      const double dispersion = column.axialDispersionCoefficient[node * n + comp];
      if (node == outlet)
      {
        const double inverseSpacing = 1.0 / std::max(1e-30, hm);
        jacobian(c, upstream) += dispersion * inverseSpacing * inverseSpacing;
        jacobian(c, c) -= dispersion * inverseSpacing * inverseSpacing;
        if (outletDispersion)
        {
          jacobian(c, c) += dispersion * (outletSlope[comp] - 1.0) / std::max(1e-30, lastSpacing * outletDistance);
        }
      }
      else if (weno && node == 1)
      {
        const double hp = gridSpacing(column.columnDistances, node + 1);
        const double downstreamCoefficient = dispersion / std::max(1e-30, 0.5 * (hm + hp) * hm);
        const double upstreamCoefficient = dispersion / std::max(1e-30, 0.5 * hm * hm);
        jacobian(c, jacobian.concentrationIndex(node + 1, comp)) += downstreamCoefficient;
        jacobian(c, c) -= downstreamCoefficient + upstreamCoefficient;
        jacobian(c, upstream) += upstreamCoefficient;
      }
      else
      {
        const double hp = gridSpacing(column.columnDistances, node + 1);
        const double denominator = std::max(1e-30, hm * hp * (hm + hp));
        jacobian(c, upstream) += 2.0 * dispersion * hp / denominator;
        jacobian(c, c) -= 2.0 * dispersion * (hm + hp) / denominator;
        jacobian(c, jacobian.concentrationIndex(node + 1, comp)) += 2.0 * dispersion * hm / denominator;
      }
    }
  }
  // MomentumBalance: the velocity of a face follows the gas of its two cells (updateVelocityAndPressure), so that the
  // flux eps_i v_i phi_ik through it changes with their concentrations through v_i as well. phi is the concentration
  // that the face transports; at an end with inflow it is the port gas, the convective and dispersive inflow of a
  // Danckwerts end together.
  const bool momentumBalance = column.boundaryCondition == Column::BoundaryCondition::MomentumBalance;
  std::vector<double> faceConcentration(momentumBalance ? (outlet + 1) * n : 0);
  if (weno) addWenoConvection(column, transported, outletFace, outletSlope, jacobian, faceConcentration);
  // The entries for node 0 are those of its stencil value: c_b of a Danckwerts inlet, with dc_b/dc_in = u / (u + g) and
  // dc_b/dc_1 = g / (u + g), or the first cell in a reverse step.
  if (danckwerts || reverse)
  {
    for (size_t node = 1; node <= std::min<size_t>(2, outlet); ++node)
    {
      for (size_t row = 0; row < n; ++row)
      {
        const size_t c = jacobian.concentrationIndex(node, row);
        for (size_t comp = 0; comp < n; ++comp)
        {
          const size_t inlet = jacobian.concentrationIndex(0, comp);
          const auto& [first, second, sum] = inletWeights[comp];
          if (jacobian.entry(c, inlet) == 0.0) continue;
          const double inletCoefficient = jacobian(c, inlet);
          jacobian(c, inlet) = inletCoefficient * first / sum;
          jacobian(c, jacobian.concentrationIndex(1, comp)) += inletCoefficient * second / sum;
        }
      }
    }
  }

  if (momentumBalance)
  {
    double productEndDensity = followsLastCell ? column.gasDensity[outlet] : 0.0;
    for (size_t comp = 0; comp < n; ++comp)
    {
      if (!followsLastCell)
        productEndDensity += column.productEndConcentration[comp] * column.components[comp].molecularWeight;
      for (size_t face = 1; face < outlet && !weno; ++face)
      {
        faceConcentration[face * n + comp] =
            transported[(column.interstitialGasVelocity[face] >= 0.0 ? face : face + 1) * n + comp];
      }
      faceConcentration[comp] = column.interstitialGasVelocity[0] >= 0.0 ? concentration[comp] : transported[n + comp];
      faceConcentration[outlet * n + comp] = column.interstitialGasVelocity[outlet] >= 0.0 || followsLastCell
                                                 ? transported[outlet * n + comp]
                                                 : column.productEndConcentration[comp];
    }
    jacobian.velocityByConcentration.assign(2 * (outlet + 1) * n, 0.0);
    jacobian.velocityByTemperature.assign(2 * (outlet + 1), 0.0);
    jacobian.temperatureCoupling.assign(3 * (outlet + 1) * n, 0.0);
    // The flux into the column is eps v phi at z = 0 and -eps v phi at z = L.
    jacobian.streamByVelocity.assign(2 * n, 0.0);
    for (size_t comp = 0; comp < n; ++comp)
    {
      jacobian.streamByVelocity[comp] = column.totalVoidFraction[0] * faceConcentration[comp];
      jacobian.streamByVelocity[n + comp] = -column.totalVoidFraction[outlet] * faceConcentration[outlet * n + comp];
    }
    for (size_t face = 0; face <= outlet; ++face)
    {
      const bool interior = face > 0 && face < outlet;
      if (!interior && column.ports[face == 0 ? 0 : 1].mode != Column::Port::Mode::Pressure) continue;
      // The law A v + B rho v |v| = -dP/dz, with dP/dz over the distance between the cell centres (half a cell to a
      // port) and the mean density of the two sides: dv = -(d(dP/dz) + B v |v| d rho) / (A + 2 B rho |v|).
      const double velocity = column.interstitialGasVelocity[face];
      const PressureDropLaw& law = column.pressureDropLaw[face];
      const double density =
          0.5 * (column.gasDensity[face] + (face < outlet ? column.gasDensity[face + 1] : productEndDensity));
      const double resistance = law.viscousCoefficient * column.dynamicViscosity +
                                2.0 * law.inertialCoefficient * density * std::abs(velocity);
      if (resistance <= 0.0) continue;
      const double distance = 0.5 * ((face > 0 ? gridSpacing(column.columnDistances, face) : 0.0) +
                                     (face < outlet ? gridSpacing(column.columnDistances, face + 1) : 0.0));
      for (size_t side = 0; side < 2; ++side)
      {
        const size_t source = face + side;
        if (source > outlet) continue;
        // The pressure P = R T_g C of the node below the face drives the gas up. The pressures of the ports are set,
        // but the gas of node 0 is part of the state and of the mean density; the last cell counts twice in that
        // density when the product-end gas is its own.
        const double byPressure = source == 0 ? 0.0 : (side == 0 ? 1.0 : -1.0) / (distance * resistance);
        const double densityShare = face == outlet && followsLastCell ? 1.0 : 0.5;
        const std::span<double> byConcentration(jacobian.velocityByConcentration.data() + (2 * face + side) * n, n);
        for (size_t m = 0; m < n; ++m)
        {
          byConcentration[m] = byPressure * R * gasTemperature[source] -
                               law.inertialCoefficient * velocity * std::abs(velocity) * densityShare *
                                   column.components[m].molecularWeight / resistance;
        }
        const double byTemperature = byPressure * R * column.totalConcentration[source];
        jacobian.velocityByTemperature[2 * face + side] = byTemperature;
        // The flux through face i leaves cell i and enters cell i + 1.
        for (const auto& [node, sign] : {std::pair{face, -1.0}, std::pair{face + 1, 1.0}})
        {
          if (node == 0 || node > outlet) continue;
          const double factor =
              sign * column.totalVoidFraction[face] /
              std::max(1e-30, gridSpacing(column.columnDistances, node) * column.totalVoidFraction[node]);
          for (size_t k = 0; k < n; ++k)
          {
            const double fluxPerVelocity = factor * faceConcentration[face * n + k];
            for (size_t m = 0; m < n; ++m)
            {
              jacobian(jacobian.concentrationIndex(node, k), jacobian.concentrationIndex(source, m)) +=
                  fluxPerVelocity * byConcentration[m];
            }
            jacobian.temperatureCoupling[(3 * node + source + 1 - node) * n + k] += fluxPerVelocity * byTemperature;
          }
        }
      }
    }
  }
}

LocalJacobian::LocalJacobian(const Column& column)
    : numberOfComponents(column.numberOfComponents),
      chemistry(!column.reactions.empty() ||
                std::ranges::any_of(column.chemisorptionSites, [](size_t sites) { return sites > 0; }))
{
  const ColumnStateLayout layout = column.stateLayout();
  const size_t nodes = layout.nodeCount();
  for (size_t block = 1; block < (chemistry ? layout.componentBlockCount() : 2); ++block)
  {
    fieldOffsets.push_back(block * layout.componentBlockSize());
  }
  shellField = fieldOffsets.size();
  for (size_t shell = 0; shell < layout.numberOfShells; ++shell)
  {
    fieldOffsets.push_back(layout.shellOffset() + shell * layout.componentBlockSize());
  }
  numberOfLocal = fieldOffsets.size() * numberOfComponents;
  for (size_t comp = 0; comp < numberOfComponents; ++comp)
  {
    for (size_t offset : fieldOffsets) stateOffsets.push_back(offset + comp);
  }
  local.assign(nodes * numberOfLocal * numberOfLocal, 0.0);
  byConcentration.assign(nodes * numberOfLocal * numberOfComponents, 0.0);
  concentrationByLocal.assign(nodes * numberOfLocal * numberOfComponents, 0.0);
  chemisorptionSensitivity.assign(chemistry ? nodes * numberOfComponents * numberOfComponents : 0, 0.0);
}

void assembleLocalJacobian(Column& column, SorptionJacobian& jacobian, LocalJacobian& local)
{
  const size_t n = column.numberOfComponents;
  const size_t nodes = column.numberOfGridPoints + 1;
  std::ranges::fill(local.local, 0.0);
  std::ranges::fill(local.byConcentration, 0.0);
  std::ranges::fill(local.concentrationByLocal, 0.0);

  // Physisorption is field 0: the linear driving force of the sorption Jacobian.
  for (size_t node = 0; node < nodes; ++node)
  {
    for (size_t comp = 0; comp < n; ++comp)
    {
      const size_t q = jacobian.loadingIndex(node, comp);
      const size_t row = local.index(0, comp);
      local(node, row, row) = jacobian(q, q);
      local.toConcentration(node, comp, row) = jacobian(jacobian.concentrationIndex(node, comp), q);
      for (size_t other = 0; other < n; ++other)
      {
        local.fromConcentration(node, row, other) = jacobian(q, jacobian.concentrationIndex(node, other));
      }
    }
  }

  // HSDM (computeDerivatives): the particle takes up through its outermost radial cell, at 2 N (k / 5) against the k of
  // the linear driving force, and the cells exchange through the faces between them. Node 0 has no cells.
  const size_t shells = column.numberOfShells;
  const double cells = static_cast<double>(shells);
  for (size_t node = 1; node < nodes && shells > 0; ++node)
  {
    for (size_t comp = 0; comp < n; ++comp)
    {
      const size_t particle = local.index(0, comp);
      const size_t last = local.index(local.shellField + shells - 1, comp);
      const double scale = 0.4 * cells;
      const double surface = scale * local(node, particle, particle);  // -2 N (k / 5), with the factor of a film
      const double lastVolume = 1.0 - std::pow((cells - 1.0) / cells, 3);
      local(node, particle, particle) = 0.0;
      local(node, particle, last) = surface;
      local.toConcentration(node, comp, last) = scale * local.toConcentration(node, comp, particle);
      local.toConcentration(node, comp, particle) = 0.0;
      for (size_t other = 0; other < n; ++other)
      {
        double& slope = local.fromConcentration(node, particle, other);
        jacobian(jacobian.concentrationIndex(node, comp), jacobian.concentrationIndex(node, other)) -=
            (scale - 1.0) * column.loadingPrefactor[node] * slope;
        slope *= scale;
        local.fromConcentration(node, last, other) = slope / lastVolume;
      }
      const double rate = column.massTransferCoefficient[node * n + comp] / 5.0;
      for (size_t shell = 0; shell < shells; ++shell)
      {
        const size_t row = local.index(local.shellField + shell, comp);
        const double lower = static_cast<double>(shell) / cells;
        const double upper = static_cast<double>(shell + 1) / cells;
        const double volume = upper * upper * upper - lower * lower * lower;
        const double inner = rate * lower * lower * cells / volume;
        const double outer = shell + 1 < shells ? rate * upper * upper * cells / volume : -surface / volume;
        local(node, row, row) = -inner - outer;
        if (shell > 0) local(node, row, row - 1) = inner;
        if (shell + 1 < shells) local(node, row, row + 1) = outer;
      }
    }
  }
  if (!local.chemistry) return;

  // The fields of site s, as in ColumnStateLayout: chemisorbed loading 1 + s, then the surface and the pore
  // concentrations of all sites.
  const size_t sites = std::max<size_t>(1, column.maxChemisorptionSites);
  const size_t siteBlock = nodes * n;
  if (column.maxChemisorptionSites > 0)
  {
    computePhysisorptionEquilibriumSensitivities(
        column.chemisorptionMixtures, column.numberOfGridPoints, n, column.numberOfAdsorbents,
        column.fractionOfAdsorbent, column.hasAdsorbentOfType, column.maxChemisorptionSites,
        column.idealGasMolFractions, jacobian.mixtureSensitivity, column.totalPressure,
        column.cachedChemisorptionPressure, column.moleFraction, column.solidTemperature,
        column.fluidPhase == Column::FluidPhase::Gas ? MixturePrediction::DrivingForceInput::MoleFraction
                                                     : MixturePrediction::DrivingForceInput::Concentration,
        column.concentration, column.pH, local.chemisorptionSensitivity,
        column.boundaryCondition == Column::BoundaryCondition::MomentumBalance);
  }
  constexpr double poreInventoryLimitTime = 1.0e-4;  // that of computeChemisorption
  for (size_t node = 0; node < nodes; ++node)
  {
    const double temperature = column.solidTemperature[node];
    const double prefactor = column.loadingPrefactor[node];
    for (size_t comp = 0; comp < n; ++comp)
    {
      const size_t c = jacobian.concentrationIndex(node, comp);
      double equilibriumOfSites = 0.0;
      for (size_t site = 0; site < column.chemisorptionSites[comp]; ++site)
      {
        equilibriumOfSites += std::max(0.0, column.equilibriumChemisorption[site * siteBlock + node * n + comp]);
      }
      for (size_t site = 0; site < column.chemisorptionSites[comp]; ++site)
      {
        const size_t row = local.index(1 + site, comp);
        const size_t surface = local.index(1 + sites + site, comp);
        const size_t pore = local.index(1 + 2 * sites + site, comp);
        const size_t index = site * siteBlock + node * n + comp;
        const double loading = column.chemisorption[index];
        const double equilibrium = std::max(0.0, column.equilibriumChemisorption[index]);
        // shortcut: the mixture sensitivities are those of all sites of a component together, and a site takes its
        // share of the equilibrium loading of them; exact for one site, per-site sensitivities if several sites with
        // different isotherms cost steps.
        const double share = equilibriumOfSites > 0.0
                                 ? equilibrium / equilibriumOfSites
                                 : 1.0 / static_cast<double>(column.chemisorptionSites[comp]);
        bool poreTransport = false;
        double direct = 0.0;         // fraction of the adsorbents that take up from the bulk
        double film = 0.0;           // film coefficient per solid volume, into the surface reservoir
        double fluidFilm = 0.0;      // and per fluid volume, out of the bulk
        double poreDiffusion = 0.0;  // linear driving force between the surface and pore reservoirs
        for (size_t ads = 0; ads < column.numberOfAdsorbents; ++ads)
        {
          const double fraction = column.fractionOfAdsorbent[node * column.numberOfAdsorbents + ads];
          const MultiSiteChemisorption& multisite = column.physisorptionMixtures[ads].components[comp].chemisorption;
          if (fraction <= 0.0 || site >= multisite.numberOfSites || !multisite.sites[site].enabled()) continue;
          const Chemisorption& kinetics = multisite.sites[site];
          const bool pores = kinetics.usesSurfacePoreTransport();
          const double driving = pores ? column.poreConcentration[index] : column.concentration[node * n + comp];
          // The rate of computeChemisorption with its limits: the derivatives of the branch that it takes.
          const double rate = kinetics.rate(equilibrium, loading, driving, temperature);
          std::array<double, 3> slopes = kinetics.rateDerivatives(equilibrium, loading, driving, temperature);
          const double inventory = column.particleDensities[ads] * poreInventoryLimitTime;
          const bool limited = pores && rate > 0.0 && inventory > 0.0 && rate > driving / inventory;
          if (limited) slopes = {0.0, 1.0 / inventory, 0.0};
          const double taken = limited ? driving : rate;  // the sign of the rate after the inventory limit
          const double capped = kinetics.maximumLoading > 0.0 ? std::min(equilibrium, kinetics.maximumLoading)
                                                               : equilibrium;
          if (loading >= capped ? taken > 0.0 : loading <= 0.0 && taken < 0.0) slopes = {0.0, 0.0, 0.0};

          local(node, row, row) += fraction * slopes[0];
          (pores ? local(node, row, pore) : local.fromConcentration(node, row, comp)) += fraction * slopes[1];
          for (size_t other = 0; other < n; ++other)
          {
            local.fromConcentration(node, row, other) +=
                fraction * slopes[2] * share * local.chemisorptionSensitivity[(node * n + other) * n + comp];
          }
          if (!pores)
          {
            direct += fraction;
            continue;
          }
          poreTransport = true;
          const double filmCoefficient = std::max(0.0, kinetics.filmMassTransferCoefficient);
          const double length = std::max(1.0e-30, column.geometries[ads].dimensions.poreDiffusionLength);
          film += fraction * column.geometries[ads].contactAreas.solidFluidPerSolidVolume * filmCoefficient;
          fluidFilm += fraction * column.geometries[ads].contactAreas.fluidSolidPerFluidVolume * filmCoefficient;
          poreDiffusion +=
              fraction * 15.0 * std::max(0.0, kinetics.poreDiffusivity) / std::max(1.0e-30, length * length);
        }

        // The bulk loses the uptake of the direct fraction and the film flux (computeBulkSpeciesSink); node 0 is the
        // prescribed inlet.
        if (node > 0)
        {
          local.toConcentration(node, comp, row) -= prefactor * direct * local(node, row, row);
          for (size_t other = 0; other < n; ++other)
          {
            jacobian(c, jacobian.concentrationIndex(node, other)) -=
                prefactor * direct * local.fromConcentration(node, row, other);
          }
        }
        if (!poreTransport) continue;
        // The surface reservoir between the film and the pore reservoir, which loses poreLoadingConversion times the
        // chemisorption rate (computeChemisorptionTransportDerivatives).
        if (node > 0)
        {
          local.toConcentration(node, comp, pore) -= prefactor * direct * local(node, row, pore);
          local.toConcentration(node, comp, surface) += fluidFilm;
          jacobian(c, c) -= fluidFilm;
        }
        const double conversion = column.poreLoadingConversion[node];
        local(node, pore, row) -= conversion * local(node, row, row);
        local(node, pore, pore) -= conversion * local(node, row, pore) + poreDiffusion;
        local(node, pore, surface) += poreDiffusion;
        for (size_t other = 0; other < n; ++other)
        {
          local.fromConcentration(node, pore, other) -= conversion * local.fromConcentration(node, row, other);
        }
        local(node, surface, surface) -= film + poreDiffusion;
        local(node, surface, pore) += poreDiffusion;
        local.fromConcentration(node, surface, comp) += film;
      }
    }
  }

  // Reactions (computeReactionDerivatives): the sources of the species of each reaction by its activities, which are
  // the states of one field, or the concentrations for a bulk reaction.
  std::vector<double> activity(n);
  std::vector<double> slopes(n);
  for (const Reaction& reaction : column.reactions)
  {
    if (!reaction.enabled()) continue;
    const bool bulk = reaction.phase == Reaction::Phase::BulkConcentration;
    const size_t field = reaction.phase == Reaction::Phase::Physisorbed    ? 0
                         : reaction.phase == Reaction::Phase::Chemisorbed ? 1 + reaction.site
                                                                          : 1 + 2 * sites + reaction.site;
    const std::span<const double> states =
        bulk ? std::span<const double>(column.concentration)
             : std::span<const double>(column.state).subspan(local.fieldOffsets[field], siteBlock);
    for (size_t node = bulk ? 1 : 0; node < nodes; ++node)
    {
      double sectionWeight = reaction.adsorbents.empty() ? 1.0 : 0.0;
      for (size_t ads : reaction.adsorbents)
      {
        sectionWeight += column.fractionOfAdsorbent[node * column.numberOfAdsorbents + ads];
      }
      if (sectionWeight <= 0.0) continue;
      std::copy_n(states.begin() + static_cast<std::ptrdiff_t>(node * n), n, activity.begin());
      reaction.rateDerivatives(activity, column.solidTemperature[node], column.reactionCoverage, slopes);
      // Reactants are consumed (sign -1), products formed (+1); a missing stoichiometric coefficient is 1.
      for (const auto& [species, stoichiometries, sign] :
           {std::tuple{&reaction.reactants, &reaction.reactantStoichiometry, -1.0},
            std::tuple{&reaction.products, &reaction.productStoichiometry, 1.0}})
      {
        for (size_t i = 0; i < species->size(); ++i)
        {
          const size_t comp = (*species)[i];
          const double weight = sign * sectionWeight * (i < stoichiometries->size() ? (*stoichiometries)[i] : 1.0);
          for (size_t other = 0; other < n; ++other)
          {
            (bulk ? jacobian(jacobian.concentrationIndex(node, comp), jacobian.concentrationIndex(node, other))
                  : local(node, local.index(field, comp), local.index(field, other))) += weight * slopes[other];
          }
        }
      }
    }
  }
}

void assembleThermalJacobian(const Column& column, BlockBandedMatrix& jacobian, std::span<double> gasRateByVelocity)
{
  // Node blocks (T_g, T_s, T_w); see computeEnergyDerivatives for the coefficients.
  constexpr size_t gasT = 0;
  constexpr size_t solidT = 1;
  constexpr size_t wallT = 2;
  jacobian.setZero();
  const size_t outlet = column.numberOfGridPoints;
  const auto& areas = column.geometries.front().contactAreas;
  const double inverseWallHeatDensity = 1.0 / (column.heatCapacityWall * column.wallDensity);
  const double wallGas = column.heatTransferGasWall * areas.wallInnerPerWallVolume * inverseWallHeatDensity;
  const double wallExternal = column.heatTransferWallExternal * areas.wallOuterPerWallVolume * inverseWallHeatDensity;
  const double wallDiffusivity = column.wallThermalConductivity * inverseWallHeatDensity;
  const bool danckwerts = column.inletCondition == Column::InletCondition::Danckwerts;
  const bool reverse = column.flowDirection == Column::FlowDirection::Reverse;

  // Gas that flows in at z = L, as in GasTemperatureBalance::rate: the face temperature beyond the last node changes
  // with T_N by outletSlope, and the conduction across that face (conductsAtOutlet) over outletDistance.
  const bool followsLastCell = !(column.productEndTemperature > 0.0);
  const double lastSpacing = gridSpacing(column.columnDistances, outlet);
  const double outletDistance =
      outlet > 1 ? 0.5 * (lastSpacing + gridSpacing(column.columnDistances, outlet - 1)) : lastSpacing;
  const double outletInflowVelocity =
      outlet > 0 ? std::max(0.0, -column.interstitialGasVelocity[outlet - 1] * column.totalVoidFraction[outlet - 1] /
                                     column.totalVoidFraction[outlet])
                 : 0.0;
  double outletSlope = 1.0;
  bool conductsAtOutlet = false;
  if (danckwerts && outletInflowVelocity > 0.0)
  {
    const double conductance = column.coeffDiffusion[outlet] / std::max(1e-30, outletDistance);
    outletSlope = followsLastCell ? 1.0 : conductance / (outletInflowVelocity + conductance);
    conductsAtOutlet = true;
  }
  else if (!danckwerts)
  {
    outletSlope = followsLastCell ? 1.0 : 0.0;
    conductsAtOutlet = reverse;
  }

  for (size_t node = 0; node <= outlet; ++node)
  {
    const double solidGas = column.solidFluidContactArea[node] * column.heatTransferGasSolid /
                            (column.heatCapacitySolid * std::max(1e-10, column.particleDensity[node]));
    jacobian(node, node, solidT, solidT) = -solidGas;
    jacobian(node, node, solidT, gasT) = solidGas;
    jacobian(node, node, wallT, wallT) = -wallGas - wallExternal;
    jacobian(node, node, wallT, gasT) = wallGas;
    if (node == 0) continue;  // the inlet gas temperature is prescribed, and the inlet wall node does not conduct

    const double inverseGasDensity = 1.0 / std::max(1e-10, column.gasDensity[node]);
    const double heatCapacityGas =
        column.gasHeatCapacity.empty() ? column.heatCapacityGas : column.gasHeatCapacity[node];
    const double gasSolid =
        column.fluidSolidContactArea[node] * column.heatTransferGasSolid * inverseGasDensity / heatCapacityGas;
    const double gasWall =
        column.fluidWallContactArea[node] * column.heatTransferGasWall / heatCapacityGas * inverseGasDensity;
    jacobian(node, node, gasT, gasT) = -gasSolid - gasWall;
    jacobian(node, node, gasT, solidT) = gasSolid;
    jacobian(node, node, gasT, wallT) = gasWall;

    // Convection -max(v_i, 0) (T_i - T_{i-1}) / h_i + min(w_{i-1}, 0) (T_i - T_{i+1}) / h_i, with
    // w_{i-1} = eps_{i-1} v_{i-1} / eps_i the velocity of node i at its lower face.
    const double hm = gridSpacing(column.columnDistances, node);
    const double convection = std::max(0.0, column.interstitialGasVelocity[node]) / std::max(1e-30, hm);
    jacobian(node, node, gasT, gasT) -= convection;
    jacobian(node, node - 1, gasT, gasT) += convection;
    if (column.interstitialGasVelocity[node - 1] < 0.0)
    {
      const double backward = column.interstitialGasVelocity[node - 1] * column.totalVoidFraction[node - 1] /
                              (column.totalVoidFraction[node] * std::max(1e-30, hm));
      jacobian(node, node, gasT, gasT) += backward;
      if (node < outlet)
      {
        jacobian(node, node + 1, gasT, gasT) -= backward;
      }
      else
      {
        jacobian(node, node, gasT, gasT) -= backward * outletSlope;
      }
    }

    // Conduction of the gas and of the wall: three-point second difference, zero gradient at the outlet.
    for (const auto& [temperature, diffusivity] :
         {std::pair{gasT, column.coeffDiffusion[node]}, std::pair{wallT, wallDiffusivity}})
    {
      if (node == outlet)
      {
        const double coefficient = diffusivity / std::max(1e-30, hm * hm);
        jacobian(node, node - 1, temperature, temperature) += coefficient;
        jacobian(node, node, temperature, temperature) -= coefficient;
        if (temperature == gasT && conductsAtOutlet)
        {
          jacobian(node, node, gasT, gasT) +=
              diffusivity * (outletSlope - 1.0) / std::max(1e-30, hm * outletDistance);
        }
        continue;
      }
      const double hp = gridSpacing(column.columnDistances, node + 1);
      const double denominator = std::max(1e-30, hm * hp * (hm + hp));
      jacobian(node, node - 1, temperature, temperature) += 2.0 * diffusivity * hp / denominator;
      jacobian(node, node, temperature, temperature) -= 2.0 * diffusivity * (hm + hp) / denominator;
      jacobian(node, node + 1, temperature, temperature) += 2.0 * diffusivity * hm / denominator;
    }

    // MomentumBalance divides the gas-temperature rate by 1 - kappa, kappa = R C / (rho c_p) (computeDerivatives).
    if (column.boundaryCondition == Column::BoundaryCondition::MomentumBalance)
    {
      const double factor = 1.0 / (1.0 - R * column.totalConcentration[node] * inverseGasDensity / heatCapacityGas);
      for (size_t other = node - 1; other <= std::min(node + 1, outlet); ++other)
      {
        for (size_t field : {gasT, solidT, wallT}) jacobian(node, other, gasT, field) *= factor;
      }
      if (!gasRateByVelocity.empty())
      {
        const double perLength = factor / std::max(1e-30, hm);
        const double beyond = column.gasTemperature[node < outlet ? node + 1 : node];
        gasRateByVelocity[2 * node] = column.interstitialGasVelocity[node - 1] < 0.0
                                          ? perLength * column.totalVoidFraction[node - 1] /
                                                column.totalVoidFraction[node] * (column.gasTemperature[node] - beyond)
                                          : 0.0;
        gasRateByVelocity[2 * node + 1] =
            column.interstitialGasVelocity[node] > 0.0
                ? -perLength * (column.gasTemperature[node] - column.gasTemperature[node - 1])
                : 0.0;
      }
    }
  }

  // In a reverse step node 1 takes its own temperature in place of T_0 (zero gradient at z = 0).
  if (reverse && outlet > 0)
  {
    jacobian(1, 1, gasT, gasT) += jacobian(1, 0, gasT, gasT);
    jacobian(1, 0, gasT, gasT) = 0.0;
  }
  // Danckwerts inlet: node 1 transports T_b = (v_1 T_in + g T_1) / (v_1 + g) in place of T_in.
  else if (danckwerts && outlet > 0)
  {
    const double firstSpacing = gridSpacing(column.columnDistances, 1);
    const double inletDistance =
        outlet > 1 ? 0.5 * (firstSpacing + gridSpacing(column.columnDistances, 2)) : firstSpacing;
    const double velocity = std::max(0.0, column.interstitialGasVelocity[1]);
    const double conductance = column.coeffDiffusion[1] / std::max(1e-30, inletDistance);
    if (velocity + conductance > 0.0)
    {
      const double inletCoefficient = jacobian(1, 0, gasT, gasT);
      jacobian(1, 0, gasT, gasT) = inletCoefficient * velocity / (velocity + conductance);
      jacobian(1, 1, gasT, gasT) += inletCoefficient * conductance / (velocity + conductance);
    }
  }
}
