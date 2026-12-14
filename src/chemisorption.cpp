
#include "chemisorption.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <string>

#include "utils.h"

namespace
{
constexpr double minimumAvramiTime = 1.0e-3;  // floor on the equivalent Avrami time s = k t (Chemisorption::rate)
}

double Chemisorption::rate(double equilibriumLoading, double loading, double concentration, double temperature) const
{
  if (type == Type::None) return 0.0;

  const double qeq = maximumLoading > 0.0 ? std::min(equilibriumLoading, maximumLoading) : equilibriumLoading;
  const double driving = qeq - loading;

  switch (type)
  {
    case Type::None:
      return 0.0;
    case Type::FirstOrder:
      if (driving < 0.0 && desorptionMassTransferCoefficient > 0.0)
      {
        const double coverage = std::max(0.0, loading) / coverageReferenceLoading;
        const double exponent = desorptionCoverageEnergy * coverage / (R * std::max(temperature, 1.0e-10));
        return desorptionMassTransferCoefficient * std::exp(std::min(exponent, 700.0)) * driving;
      }
      return rateCoefficient(temperature) * driving;
    case Type::PseudoNth:
      // Sign-preserving k |Δq|^n sign(Δq): desorbs for q > q*, and stays finite at Δq = 0 for n < 1. The release can
      // have its own coefficient and order.
      return (driving < 0.0 && releaseRateCoefficient.has_value() ? *releaseRateCoefficient : rateCoefficient)(
          temperature)*std::copysign(std::pow(std::abs(driving), driving < 0.0 ? releaseOrder.value_or(order) : order),
                                     driving);
    case Type::Avrami:
    {
      // Autonomous (Avrami-Erofeev) form of q/q* = 1 - exp(-(k t)^n), without a clock (B-PHY-12): the loading sets
      // the equivalent Avrami time s = k t, s^n = -ln(1 - q/q*) = ln(q*/(q* - q)), and dq/dt = n k s^(n-1) (q* - q).
      // At q = 0 the law has a zero (n > 1) or an infinite (n < 1) rate; the floor on s starts the uptake and moves
      // the curve in time by (1/n - 1) s_min / k. Release (q > q*) is linear driving force.
      const double k = rateCoefficient(temperature);
      if (driving <= 0.0) return k * driving;
      const double logarithm = qeq > 0.0 ? std::log(qeq / std::min(driving, qeq)) : 0.0;
      return order * k * std::pow(std::max(logarithm, std::pow(minimumAvramiTime, order)), (order - 1.0) / order) *
             driving;
    }
    case Type::General:
    {
      const double c = std::max(0.0, concentration);
      const double q = std::max(0.0, loading);
      const double freeCapacity = std::max(0.0, qeq - q);
      const double ka = adsorptionRateCoefficient(temperature);
      const double kd = desorptionRateCoefficient(temperature);
      const double adsorption =
          ka * std::pow(c, poreConcentrationOrder) * std::pow(freeCapacity, capacityOrder);
      const double desorption = kd * std::pow(q, desorptionOrder);
      return adsorption - desorption;
    }
    case Type::Elovich:
      return elovichAlpha(temperature) * std::max(0.0, concentration) *
             std::exp(-elovichBeta * std::max(0.0, loading));
  }

  return 0.0;
}

std::array<double, 3> Chemisorption::rateDerivatives(double equilibriumLoading, double loading, double concentration,
                                                     double temperature) const
{
  // A capped equilibrium loading no longer moves the rate.
  const bool capped = maximumLoading > 0.0 && equilibriumLoading > maximumLoading;
  const double qeq = capped ? maximumLoading : equilibriumLoading;
  const double driving = qeq - loading;
  double byDriving = 0.0;  // dr/d(q* - q) of the laws that depend on the driving force alone

  switch (type)
  {
    case Type::None:
      return {0.0, 0.0, 0.0};
    case Type::FirstOrder:
      if (driving < 0.0 && desorptionMassTransferCoefficient > 0.0)
      {
        const double slope = desorptionCoverageEnergy / (coverageReferenceLoading * R * std::max(temperature, 1.0e-10));
        const double exponent = slope * std::max(0.0, loading);
        const double k = desorptionMassTransferCoefficient * std::exp(std::min(exponent, 700.0));
        return {-k + (loading > 0.0 && exponent < 700.0 ? k * slope * driving : 0.0), 0.0, capped ? 0.0 : k};
      }
      byDriving = rateCoefficient(temperature);
      break;
    case Type::PseudoNth:
    {
      const bool release = driving < 0.0;
      const double n = release ? releaseOrder.value_or(order) : order;
      byDriving = (release && releaseRateCoefficient.has_value() ? *releaseRateCoefficient : rateCoefficient)(
                      temperature) *
                  n * std::pow(std::max(std::abs(driving), 1.0e-10), n - 1.0);
      break;
    }
    case Type::Avrami:
    {
      const double k = rateCoefficient(temperature);
      byDriving = k;
      if (driving <= 0.0) break;
      // r = n k (s^n)^((n-1)/n) (q* - q); above its floor s^n = ln(q* / (q* - q)) changes with both loadings.
      const double logarithm = qeq > 0.0 ? std::log(qeq / std::min(driving, qeq)) : 0.0;
      const double floor = std::pow(minimumAvramiTime, order);
      const double time = std::max(logarithm, floor);
      const double uptake = order * k * std::pow(time, (order - 1.0) / order);
      const double byTime = logarithm > floor ? (order - 1.0) * k * std::pow(time, -1.0 / order) : 0.0;
      return {byTime - uptake, 0.0, capped ? 0.0 : uptake + byTime * (driving / qeq - 1.0)};
    }
    case Type::General:
    {
      // The orders are whole numbers; an order of zero has no slope.
      const double c = std::max(0.0, concentration);
      const double q = std::max(0.0, loading);
      const double freeCapacity = std::max(0.0, qeq - q);
      const double ka = adsorptionRateCoefficient(temperature);
      const double byConcentration =
          concentration >= 0.0 && poreConcentrationOrder > 0
              ? ka * static_cast<double>(poreConcentrationOrder) * std::pow(c, poreConcentrationOrder - 1) *
                    std::pow(freeCapacity, capacityOrder)
              : 0.0;
      const double byCapacity = qeq - q >= 0.0 && capacityOrder > 0
                                    ? ka * std::pow(c, poreConcentrationOrder) * static_cast<double>(capacityOrder) *
                                          std::pow(freeCapacity, capacityOrder - 1)
                                    : 0.0;
      const double byLoading = desorptionOrder > 0 ? desorptionRateCoefficient(temperature) *
                                                         static_cast<double>(desorptionOrder) *
                                                         std::pow(q, desorptionOrder - 1)
                                                   : 0.0;
      return {loading >= 0.0 ? -byCapacity - byLoading : 0.0, byConcentration, capped ? 0.0 : byCapacity};
    }
    case Type::Elovich:
    {
      const double decay = elovichAlpha(temperature) * std::exp(-elovichBeta * std::max(0.0, loading));
      return {loading > 0.0 ? -elovichBeta * decay * std::max(0.0, concentration) : 0.0,
              concentration >= 0.0 ? decay : 0.0, 0.0};
    }
  }

  return {-byDriving, 0.0, capped ? 0.0 : byDriving};
}

std::string Chemisorption::repr() const
{
  std::string typeName = "None";
  switch (type)
  {
    case Type::None:
      typeName = "None";
      break;
    case Type::FirstOrder:
      typeName = "FirstOrder";
      break;
    case Type::PseudoNth:
      typeName = "PseudoNth";
      break;
    case Type::Avrami:
      typeName = "Avrami";
      break;
    case Type::General:
      typeName = "General";
      break;
    case Type::Elovich:
      typeName = "Elovich";
      break;
  }

  std::string text = std::format(
      "    chemisorption:\n"
      "        type:                  {}\n"
      "        rate coefficient:      {:8.4e} [1/s]  {}\n"
      "        order:                 {} [-]\n"
      "        maximum loading:       {:8.4e} [mol/kg]\n"
      "        heat of chemisorption: {:8.4e} [J/mol]\n",
      typeName, rateCoefficient.value, rateCoefficient.repr(), order, maximumLoading, heatOfChemisorption);
  if (type == Type::FirstOrder && desorptionMassTransferCoefficient > 0.0)
  {
    text += std::format(
        "        desorption k1:         {:8.4e} [1/s]\n"
        "        desorption coverage energy: {:8.4e} [J/mol]\n"
        "        coverage reference loading: {:8.4e} [mol/kg]\n",
        desorptionMassTransferCoefficient, desorptionCoverageEnergy, coverageReferenceLoading);
  }
  if (type == Type::General)
  {
    text += std::format(
        "        adsorption k:          {:8.4e}  {}\n"
        "        desorption k:          {:8.4e}  {}\n"
        "        pore conc. order:      {} [-]\n"
        "        capacity order:        {} [-]\n"
        "        desorption order:      {} [-]\n"
        "        film coefficient:      {:8.4e} [m/s]\n"
        "        pore diffusivity:      {:8.4e} [m^2/s]\n",
        adsorptionRateCoefficient.value, adsorptionRateCoefficient.repr(), desorptionRateCoefficient.value,
        desorptionRateCoefficient.repr(), poreConcentrationOrder, capacityOrder, desorptionOrder, filmMassTransferCoefficient, poreDiffusivity);
    text += std::format("        pore/surface transport: {}\n", usePoreSurfaceTransport ? "enabled" : "disabled");
  }
  else if (type == Type::Elovich)
  {
    text += std::format(
        "        alpha:                 {:8.4e}  {}\n"
        "        beta:                  {:8.4e} [kg/mol]\n"
        "        film coefficient:      {:8.4e} [m/s]\n"
        "        pore diffusivity:      {:8.4e} [m^2/s]\n"
        "        pore/surface transport: {}\n",
        elovichAlpha.value, elovichAlpha.repr(), elovichBeta, filmMassTransferCoefficient, poreDiffusivity,
        usePoreSurfaceTransport ? "enabled" : "disabled");
  }
  if (isotherm.has_value())
  {
    text += "        equilibrium model:\n";
    text += isotherm->repr();
  }
  return text;
}
