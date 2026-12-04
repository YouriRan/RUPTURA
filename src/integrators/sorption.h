#pragma once
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

#include "geometry.h"
#include "mixture_prediction.h"

/**
 * \brief Computes per-bed physisorption equilibrium and blends interface loadings.
 *
 * The isotherms take the adsorbent temperature: their van 't Hoff factor comes from desorption at the surface.
 */
void computePhysisorptionEquilibriumLoadings(
    std::vector<MixturePrediction>& physisorptionMixtures, size_t numberOfGridPoints, size_t numberOfComponents,
    size_t numberOfAdsorbents, std::span<const double> fractionOfAdsorbent, const std::vector<bool>& hasAdsorbentOfType,
    size_t maxIsothermTerms, std::pair<size_t, size_t>& iastPerformance, std::span<double> idealGasMolFractions,
    std::span<double> adsorbedMolFractions, std::span<double> numberOfMolecules, std::span<const double> totalPressure,
    std::span<double> equilibriumPhysisorption, std::span<double> cachedPressure,
    std::span<double> cachedGrandPotential, std::span<const double> moleFraction, std::span<double> solidTemperature,
    MixturePrediction::DrivingForceInput input, std::span<const double> concentration,
    std::span<const double> pH);

/**
 * \brief Replaces the physisorption equilibrium of every node that has a film by that at the surface of the particle.
 *
 * A film in front of the particle carries k_f (c_i - c_s,i) per surface area, and the particle takes up
 * alpha_i (q*_i(c_s) - q_i), with q_i its loading (linear driving force) or that of its outermost radial cell. The two
 * are equal, as the film holds nothing, which gives the surface concentrations c_s of the components with a film
 * (k_f > 0 and alpha > 0); the others have c_s = c. Call it after computePhysisorptionEquilibriumLoadings with the same
 * arguments: equilibriumPhysisorption then holds q*(c_s), which the uptake rates take, and the surface arrays the fluid
 * behind the film (for a gas with the pressure per concentration of the bulk), at which
 * computePhysisorptionEquilibriumSensitivities differentiates.
 *
 * Every solve starts from the bulk, so that the result depends on the state only. Components that do not compete
 * (their sensitivities are diagonal, as under SPI) are solved one by one with a Newton step kept inside a bracket,
 * which cannot fail for an isotherm that rises with the concentration; competing components take a damped Newton
 * step on all of them. Throws when a node does not converge.
 */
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
    std::span<double> surfaceMoleFraction, std::span<double> surfacePressure);

/**
 * \brief Computes the derivatives dq*_i/dc_l of the bed-weighted physisorption equilibrium at every node.
 *
 * Uses the hypothetical pressures of the last computePhysisorptionEquilibriumLoadings call (see
 * MixturePrediction::predictMixtureSensitivities). Gas: p_j = y_j P with y_j = c_j / C, C = sum_k c_k, at a frozen
 * total pressure P, so dp_j/dc_l = (P / C)(delta_jl - y_j); liquid: p_j = c_j. Output, column-major per node:
 * equilibriumPhysisorptionSensitivity[(grid * N + l) * N + i] = dq*_i/dc_l, with N the number of components. With
 * pressureOfTheGas (MomentumBalance) the total pressure is that of the gas, P = R T C, so that dp_j/dc_l =
 * (P / C) delta_jl.
 */
void computePhysisorptionEquilibriumSensitivities(
    std::vector<MixturePrediction>& physisorptionMixtures, size_t numberOfGridPoints, size_t numberOfComponents,
    size_t numberOfAdsorbents, std::span<const double> fractionOfAdsorbent, const std::vector<bool>& hasAdsorbentOfType,
    size_t maxIsothermTerms, std::span<double> idealGasMolFractions, std::span<double> mixtureSensitivity,
    std::span<const double> totalPressure, std::span<const double> cachedPressure, std::span<const double> moleFraction,
    std::span<const double> solidTemperature, MixturePrediction::DrivingForceInput input,
    std::span<const double> concentration, std::span<const double> pH,
    std::span<double> equilibriumPhysisorptionSensitivity, bool pressureOfTheGas = false);

/**
 * \brief Computes per-bed chemisorption equilibrium and blends interface loadings.
 */
void computeChemisorptionEquilibriumLoadings(
    std::vector<MixturePrediction>& chemisorptionMixtures, size_t numberOfGridPoints, size_t numberOfComponents,
    size_t numberOfAdsorbents, std::span<const double> fractionOfAdsorbent, const std::vector<bool>& hasAdsorbentOfType,
    size_t maxChemisorptionSites, std::pair<size_t, size_t>& iastPerformance, std::span<double> idealGasMolFractions,
    std::span<double> adsorbedMolFractions, std::span<double> numberOfMolecules, std::span<const double> totalPressure,
    std::span<double> equilibriumChemisorption, std::span<double> cachedPressure,
    std::span<double> cachedGrandPotential, std::span<const double> moleFraction, std::span<double> solidTemperature,
    MixturePrediction::DrivingForceInput input, std::span<const double> concentration,
    std::span<const double> pH);

/**
 * \brief Computes linear-driving-force physisorption derivatives.
 */
void computePhysisorption(size_t numberOfGridPoints, size_t numberOfComponents,
                          std::span<const double> massTransferCoefficient,
                          std::span<const double> equilibriumPhysisorption, std::span<const double> physisorption,
                          std::span<double> physisorptionDot);

/**
 * \brief Largest chemisorption site count of each component over the adsorbents. The sorption and transport kernels
 *        take it as sitesOfComponent, and compute it per call when that is empty.
 */
std::vector<size_t> chemisorptionSitesPerComponent(const std::vector<MixturePrediction>& mixtures,
                                                   size_t numberOfComponents);

/**
 * \brief Computes bed-weighted chemisorption kinetic derivatives.
 */
void computeChemisorption(const std::vector<MixturePrediction>& physisorptionMixtures, size_t numberOfGridPoints,
                          size_t numberOfComponents, size_t numberOfAdsorbents, size_t maxChemisorptionSites,
                          double externalTemperature, std::span<const double> fractionOfAdsorbent,
                          std::span<const double> particleDensities,
                          std::span<const double> equilibriumChemisorption, std::span<const double> concentration,
                          std::span<const double> chemisorption, std::span<double> chemisorptionDot,
                          std::span<const double> poreConcentration, std::span<const double> solidTemperature,
                          std::span<const size_t> sitesOfComponent = {});
