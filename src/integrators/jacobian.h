#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "block_banded.h"
#include "column.h"

/**
 * \brief Banded Jacobian of the fluid concentrations and physisorbed loadings ("Analytical sorption Jacobian" in the
 *        supplementary information of the paper).
 *
 * The unknowns are node-major, (c_1, ..., c_N, q_1, ..., q_N) at every node, with node 0 the prescribed inlet
 * (with a Danckwerts inlet, the rows next to the inlet couple to the inlet-face value of computeMassDerivatives).
 * The transport rows are the exact derivatives of computeMassDerivatives at the velocity of the last precompute:
 * upwind convection, or WENO3 with its nonlinear weights and, in the gas phase, the mole fractions and the upwind
 * total molar flux; the equilibrium enters through computePhysisorptionEquilibriumSensitivities at a fixed total
 * pressure (for MPD the covariance of the particle numbers, MixturePrediction::predictMixtureSensitivities).
 * Chemisorption, reactions, pore transport, the velocity closures, and the energy balance are not included; the first
 * three are in the LocalJacobian of ROS34PW2 below.
 *
 * The matrix is kept in LAPACK general band storage with room for the fill-in of dgbtrf: with b sub- and
 * superdiagonals (2N with upwind convection, 5N with WENO3, whose stencil reaches two nodes upstream) and 3b + 1 rows,
 * entry (row, col) is band[2b + row - col + col (3b + 1)].
 */
struct SorptionJacobian
{
  explicit SorptionJacobian(const Column& column);

  size_t numberOfComponents;                   ///< N.
  size_t numberOfNodes;                        ///< numberOfGridPoints + 1.
  size_t size;                                 ///< Number of unknowns, 2 N numberOfNodes.
  size_t bandwidth;                            ///< Number of sub- and superdiagonals.
  size_t leadingDimension;                     ///< Rows of the band storage, 3 bandwidth + 1.
  std::vector<double> band;                    ///< Column-major band storage, see above.
  std::vector<double> equilibriumSensitivity;  ///< dq*_i/dc_l per node, column-major N x N blocks.
  std::vector<double> mixtureSensitivity;      ///< Scratch for one mixture, N x N.
  // MomentumBalance, set by assembleSorptionJacobian. The velocity of face i follows the gas of node i (side 0) and of
  // node i + 1 (side 1): its derivatives with respect to their concentrations, at (2 i + side) N + component, and to
  // their gas temperatures, at 2 i + side. temperatureCoupling holds what the velocities make of the latter in the
  // concentration rows: d(dc_ik/dt)/dT_g of the nodes i - 1, i, and i + 1, at (3 i + neighbour) N + k.
  std::vector<double> velocityByConcentration;
  std::vector<double> velocityByTemperature;
  std::vector<double> temperatureCoupling;
  /// The derivative of each stream-amount rate (ColumnStateViews::streamAmountDot) with respect to the velocity of the
  /// face of its end.
  std::vector<double> streamByVelocity;

  double& operator()(size_t row, size_t col) noexcept
  {
    return band[2 * bandwidth + row - col + col * leadingDimension];
  }
  double operator()(size_t row, size_t col) const noexcept
  {
    return band[2 * bandwidth + row - col + col * leadingDimension];
  }

  /**
   * \brief Entry (row, col), zero outside the band.
   */
  double entry(size_t row, size_t col) const noexcept
  {
    return (row > col ? row - col : col - row) <= bandwidth ? (*this)(row, col) : 0.0;
  }

  size_t concentrationIndex(size_t node, size_t component) const noexcept
  {
    return 2 * node * numberOfComponents + component;
  }
  size_t loadingIndex(size_t node, size_t component) const noexcept
  {
    return (2 * node + 1) * numberOfComponents + component;
  }

  /**
   * \brief Copies the field-major concentration and loading blocks of a column into a node-major vector.
   */
  void gather(std::span<const double> concentration, std::span<const double> loading,
              std::span<double> nodeMajor) const noexcept;

  /**
   * \brief Copies a node-major vector back into field-major concentration and loading blocks.
   */
  void scatter(std::span<const double> nodeMajor, std::span<double> concentration,
               std::span<double> loading) const noexcept;
};

/**
 * \brief Assembles the Jacobian at the given concentrations and gas and adsorbent temperatures (the gas pressure
 *        follows the former, the isotherms the latter); call after the right-hand side at that state (precompute, or
 *        the CVODE right-hand side), which leaves the velocity, total pressure, mole fractions, and the hypothetical
 *        pressures of the equilibrium sensitivities in the column.
 */
void assembleSorptionJacobian(Column& column, std::span<const double> concentration,
                              std::span<const double> gasTemperature, std::span<const double> solidTemperature,
                              SorptionJacobian& jacobian);

/**
 * \brief J~ of ROS34PW2 on the local states of the nodes, the states that a node shares with no other node: its
 *        physisorbed loadings, the chemisorbed loadings and the surface and pore concentrations of every site (only
 *        with chemisorption or reactions), and the loadings of the radial cells of the particle (HSDM).
 *
 * The local states of a node are component-major: state index(field, component) is entry node N + component of the
 * block of the column state that starts at fieldOffsets[field]. Only reactions couple the local states of different
 * components. Per node, column-major: the derivatives of the local rates with respect to the local states (m x m,
 * m = numberOfLocal) and to the concentrations of the node (m x N), and those of the concentration rates with respect
 * to the local states (N x m).
 */
struct LocalJacobian
{
  explicit LocalJacobian(const Column& column);

  size_t numberOfComponents;                     ///< N.
  size_t numberOfLocal;                          ///< m, the local states of a node.
  bool chemistry;                                ///< Chemisorption or reactions: every component block is local.
  std::vector<size_t> fieldOffsets;              ///< Start of each local field in the column state.
  std::vector<size_t> stateOffsets;              ///< Local state l of node i is column state stateOffsets[l] + i N.
  size_t shellField;                             ///< The first field of the radial cells.
  std::vector<double> local;                     ///< d(dL_row/dt)/dL_col per node.
  std::vector<double> byConcentration;           ///< d(dL_row/dt)/dc_k per node.
  std::vector<double> concentrationByLocal;      ///< d(dc_i/dt)/dL_col per node.
  std::vector<double> chemisorptionSensitivity;  ///< dq*_i/dc_l of all chemisorption sites per node, N x N blocks.

  size_t index(size_t field, size_t component) const noexcept { return component * fieldOffsets.size() + field; }
  double& operator()(size_t node, size_t row, size_t col) noexcept
  {
    return local[(node * numberOfLocal + col) * numberOfLocal + row];
  }
  double& fromConcentration(size_t node, size_t row, size_t component) noexcept
  {
    return byConcentration[(node * numberOfComponents + component) * numberOfLocal + row];
  }
  double& toConcentration(size_t node, size_t component, size_t col) noexcept
  {
    return concentrationByLocal[(node * numberOfLocal + col) * numberOfComponents + component];
  }
};

/**
 * \brief Assembles the local Jacobian from the sorption Jacobian assembled at the same state, after computeDerivatives
 *        there: the linear driving force of the latter, the radial diffusion of HSDM, and the analytical derivatives
 *        of computeChemisorption, computeChemisorptionTransportDerivatives, computeReactionDerivatives, and
 *        computeBulkSpeciesSink. What these add to the concentration rates by the concentrations of the same node is
 *        added to the sorption Jacobian. The temperatures are held fixed, and a limited reaction rate takes the
 *        derivatives of the unlimited one.
 */
void assembleLocalJacobian(Column& column, SorptionJacobian& jacobian, LocalJacobian& local);

/**
 * \brief Jacobian of the gas, solid, and wall temperatures of computeEnergyDerivatives with respect to themselves, as a
 *        block-tridiagonal matrix of 3 x 3 node blocks (T_g, T_s, T_w): the heat exchange between the three, the
 *        upwind convection and conduction of the gas temperature, and the conduction of the wall. The gas density,
 *        velocity, and conductivity are held fixed, and the coupling to the loadings (heat of adsorption, temperature
 *        dependence of the isotherms) is left out. Call after computeDerivatives, which sets the conduction
 *        coefficients of the column.
 *
 * gasRateByVelocity, when given (MomentumBalance), receives per node the derivative of its gas-temperature rate with
 * respect to the velocity of its lower face, at 2 node, and of its upper face, at 2 node + 1: the convection, with the
 * node temperatures for the values beyond the ends.
 */
void assembleThermalJacobian(const Column& column, BlockBandedMatrix& jacobian,
                             std::span<double> gasRateByVelocity = {});
