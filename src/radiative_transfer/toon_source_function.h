/*
 * This file is part of Bärli, a radiative-convective atmosphere model.
 * Copyright (C) 2024-2026 Daniel Kitzmann
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See the LICENSE file in the repository root for the full license text.
 */

#ifndef _toon_source_function_h
#define _toon_source_function_h


#include <vector>
#include <cstddef>

#include "radiative_transfer.h"
#include "../atmosphere/atmosphere.h"
#include "../spectral_grid/spectral_grid.h"


namespace baerli {


// Two-stream radiative transfer following Toon et al. (1989, JGR 94, 16287), ported from BeAR.
//
// Thermal radiation: a hemispheric-mean two-stream solution provides the scattering source
// function; the intensities are then obtained from the formal solution along a set of
// Gauss-Legendre angles (two-stream source function technique, Sect. 4 of Toon et al.) and
// integrated to fluxes and the mean intensity. In contrast to BeAR, which only needs the
// emergent flux, the formal solution is done in both directions and evaluated at every level.
// Without scattering the result is the exact formal solution for a Planck function that is
// linear in the optical depth of each layer.
//
// Stellar radiation: the two-stream fluxes of Toon et al. with the quadrature closure and
// delta scaling are used directly (the source function technique is not suited for the
// direct beam).
//
// For frozen optical properties the thermal part is linear in the Planck function of the
// levels. The temperature Jacobians are therefore exact and obtained from one additional
// solve per level with the already factorised two-stream system.
class ToonSourceFunction : public RadiativeTransfer{
  public:
    ToonSourceFunction(
      SpectralGrid* spectral_grid_ptr,
      const size_t nb_angles,
      const size_t nb_grid_points);
    virtual ~ToonSourceFunction() {}

    virtual void calculate(
      const Atmosphere& atmosphere,
      const OpacityCalculation& opacity,
      RadiativeTransferOutput& output,
      const RadiativeBoundaryConditions& bc = RadiativeBoundaryConditions{}) override;

  private:
    // Factorised tridiagonal two-stream system (Toon et al., Eqs. 39-44) of one spectral point.
    // All arrays are ordered from the top of the atmosphere to the bottom.
    struct TwoStreamSystem {
      std::vector<double> e1, e2, e3, e4;       // [layer]
      std::vector<double> sub, c_prime, inv_denom; // [row], Thomas forward elimination
      std::vector<double> rhs;                  // [row], work array

      void resize(const size_t nb_layers);
      void factorise(const double surface_albedo);
      // solves for the right-hand side stored in rhs; returns Y1 + Y2 and Y1 - Y2 of each layer
      void solve(std::vector<double>& y_sum, std::vector<double>& y_diff);
    };

    // Per-thread work space. Layers and levels are ordered from the top to the bottom:
    // layer n lies between the levels n and n+1.
    struct Workspace {
      // optical properties
      std::vector<double> tau, omega, g;

      // thermal problem: Planck-independent coefficients
      TwoStreamSystem thermal;
      std::vector<double> inv_tau;        // 1/tau, 0 for empty layers
      std::vector<double> q_coeff;        // pi / (tau_ts (gamma1 + gamma2))
      std::vector<double> shift_coeff;    // omega g / (tau_ts (gamma1 + gamma2)), 0 without scattering
      std::vector<double> trans;          // [layer*nb_angles] exp(-tau/mu)
      std::vector<double> lin_up;         // [layer*nb_angles] weight of the Planck gradient, upward
      std::vector<double> lin_down;       // [layer*nb_angles] weight of the Planck gradient, downward
      std::vector<double> scat_1;         // [layer*nb_angles] weight of the two-stream exponentials
      std::vector<double> scat_2;         // [layer*nb_angles]
      bool any_scattering = false;

      // thermal problem: solution for one Planck vector
      std::vector<double> planck, planck_unit;
      std::vector<double> y_sum, y_diff;
      std::vector<double> intensity;      // [nb_angles]
      std::vector<double> flux_up, flux_down, mean_intensity;                 // [level]
      std::vector<double> flux_up_jac, flux_down_jac, mean_intensity_jac;     // [level]

      // stellar problem
      TwoStreamSystem stellar;
      std::vector<double> c_plus_top, c_minus_top, c_plus_bot, c_minus_bot;
      std::vector<double> stellar_up, stellar_down, stellar_direct;           // [level]

      // frequency-integrated net heating and temperature Jacobians, Bärli indexing
      std::vector<double> heating;                          // [i]
      std::vector< std::vector<double> > jac_net_heating;   // [i][j]
      std::vector< std::vector<double> > jac_net_flux;      // [i][j]
      std::vector< std::vector<double> > jac_meanint_kappa; // [i][j]
    };

    size_t nb_angles = 2;
    size_t nb_grid_points = 0;
    size_t nb_layers = 0;

    int nb_threads = 0;

    // Gauss-Legendre quadrature on [0,1] for the angular integration of the intensity
    std::vector<double> gauss_nodes;
    std::vector<double> gauss_weights;

    std::vector<double> quad_weights;
    std::vector<Workspace> workspaces;

    void calculate(
      const Atmosphere& atmosphere,
      const OpacityCalculation& opacity,
      const RadiativeBoundaryConditions& bc,
      const double surface_temperature,
      const double max_temperature,
      const size_t nu_index,
      Workspace& ws,
      RadiativeTransferOutput& output) const;
    void calcTotalTransportCoeff(
      const OpacityCalculation& opacity,
      const std::vector<double>& altitude,
      const size_t nu_index,
      Workspace& ws) const;
    void setupThermal(
      const double surface_albedo,
      const bool has_surface,
      Workspace& ws) const;
    void solveThermal(
      const std::vector<double>& planck,
      const double planck_surface,
      const double surface_albedo,
      const bool has_surface,
      Workspace& ws,
      std::vector<double>& flux_up,
      std::vector<double>& flux_down,
      std::vector<double>& mean_intensity) const;
    void solveStellar(
      const double incident_flux,
      const double zenith_angle,
      const double surface_albedo,
      Workspace& ws) const;
};


}
#endif
