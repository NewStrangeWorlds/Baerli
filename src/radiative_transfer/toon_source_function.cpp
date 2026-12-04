/*
 * This file is part of Bärli, a radiative-convective atmosphere model.
 * Copyright (C) 2024-2026 Daniel Kitzmann
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See the LICENSE file in the repository root for the full license text.
 */

#include <string>
#include <cmath>
#include <vector>
#include <algorithm>
#include <omp.h>

#include "toon_source_function.h"

#include "../atmosphere/atmosphere.h"
#include "../additional/aux_functions.h"
#include "../additional/physical_const.h"
#include "../additional/quadrature.h"
#include "../additional/exceptions.h"
#include "../spectral_grid/spectral_grid.h"


namespace baerli{


namespace {

// numerical safeguards, identical to the ones used in BeAR
constexpr double omega_max = 1.0 - 1e-6;    // conservative scattering makes the two-stream solution degenerate
constexpr double tau_min_two_stream = 1e-6; // floor of the layer optical depth in the two-stream system


// Gauss-Legendre nodes and weights on the interval [0,1]
void gaussLegendre01(
  const size_t n,
  std::vector<double>& nodes,
  std::vector<double>& weights)
{
  nodes.assign(n, 0.0);
  weights.assign(n, 0.0);

  for (size_t i = 0; i < n; ++i)
  {
    // initial guess for the i-th root of P_n on [-1,1]
    double x = std::cos(constants::pi * (i + 0.75) / (n + 0.5));
    double dp = 1.0;

    for (int iter = 0; iter < 100; ++iter)
    {
      double p0 = 1.0;
      double p1 = x;

      for (size_t k = 2; k <= n; ++k)
      {
        const double p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
        p0 = p1;
        p1 = p2;
      }

      dp = n * (x * p1 - p0) / (x * x - 1.0);
      const double dx = p1 / dp;
      x -= dx;

      if (std::abs(dx) < 1e-15) break;
    }

    // map from [-1,1] to [0,1]; the roots come out in decreasing order
    nodes[n - 1 - i] = 0.5 * (x + 1.0);
    weights[n - 1 - i] = 1.0 / ((1.0 - x * x) * dp * dp);
  }
}


// temperature derivative of the Planck function
double planckFunctionDerivative(const double temperature, const double wavenumber)
{
  const double x = constants::planck_h * wavenumber * constants::light_c
    / constants::boltzmann_k / temperature;

  if (x > 700.0) return 0.0;

  return aux::planckFunctionWavenumber(temperature, wavenumber) * x / (-std::expm1(-x)) / temperature;
}

}



void ToonSourceFunction::TwoStreamSystem::resize(const size_t nb_layers)
{
  e1.assign(nb_layers, 0.0);
  e2.assign(nb_layers, 0.0);
  e3.assign(nb_layers, 0.0);
  e4.assign(nb_layers, 0.0);

  sub.assign(2*nb_layers, 0.0);
  c_prime.assign(2*nb_layers, 0.0);
  inv_denom.assign(2*nb_layers, 0.0);
  rhs.assign(2*nb_layers, 0.0);
}



// Forward elimination of the tridiagonal system of Toon et al. (1989), Eqs. 39-44.
// The unknowns are ordered as Y1, Y2 of the top layer, Y1, Y2 of the second layer, ...
// The lower boundary condition is F+ = A F- + (source); the source is part of the
// right-hand side.
void ToonSourceFunction::TwoStreamSystem::factorise(const double surface_albedo)
{
  const size_t nb_layers = e1.size();
  const size_t nb_rows = 2 * nb_layers;

  auto eliminate = [&](const size_t r, const double a, const double b, const double d)
  {
    const double denom = (r == 0) ? b : b - a * c_prime[r-1];

    sub[r] = a;
    inv_denom[r] = 1.0 / denom;
    c_prime[r] = d * inv_denom[r];
  };

  // top boundary: no diffuse downward flux at the top of the atmosphere
  eliminate(0, 0.0, e1[0], -e2[0]);

  // interfaces between the layers n-1 and n
  for (size_t n = 1; n < nb_layers; ++n)
  {
    const size_t c = n - 1;

    eliminate(2*n - 1,
      e2[n] * e1[c] - e4[n] * e3[c],
      e2[n] * e2[c] - e4[n] * e4[c],
      e4[n] * e1[n] - e2[n] * e3[n]);

    eliminate(2*n,
      e3[c] * e2[c] - e1[c] * e4[c],
      e1[c] * e1[n] - e3[c] * e3[n],
      e3[c] * e4[n] - e1[c] * e2[n]);
  }

  // bottom boundary
  const size_t b = nb_layers - 1;
  eliminate(nb_rows - 1, e1[b] - surface_albedo * e3[b], e2[b] - surface_albedo * e4[b], 0.0);
}



void ToonSourceFunction::TwoStreamSystem::solve(
  std::vector<double>& y_sum,
  std::vector<double>& y_diff)
{
  const size_t nb_layers = e1.size();
  const size_t nb_rows = 2 * nb_layers;

  rhs[0] *= inv_denom[0];

  for (size_t r = 1; r < nb_rows; ++r)
    rhs[r] = (rhs[r] - sub[r] * rhs[r-1]) * inv_denom[r];

  for (size_t r = nb_rows - 1; r-- > 0; )
    rhs[r] -= c_prime[r] * rhs[r+1];

  for (size_t n = 0; n < nb_layers; ++n)
  {
    y_sum[n] = rhs[2*n] + rhs[2*n+1];
    y_diff[n] = rhs[2*n] - rhs[2*n+1];
  }
}



ToonSourceFunction::ToonSourceFunction(
  SpectralGrid* spectral_grid_ptr,
  const size_t nb_angles_,
  const size_t nb_grid_points_)
   : RadiativeTransfer(spectral_grid_ptr)
   , nb_angles(nb_angles_)
   , nb_grid_points(nb_grid_points_)
   , nb_layers(nb_grid_points_ - 1)
{
  if (nb_angles < 1)
    throw InvalidInput(
      "ToonSourceFunction",
      "Number of angles must be >= 1, got " + std::to_string(nb_angles) + ".");

  gaussLegendre01(nb_angles, gauss_nodes, gauss_weights);

  nb_threads = omp_get_max_threads();

  Workspace ws;

  ws.tau.assign(nb_layers, 0.0);
  ws.omega.assign(nb_layers, 0.0);
  ws.g.assign(nb_layers, 0.0);

  ws.thermal.resize(nb_layers);
  ws.stellar.resize(nb_layers);

  ws.inv_tau.assign(nb_layers, 0.0);
  ws.q_coeff.assign(nb_layers, 0.0);
  ws.shift_coeff.assign(nb_layers, 0.0);

  for (auto* v : {&ws.trans, &ws.lin_up, &ws.lin_down, &ws.scat_1, &ws.scat_2})
    v->assign(nb_layers * nb_angles, 0.0);

  ws.y_sum.assign(nb_layers, 0.0);
  ws.y_diff.assign(nb_layers, 0.0);
  ws.intensity.assign(nb_angles, 0.0);

  for (auto* v : {&ws.c_plus_top, &ws.c_minus_top, &ws.c_plus_bot, &ws.c_minus_bot})
    v->assign(nb_layers, 0.0);

  for (auto* v : {&ws.planck, &ws.planck_unit, &ws.flux_up, &ws.flux_down, &ws.mean_intensity,
                  &ws.flux_up_jac, &ws.flux_down_jac, &ws.mean_intensity_jac,
                  &ws.stellar_up, &ws.stellar_down, &ws.stellar_direct, &ws.heating})
    v->assign(nb_grid_points, 0.0);

  workspaces.assign(nb_threads, ws);
}



void ToonSourceFunction::calculate(
  const Atmosphere& atmosphere,
  const OpacityCalculation& opacity,
  RadiativeTransferOutput& output,
  const RadiativeBoundaryConditions& bc)
{
  const double surface_temperature = (bc.surface_temperature > 0)
    ? bc.surface_temperature : atmosphere.temperature[0];

  const double max_temperature = std::max(
    surface_temperature,
    *std::max_element(atmosphere.temperature.begin(), atmosphere.temperature.end()));

  quad_weights = aux::trapezoidalWeights(spectral_grid->wavenumber_list);

  // The net-heating VALUE is accumulated on every solve; the n*n Jacobians only when requested.
  for (auto& ws : workspaces)
  {
    ws.heating.assign(nb_grid_points, 0.0);

    if (output.compute_jacobian)
    {
      const std::vector<std::vector<double>> zero(nb_grid_points, std::vector<double>(nb_grid_points, 0.0));

      ws.jac_net_heating = zero;
      ws.jac_net_flux = zero;
      ws.jac_meanint_kappa = zero;
    }
  }

  #pragma omp parallel for
  for (size_t i=0; i<output.spectrum.size(); ++i)
    calculate(
      atmosphere,
      opacity,
      bc,
      surface_temperature,
      max_temperature,
      i,
      workspaces[omp_get_thread_num()],
      output);

  output.integrateQuantities();

  // deterministic reduction of the per-thread accumulators (summed in ascending
  // thread order for run-to-run reproducibility)
  for (size_t i=0; i<nb_grid_points; ++i) output.net_heating[i] = 0.0;

  for (const auto& ws : workspaces)
    for (size_t i=0; i<nb_grid_points; ++i)
      output.net_heating[i] += ws.heating[i];

  if (output.compute_jacobian)
  {
    for (size_t i=0; i<nb_grid_points; ++i)
      for (size_t j=0; j<nb_grid_points; ++j)
      {
        output.net_heating_jacobian[i][j] = 0.0;
        output.net_flux_jacobian[i][j] = 0.0;
        output.meanint_kappa_jacobian[i][j] = 0.0;
      }

    for (const auto& ws : workspaces)
      for (size_t i=0; i<nb_grid_points; ++i)
        for (size_t j=0; j<nb_grid_points; ++j)
        {
          output.net_heating_jacobian[i][j]   += ws.jac_net_heating[i][j];
          output.net_flux_jacobian[i][j]      += ws.jac_net_flux[i][j];
          output.meanint_kappa_jacobian[i][j] += ws.jac_meanint_kappa[i][j];
        }
  }
}



// Layer optical depth, single-scattering albedo and asymmetry parameter of the gas-cloud
// mixture, stored from the top to the bottom of the atmosphere
void ToonSourceFunction::calcTotalTransportCoeff(
  const OpacityCalculation& opacity,
  const std::vector<double>& altitude,
  const size_t nu_index,
  Workspace& ws) const
{
  for (size_t j=0; j<nb_layers; ++j)
  {
    const double dz = altitude[j+1] - altitude[j];

    const double gas_tau_abs = dz
      * (opacity.absorption_coeff[nu_index][j+1] + opacity.absorption_coeff[nu_index][j])/2.;
    const double gas_tau_scat = dz
      * (opacity.scattering_coeff[nu_index][j+1] + opacity.scattering_coeff[nu_index][j])/2.;

    const double cloud_tau_abs = opacity.cloud_optical_depths[nu_index][j]
      * (1.0 - opacity.cloud_single_scattering[nu_index][j]);
    const double cloud_tau_scat = opacity.cloud_optical_depths[nu_index][j]
      * opacity.cloud_single_scattering[nu_index][j];

    const double total_tau_scat = gas_tau_scat + cloud_tau_scat;
    const double total_tau = gas_tau_abs + cloud_tau_abs + total_tau_scat;

    const size_t n = nb_layers - j - 1;

    ws.tau[n] = total_tau;
    ws.omega[n] = (total_tau > 0) ? std::min(total_tau_scat / total_tau, omega_max) : 0.0;
    ws.g[n] = (total_tau_scat > 0)
      ? cloud_tau_scat / total_tau_scat * opacity.cloud_asym_param[nu_index][j] : 0.0;
  }
}



// Planck-independent part of the thermal problem: the factorised hemispheric-mean two-stream
// system and the weights of the formal solution for each layer and angle
void ToonSourceFunction::setupThermal(
  const double surface_albedo,
  const bool has_surface,
  Workspace& ws) const
{
  ws.any_scattering = false;

  for (size_t n = 0; n < nb_layers; ++n)
  {
    const double tau = ws.tau[n];
    const double tau_ts = std::max(tau, tau_min_two_stream);
    const double omega = ws.omega[n];
    const double g = ws.g[n];

    // hemispheric mean closure, Table 1 of Toon et al. (1989), mu1 = 1/2
    const double gamma1 = 2.0 - omega * (1.0 + g);
    const double gamma2 = omega * (1.0 - g);
    const double gamma_sum = gamma1 + gamma2;
    const double lambda = std::sqrt((gamma1 - gamma2) * gamma_sum);
    const double gam = gamma2 / (gamma1 + lambda);
    const double e_lambda = std::exp(-lambda * tau_ts);

    ws.thermal.e1[n] = 1.0 + gam * e_lambda;
    ws.thermal.e2[n] = 1.0 - gam * e_lambda;
    ws.thermal.e3[n] = gam + e_lambda;
    ws.thermal.e4[n] = gam - e_lambda;

    const bool scattering = tau >= tau_min_two_stream && omega > 0.0;

    if (scattering) ws.any_scattering = true;

    ws.inv_tau[n] = (tau > 0.0) ? 1.0 / tau : 0.0;
    ws.q_coeff[n] = constants::pi / (tau_ts * gamma_sum);
    ws.shift_coeff[n] = scattering ? omega * g / (tau_ts * gamma_sum) : 0.0;

    // scattering source coefficients, Table 3 of Toon et al. (1989), divided by 2 pi
    const double coeff_g = (2.0 - lambda) / (2.0 * constants::pi);
    const double coeff_h = gam * (lambda + 2.0) / (2.0 * constants::pi);

    for (size_t k = 0; k < nb_angles; ++k)
    {
      const size_t idx = n * nb_angles + k;

      if (tau <= 0.0)
      {
        ws.trans[idx] = 1.0;
        ws.lin_up[idx] = 0.0;
        ws.lin_down[idx] = 0.0;
        ws.scat_1[idx] = 0.0;
        ws.scat_2[idx] = 0.0;
        continue;
      }

      const double mu = gauss_nodes[k];
      const double x = tau / mu;
      const double e_mu = std::exp(-x);

      ws.trans[idx] = e_mu;

      // integrals of the linear part of the Planck function, divided by tau;
      // series for thin layers
      if (x > 1e-3)
      {
        ws.lin_up[idx] = (-mu * std::expm1(-x) - tau * e_mu) / tau;
        ws.lin_down[idx] = mu * (std::expm1(-x) + x) / tau;
      }
      else
      {
        ws.lin_up[idx] = x / 2.0 * (1.0 - 2.0 * x / 3.0);
        ws.lin_down[idx] = x / 2.0 * (1.0 - x / 3.0);
      }

      if (scattering)
      {
        // (exp(-tau/mu) - exp(-lambda tau)) / (lambda mu - 1), removable singularity at lambda mu = 1
        const double xi = lambda * mu - 1.0;
        double t1 = 0.0;

        if (std::abs(xi) < 1e-12)
          t1 = e_mu * x;
        else if (std::abs(x * xi) < 1.0)
          t1 = -e_mu * std::expm1(-x * xi) / xi;
        else
          t1 = (e_mu - e_lambda) / xi;

        const double t2 = (1.0 - e_lambda * e_mu) / (lambda * mu + 1.0);

        ws.scat_1[idx] = coeff_g * t1;
        ws.scat_2[idx] = coeff_h * t2;
      }
      else
      {
        ws.scat_1[idx] = 0.0;
        ws.scat_2[idx] = 0.0;
      }
    }
  }

  if (ws.any_scattering)
    ws.thermal.factorise(has_surface ? surface_albedo : 0.0);
}



// Thermal fluxes and mean intensity at all levels for a given Planck function at the levels
// (top to bottom) and the surface. The result is linear in the Planck function.
//
// Lower boundary: a Lambertian surface with emissivity 1 - A, or, without a surface, the
// continuation of the bottom layer to infinite depth (diffusion-type boundary).
void ToonSourceFunction::solveThermal(
  const std::vector<double>& planck,
  const double planck_surface,
  const double surface_albedo,
  const bool has_surface,
  Workspace& ws,
  std::vector<double>& flux_up,
  std::vector<double>& flux_down,
  std::vector<double>& mean_intensity) const
{
  // two-stream solution, Toon et al. (1989), Eqs. 39-44
  if (ws.any_scattering)
  {
    auto& ts = ws.thermal;

    // particular solution, Eq. 27 with 2 pi mu1 = pi: C+- = pi B(tau) +- q
    double q_prev = ws.q_coeff[0] * (planck[1] - planck[0]);

    ts.rhs[0] = -(constants::pi * planck[0] - q_prev);

    for (size_t n = 1; n < nb_layers; ++n)
    {
      const double q = ws.q_coeff[n] * (planck[n+1] - planck[n]);
      const double delta_plus = q - q_prev;   // delta_minus = -delta_plus

      ts.rhs[2*n - 1] = (ts.e2[n] + ts.e4[n]) * delta_plus;
      ts.rhs[2*n] = (ts.e3[n-1] + ts.e1[n-1]) * delta_plus;

      q_prev = q;
    }

    if (has_surface)
    {
      const double pi_b = constants::pi * planck[nb_layers];

      ts.rhs[2*nb_layers - 1] = surface_albedo * (pi_b - q_prev)
        + (1.0 - surface_albedo) * constants::pi * planck_surface - (pi_b + q_prev);
    }
    else
      ts.rhs[2*nb_layers - 1] = 0.0;   // F+ = C+: no boundary layer at the bottom

    ts.solve(ws.y_sum, ws.y_diff);
  }

  const bool scattering = ws.any_scattering;
  auto& intensity = ws.intensity;

  std::fill(mean_intensity.begin(), mean_intensity.end(), 0.0);
  std::fill(flux_up.begin(), flux_up.end(), 0.0);
  std::fill(flux_down.begin(), flux_down.end(), 0.0);


  // downward formal solution, no incident thermal radiation at the top
  std::fill(intensity.begin(), intensity.end(), 0.0);

  for (size_t n = 0; n < nb_layers; ++n)
  {
    const double delta_planck = planck[n+1] - planck[n];
    const double source_const = planck[n] - ws.shift_coeff[n] * delta_planck;

    double flux = 0.0;
    double mean = 0.0;

    for (size_t k = 0; k < nb_angles; ++k)
    {
      const size_t idx = n * nb_angles + k;

      double i_down = intensity[k] * ws.trans[idx]
        + source_const * (1.0 - ws.trans[idx])
        + delta_planck * ws.lin_down[idx];

      if (scattering)
        i_down += ws.scat_2[idx] * ws.y_sum[n] + ws.scat_1[idx] * ws.y_diff[n];

      intensity[k] = i_down;

      flux += gauss_weights[k] * gauss_nodes[k] * i_down;
      mean += gauss_weights[k] * i_down;
    }

    flux_down[n+1] = 2.0 * constants::pi * flux;
    mean_intensity[n+1] = 0.5 * mean;
  }


  // lower boundary
  {
    const size_t b = nb_layers - 1;
    const double delta_planck = planck[nb_layers] - planck[b];

    for (size_t k = 0; k < nb_angles; ++k)
    {
      if (has_surface)
        intensity[k] = (1.0 - surface_albedo) * planck_surface
          + surface_albedo * flux_down[nb_layers] / constants::pi;
      else
        intensity[k] = planck[nb_layers] + ws.shift_coeff[b] * delta_planck
          + gauss_nodes[k] * delta_planck * ws.inv_tau[b];
    }
  }

  auto addUpward = [&](const size_t level)
  {
    double flux = 0.0;
    double mean = 0.0;

    for (size_t k = 0; k < nb_angles; ++k)
    {
      flux += gauss_weights[k] * gauss_nodes[k] * intensity[k];
      mean += gauss_weights[k] * intensity[k];
    }

    flux_up[level] = 2.0 * constants::pi * flux;
    mean_intensity[level] += 0.5 * mean;
  };

  addUpward(nb_layers);


  // upward formal solution
  for (size_t n = nb_layers; n-- > 0; )
  {
    const double delta_planck = planck[n+1] - planck[n];
    const double source_const = planck[n] + ws.shift_coeff[n] * delta_planck;

    for (size_t k = 0; k < nb_angles; ++k)
    {
      const size_t idx = n * nb_angles + k;

      double i_up = intensity[k] * ws.trans[idx]
        + source_const * (1.0 - ws.trans[idx])
        + delta_planck * ws.lin_up[idx];

      if (scattering)
        i_up += ws.scat_1[idx] * ws.y_sum[n] + ws.scat_2[idx] * ws.y_diff[n];

      intensity[k] = i_up;
    }

    addUpward(n);
  }
}



// Two-stream fluxes of the stellar radiation, Toon et al. (1989) with the quadrature closure
// and delta scaling of the optical properties. incident_flux is the stellar flux through a
// plane perpendicular to the beam.
void ToonSourceFunction::solveStellar(
  const double incident_flux,
  const double zenith_angle,
  const double surface_albedo,
  Workspace& ws) const
{
  const double mu0 = zenith_angle;
  const double sqrt3 = std::sqrt(3.0);

  auto& ts = ws.stellar;
  double tau_column = 0.0;

  for (size_t n = 0; n < nb_layers; ++n)
  {
    // delta scaling with the forward scattering fraction f = g^2
    const double f = ws.g[n] * ws.g[n];
    const double tau = ws.tau[n] * (1.0 - ws.omega[n] * f);
    const double g = ws.g[n] / (1.0 + ws.g[n]);
    double omega = std::min(ws.omega[n] * (1.0 - f) / (1.0 - ws.omega[n] * f), omega_max);

    const double tau_ts = std::max(tau, tau_min_two_stream);

    double gamma1 = 0, gamma2 = 0, lambda = 0;

    // quadrature closure, Table 1 of Toon et al. (1989), mu1 = 1/sqrt(3);
    // the particular solution is singular for lambda mu0 = 1
    for (int iter = 0; iter < 5; ++iter)
    {
      gamma1 = sqrt3 * (2.0 - omega * (1.0 + g)) / 2.0;
      gamma2 = sqrt3 * omega * (1.0 - g) / 2.0;
      lambda = std::sqrt((gamma1 - gamma2) * (gamma1 + gamma2));

      if (omega == 0.0 || std::abs(lambda * mu0 - 1.0) > 1e-4) break;

      omega *= 1.0 - 1e-3;
    }

    const double gamma3 = (1.0 - sqrt3 * g * mu0) / 2.0;
    const double gamma4 = 1.0 - gamma3;

    const double gam = gamma2 / (gamma1 + lambda);
    const double e_lambda = std::exp(-lambda * tau_ts);

    ts.e1[n] = 1.0 + gam * e_lambda;
    ts.e2[n] = 1.0 - gam * e_lambda;
    ts.e3[n] = gam + e_lambda;
    ts.e4[n] = gam - e_lambda;

    // particular solution, Eqs. 23 and 24
    double c_plus = 0.0;
    double c_minus = 0.0;

    if (omega > 0.0)
    {
      const double prefactor = omega * incident_flux / (lambda * lambda - 1.0 / (mu0 * mu0));

      c_plus = prefactor * ((gamma1 - 1.0 / mu0) * gamma3 + gamma4 * gamma2);
      c_minus = prefactor * ((gamma1 + 1.0 / mu0) * gamma4 + gamma2 * gamma3);
    }

    const double attenuation_top = std::exp(-tau_column / mu0);
    tau_column += tau;
    const double attenuation_bot = std::exp(-tau_column / mu0);

    ws.c_plus_top[n] = c_plus * attenuation_top;
    ws.c_minus_top[n] = c_minus * attenuation_top;
    ws.c_plus_bot[n] = c_plus * attenuation_bot;
    ws.c_minus_bot[n] = c_minus * attenuation_bot;

    ws.stellar_direct[n] = mu0 * incident_flux * attenuation_top;
    ws.stellar_direct[n+1] = mu0 * incident_flux * attenuation_bot;
  }

  ts.factorise(surface_albedo);

  ts.rhs[0] = -ws.c_minus_top[0];

  for (size_t n = 1; n < nb_layers; ++n)
  {
    const double delta_plus = ws.c_plus_top[n] - ws.c_plus_bot[n-1];
    const double delta_minus = ws.c_minus_top[n] - ws.c_minus_bot[n-1];

    ts.rhs[2*n - 1] = ts.e2[n] * delta_plus - ts.e4[n] * delta_minus;
    ts.rhs[2*n] = ts.e3[n-1] * delta_plus - ts.e1[n-1] * delta_minus;
  }

  const size_t b = nb_layers - 1;

  ts.rhs[2*nb_layers - 1] = surface_albedo * (ws.c_minus_bot[b] + ws.stellar_direct[nb_layers])
    - ws.c_plus_bot[b];

  ts.solve(ws.y_sum, ws.y_diff);

  for (size_t n = 0; n < nb_layers; ++n)
  {
    const double y1 = 0.5 * (ws.y_sum[n] + ws.y_diff[n]);
    const double y2 = 0.5 * (ws.y_sum[n] - ws.y_diff[n]);

    ws.stellar_up[n] = ts.e3[n] * y1 - ts.e4[n] * y2 + ws.c_plus_top[n];
    ws.stellar_down[n] = ts.e1[n] * y1 - ts.e2[n] * y2 + ws.c_minus_top[n];

    if (n == b)
    {
      ws.stellar_up[n+1] = ts.e1[n] * y1 + ts.e2[n] * y2 + ws.c_plus_bot[n];
      ws.stellar_down[n+1] = ts.e3[n] * y1 + ts.e4[n] * y2 + ws.c_minus_bot[n];
    }
  }
}



// Radiation field of a single spectral point
void ToonSourceFunction::calculate(
  const Atmosphere& atmosphere,
  const OpacityCalculation& opacity,
  const RadiativeBoundaryConditions& bc,
  const double surface_temperature,
  const double max_temperature,
  const size_t nu_index,
  Workspace& ws,
  RadiativeTransferOutput& output) const
{
  const double wavenumber = spectral_grid->wavenumber_list[nu_index];
  const double surface_albedo = bc.surface_albedo.empty() ? 0.0 : bc.surface_albedo[nu_index];
  const double incident_flux = bc.incident_flux.empty() ? 0.0 : bc.incident_flux[nu_index];

  calcTotalTransportCoeff(opacity, atmosphere.altitude, nu_index, ws);

  // level index of the solver (0 = top) for the Bärli grid point i (0 = bottom)
  auto level = [&](const size_t i) {return nb_grid_points - i - 1;};


  const bool thermal_on =
    aux::planckFunctionWavenumber(max_temperature, wavenumber) > 1.e-35;

  if (thermal_on)
  {
    for (size_t i=0; i<nb_grid_points; ++i)
      ws.planck[level(i)] = aux::planckFunctionWavenumber(atmosphere.temperature[i], wavenumber);

    setupThermal(surface_albedo, bc.has_surface, ws);

    solveThermal(
      ws.planck,
      aux::planckFunctionWavenumber(surface_temperature, wavenumber),
      surface_albedo,
      bc.has_surface,
      ws,
      ws.flux_up,
      ws.flux_down,
      ws.mean_intensity);
  }
  else
  {
    std::fill(ws.flux_up.begin(), ws.flux_up.end(), 0.0);
    std::fill(ws.flux_down.begin(), ws.flux_down.end(), 0.0);
    std::fill(ws.mean_intensity.begin(), ws.mean_intensity.end(), 0.0);
  }


  const bool stellar_on = incident_flux > 0.0;

  if (stellar_on)
    solveStellar(incident_flux, bc.zenith_angle, surface_albedo, ws);


  for (size_t i=0; i<nb_grid_points; ++i)
  {
    const size_t l = level(i);

    double flux_up = ws.flux_up[l];
    double flux_down = ws.flux_down[l];
    double mean_intensity = ws.mean_intensity[l];

    output.flux_net_thermal[i][nu_index] = flux_up - flux_down;

    if (stellar_on)
    {
      // two-stream intensities I+- = F+- / (2 pi mu1) with mu1 = 1/sqrt(3), plus the direct beam
      flux_up += ws.stellar_up[l];
      flux_down += ws.stellar_down[l] + ws.stellar_direct[l];
      mean_intensity += std::sqrt(3.0) * (ws.stellar_up[l] + ws.stellar_down[l]) / (4.0 * constants::pi)
        + ws.stellar_direct[l] / (4.0 * constants::pi * bc.zenith_angle);
    }

    output.flux_up[i][nu_index] = flux_up;
    output.flux_down[i][nu_index] = flux_down;
    output.flux[i][nu_index] = flux_up - flux_down;
    output.mean_intensity[i][nu_index] = mean_intensity;
  }


  // frequency-integrated net heating dF/dtau = 4 pi (1 - omega) (J - B) and the temperature
  // Jacobians. Same convention as the other solvers: each level uses the single-scattering
  // albedo of the layer above it (the top level the one of the top layer).
  if (thermal_on)
  {
    const double w_nu = quad_weights[nu_index];

    auto absorptionFraction = [&](const size_t l) {
      return 1.0 - ws.omega[(l > 0) ? l - 1 : 0];};

    for (size_t i=0; i<nb_grid_points; ++i)
    {
      const size_t l = level(i);

      ws.heating[i] += w_nu * 4.0 * constants::pi * absorptionFraction(l)
        * (output.mean_intensity[i][nu_index] - ws.planck[l]);
    }

    if (output.compute_jacobian)
    {
      std::fill(ws.planck_unit.begin(), ws.planck_unit.end(), 0.0);

      // one solve per temperature: the thermal problem is linear in the Planck function.
      // The surface temperature is tied to the one of the bottom grid point.
      for (size_t j=0; j<nb_grid_points; ++j)
      {
        const size_t c = level(j);
        const double planck_derivative = planckFunctionDerivative(atmosphere.temperature[j], wavenumber);
        const double planck_surface_derivative = (j == 0 && bc.has_surface)
          ? planckFunctionDerivative(surface_temperature, wavenumber) : 0.0;

        if (planck_derivative == 0.0 && planck_surface_derivative == 0.0) continue;

        ws.planck_unit[c] = planck_derivative;

        solveThermal(
          ws.planck_unit,
          planck_surface_derivative,
          surface_albedo,
          bc.has_surface,
          ws,
          ws.flux_up_jac,
          ws.flux_down_jac,
          ws.mean_intensity_jac);

        ws.planck_unit[c] = 0.0;

        for (size_t i=0; i<nb_grid_points; ++i)
        {
          const size_t l = level(i);
          const double planck_term = (i == j) ? planck_derivative : 0.0;

          ws.jac_net_heating[i][j] += w_nu * 4.0 * constants::pi * absorptionFraction(l)
            * (ws.mean_intensity_jac[l] - planck_term);
          ws.jac_net_flux[i][j] += w_nu * (ws.flux_up_jac[l] - ws.flux_down_jac[l]);
          ws.jac_meanint_kappa[i][j] += w_nu * opacity.absorption_coeff_total[nu_index][i]
            * ws.mean_intensity_jac[l];
        }
      }
    }
  }

  // convert from erg s-1 cm-2 cm to erg s-1 cm-2 micron-1
  output.spectrum[nu_index] = output.flux_up.back()[nu_index]
    /spectral_grid->wavelength_list[nu_index]/spectral_grid->wavelength_list[nu_index]*10000.0;
}


}
