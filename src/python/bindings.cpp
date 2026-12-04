/*
 * This file is part of Bärli, a radiative-convective atmosphere model.
 * Copyright (C) 2024-2026 Daniel Kitzmann
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 * See the LICENSE file in the repository root for the full license text.
 */

// The compiled core of the `baerli` package. The pure-Python layer (baerli/__init__.py) wraps
// these classes to record the configuration for provenance and to add file-based helpers; the
// constructor and initialize() signatures here ARE the model configuration schema.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "../config/module_params.h"
#include "../spectral_grid/spectral_grid.h"
#include "../atmosphere/atmosphere.h"
#include "../chemistry/chem_species.h"
#include "../radiative_transfer/radiative_transfer.h"
#include "../object/generic_object.h"
#include "../object/brown_dwarf.h"
#include "../object/terrestrial_planet.h"
#include "../object/gas_planet.h"

namespace py = pybind11;
using namespace baerli;


// ---- module specs from Python objects -------------------------------------------------------
//
// A module spec can be written as
//   "mlt_dry"                                a bare type name
//   ("mlt_dry", {"alpha": 1.0})              a (type, parameters) tuple
//   {"type": "mlt_dry", "alpha": 1.0}        a dict with a "type" key (the config-file form)
// Parameter values are passed to C++ as strings and converted/validated by the module selector.

static std::string paramToString(const py::handle& value)
{
  if (py::isinstance<py::bool_>(value))
    return value.cast<bool>() ? "true" : "false";
  if (py::isinstance<py::str>(value))
    return value.cast<std::string>();
  if (py::isinstance<py::list>(value) || py::isinstance<py::tuple>(value))
  {
    std::string joined;
    for (const auto& item : value)
      joined += (joined.empty() ? "" : ",") + paramToString(item);
    return joined;
  }
  return py::str(value).cast<std::string>();   // int, float, numpy scalars, ...
}


static ModuleParams paramsFromDict(const py::dict& dict, const std::string& context)
{
  ModuleParams params;
  for (const auto& item : dict)
  {
    if (!py::isinstance<py::str>(item.first))
      throw py::type_error(context + ": parameter names must be strings");
    params[item.first.cast<std::string>()] = paramToString(item.second);
  }
  return params;
}


static ModuleSpec toModuleSpec(const py::handle& obj, const std::string& context)
{
  if (py::isinstance<py::str>(obj))
    return ModuleSpec(obj.cast<std::string>());

  if (py::isinstance<py::dict>(obj))
  {
    py::dict dict = py::reinterpret_borrow<py::dict>(obj);
    if (!dict.contains("type"))
      throw py::type_error(context + ": a module given as a dict needs a 'type' entry");
    ModuleSpec spec(paramToString(dict["type"]));
    py::dict rest;
    for (const auto& item : dict)
      if (!(py::isinstance<py::str>(item.first) && item.first.cast<std::string>() == "type"))
        rest[item.first] = item.second;
    spec.params = paramsFromDict(rest, context);
    return spec;
  }

  if (py::isinstance<py::tuple>(obj) || py::isinstance<py::list>(obj))
  {
    py::sequence seq = py::reinterpret_borrow<py::sequence>(obj);
    if (seq.size() == 0 || seq.size() > 2 || !py::isinstance<py::str>(seq[0]))
      throw py::type_error(context + ": expected (type, {parameters})");
    ModuleSpec spec(seq[0].cast<std::string>());
    if (seq.size() == 2)
    {
      if (!py::isinstance<py::dict>(seq[1]))
        throw py::type_error(context + ": module parameters must be a dict");
      spec.params = paramsFromDict(py::reinterpret_borrow<py::dict>(seq[1]), context);
    }
    return spec;
  }

  throw py::type_error(
    context + ": expected a type name, (type, {parameters}) or {'type': ..., parameters}");
}


// a LIST is a sequence of specs; anything else (str, tuple, dict) is a single spec
static std::vector<ModuleSpec> toModuleSpecs(const py::handle& obj, const std::string& context)
{
  std::vector<ModuleSpec> specs;
  if (obj.is_none()) return specs;

  if (py::isinstance<py::list>(obj))
    for (const auto& item : obj) specs.push_back(toModuleSpec(item, context));
  else
    specs.push_back(toModuleSpec(obj, context));

  return specs;
}


static ModuleSpec specOrDefault(
  const py::object& obj, const ModuleSpec& default_spec, const std::string& context)
{
  return obj.is_none() ? default_spec : toModuleSpec(obj, context);
}


// ---- shared model configuration ---------------------------------------------------------------

static ModelConfig makeModelConfig(
  SpectralGrid& grid,
  const size_t nb_grid_points,
  const std::vector<double>& boundary_pressures,
  const std::string& opacity_path,
  const std::vector<std::pair<std::string, std::string>>& opacity_species,
  const py::object& clouds,
  const py::object& cloud_ramp,
  const py::object& chemistry,
  const py::object& radiative_transfer,
  const py::object& convection,
  const py::object& solver,
  const py::object& kzz)
{
  ModelConfig config;
  config.nb_grid_points = nb_grid_points;
  config.boundary_pressures = boundary_pressures;
  config.opacity_path = opacity_path.empty() ? grid.crossSectionFilePath() : opacity_path;
  config.opacity_species = opacity_species;
  config.clouds = toModuleSpecs(clouds, "clouds");
  config.cloud_ramp = specOrDefault(cloud_ramp, ModelConfig().cloud_ramp, "cloud_ramp");
  config.chemistry = toModuleSpecs(chemistry, "chemistry");
  config.radiative_transfer = specOrDefault(
    radiative_transfer, ModelConfig().radiative_transfer, "radiative_transfer");
  config.convection = specOrDefault(convection, ModelConfig().convection, "convection");
  config.solver = specOrDefault(solver, ModelConfig().solver, "solver");
  config.kzz = specOrDefault(kzz, ModelConfig().kzz, "kzz");
  return config;
}

// the shared keyword arguments, in the order they appear in every constructor
#define BAERLI_MODEL_CONFIG_ARGS \
  py::arg("nb_grid_points") = 100, \
  py::arg("boundary_pressures") = std::vector<double>{1e2, 1e-6}, \
  py::arg("opacity_path") = "", \
  py::arg("opacity_species") = std::vector<std::pair<std::string, std::string>>{}, \
  py::arg("clouds") = py::none(), \
  py::arg("cloud_ramp") = py::none(), \
  py::arg("chemistry"), \
  py::arg("radiative_transfer") = py::none(), \
  py::arg("convection") = py::none(), \
  py::arg("solver") = py::none(), \
  py::arg("kzz") = py::none()

static const char* model_config_doc =
  "Shared configuration (keyword-only):\n"
  "  nb_grid_points      number of pressure levels (default 100)\n"
  "  boundary_pressures  [bottom, top] in bar\n"
  "  opacity_path        cross-section data root (default: the grid's)\n"
  "  opacity_species     list of (species symbol, data folder) pairs\n"
  "  clouds              list of cloud module specs; their optical properties are summed:\n"
  "                        ('fixed', {file})  prescribed tau/w/g over (pressure, wavelength)\n"
  "                        ('fixed', {})      table handed over with set_cloud_optical_properties\n"
  "                        ('mie_slab', {condensate, particle_radius [micron], sigma=1,\n"
  "                                      top_pressure, bottom_pressure, optical_depth +\n"
  "                                      reference_wavelength=1 | column_density,\n"
  "                                      mie_resolution=200})  Mie particles of one condensate\n"
  "                        ('ackerman_marley', {condensate, fsed=1, fsed_mode='const'|'exp', b=1,\n"
  "                                      eps=1e-2, sigma=2, kzz_min=1e5, mixing_length=\n"
  "                                      'scale_height'|'lapse_ratio', relax=0.5, max_change=0.3,\n"
  "                                      tolerance=0.05, gate=1e-2, seed=1e-2, bulk_density,\n"
  "                                      mie_resolution, mie_radii})\n"
  "                                      Ackerman & Marley cloud on the equilibrium chemistry's\n"
  "                                      rainout condensation (condensation='rainout' required)\n"
  "                      default: no clouds\n"
  "  cloud_ramp          onset of the cloud opacity in the iteration: 'default' ({tau_start=1,\n"
  "                      gate=1e-2, factor=2, backoff=2}: nothing until the corrector's easy start\n"
  "                      is over, then the cloud enters with at most tau_start of optical depth\n"
  "                      at 1 micron and grows by factor on every iteration whose residual is\n"
  "                      below gate; a step that lifts the residual above backoff is undone and\n"
  "                      the growth factor reduced to its square root) or 'none'\n"
  "  chemistry           list of chemistry module specs, applied in order:\n"
  "                        ('equilibrium', {parameter_file, metallicity=1, c_to_o=0.5,\n"
  "                                         condensation='none'|'equilibrium'|'rainout'})\n"
  "                        ('isoprofile', {symbol: mixing ratio, ...})\n"
  "                        ('fixed', {file})\n"
  "                        ('manabe_wetherald', {surface_rh=0.77})\n"
  "                        ('quench', {metallicity=1})  Zahnle & Marley 2014 quenching\n"
  "                        ('external', {})  composition set via model.set_composition\n"
  "  radiative_transfer  ('disort', {nb_streams=4}) [default],\n"
  "                      ('adding_doubling', {nb_streams=2}) or\n"
  "                      ('toon', {nb_streams=2})  Toon et al. 1989 two-stream source function\n"
  "  convection          'mlt_dry' [default] / 'mlt_moist' ({alpha=1, min_pressure}),\n"
  "                      'dry' / 'moist' ({min_pressure, max_sweeps=10}), 'none'\n"
  "  solver              'ratio_ul' [default] / 'flux_divergence' / 'ptc' /\n"
  "                      'time_stepping' / 'time_stepping_lre' / 'helios', with\n"
  "                      {max_iterations=100, convergence_threshold=1e-4} for all,\n"
  "                      {gamma, ng_interval, max_change, lre_fraction} for the\n"
  "                      relaxation schemes (max_change also for ptc), and\n"
  "                      {ng_interval=0, step_init=10, step_grow=1.1, step_shrink=1.5,\n"
  "                      adapt_interval=20, step_exponent=0.1, max_step=500,\n"
  "                      stencil='backward'|'centered'|'forward',\n"
  "                      residual='flux'|'heating'} for helios\n"
  "  kzz                 eddy diffusion profile: 'mlt' [default] ({scaling='velocity'|'flux',\n"
  "                      radiative='constant' [default] | 'power_law' (slope required; <0 grows\n"
  "                      upward, irradiated planets; >0 decays to min, self-luminous) | 'fixed'\n"
  "                      (value), min=1e4, relax=0.5, tolerance=0.05}),\n"
  "                      ('constant', {value}), ('power_law', {value, pressure=1, slope})\n"
  "A module spec is a type name, a (type, {parameters}) tuple, or a dict with a 'type' key.\n";


static std::unique_ptr<BrownDwarf> make_brown_dwarf(
  SpectralGrid& grid,
  double effective_temperature,
  double surface_gravity,
  double radius,
  bool variable_gravity,
  size_t nb_grid_points,
  const std::vector<double>& boundary_pressures,
  const std::string& opacity_path,
  const std::vector<std::pair<std::string, std::string>>& opacity_species,
  const py::object& clouds,
  const py::object& cloud_ramp,
  const py::object& chemistry,
  const py::object& radiative_transfer,
  const py::object& convection,
  const py::object& solver,
  const py::object& kzz)
{
  const ModelConfig config = makeModelConfig(
    grid, nb_grid_points, boundary_pressures, opacity_path, opacity_species, clouds, cloud_ramp,
    chemistry, radiative_transfer, convection, solver, kzz);

  return std::make_unique<BrownDwarf>(
    &grid, config, effective_temperature, surface_gravity, radius, variable_gravity);
}


static std::unique_ptr<GasPlanet> make_gas_planet(
  SpectralGrid& grid,
  double internal_temperature,
  double surface_gravity,
  double instellation,
  double zenith_angle,
  const py::object& stellar_spectrum,
  double radius,
  bool variable_gravity,
  size_t nb_grid_points,
  const std::vector<double>& boundary_pressures,
  const std::string& opacity_path,
  const std::vector<std::pair<std::string, std::string>>& opacity_species,
  const py::object& clouds,
  const py::object& cloud_ramp,
  const py::object& chemistry,
  const py::object& radiative_transfer,
  const py::object& convection,
  const py::object& solver,
  const py::object& kzz)
{
  const ModelConfig config = makeModelConfig(
    grid, nb_grid_points, boundary_pressures, opacity_path, opacity_species, clouds, cloud_ramp,
    chemistry, radiative_transfer, convection, solver, kzz);

  return std::make_unique<GasPlanet>(
    &grid, config, internal_temperature, surface_gravity, radius, variable_gravity,
    instellation, zenith_angle, toModuleSpec(stellar_spectrum, "stellar_spectrum"));
}


static std::unique_ptr<TerrestrialPlanet> make_terrestrial_planet(
  SpectralGrid& grid,
  double surface_gravity,
  double instellation,
  double zenith_angle,
  const py::object& stellar_spectrum,
  const py::object& surface,
  size_t nb_grid_points,
  const std::vector<double>& boundary_pressures,
  const std::string& opacity_path,
  const std::vector<std::pair<std::string, std::string>>& opacity_species,
  const py::object& clouds,
  const py::object& cloud_ramp,
  const py::object& chemistry,
  const py::object& radiative_transfer,
  const py::object& convection,
  const py::object& solver,
  const py::object& kzz)
{
  const ModelConfig config = makeModelConfig(
    grid, nb_grid_points, boundary_pressures, opacity_path, opacity_species, clouds, cloud_ramp,
    chemistry, radiative_transfer, convection, solver, kzz);

  return std::make_unique<TerrestrialPlanet>(
    &grid, config, surface_gravity, instellation, zenith_angle,
    toModuleSpec(stellar_spectrum, "stellar_spectrum"), toModuleSpec(surface, "surface"));
}


static std::vector<std::string> get_species_symbols()
{
  std::vector<std::string> symbols;
  symbols.reserve(constants::species_data.size());
  for (auto& s : constants::species_data)
    symbols.push_back(s.symbol);
  return symbols;
}


// the methods every object class shares
template <class Object>
static void defineObjectMethods(py::class_<Object>& cls)
{
  cls
    .def("initialize",
      [](Object& self, const py::object& profile, const py::object& chemistry) {
        self.initialize(
          toModuleSpec(profile, "initial_profile"), toModuleSpecs(chemistry, "chemistry"));
      },
      py::arg("profile"), py::arg("chemistry") = py::none(),
      "Initialize from an analytic temperature profile plus chemistry.\n"
      "profile: ('adiabat', {surface_temperature, stratosphere_temperature}),\n"
      "         ('milne', {kappa_ross, effective_temperature=<object's>}),\n"
      "         ('const', {temperature}),\n"
      "         ('guillot', {kappa_ir, t_irr, gamma, t_int=<object's>, mode='isotropic', f=0.25\n"
      "                      | mode='beam', mu=<zenith angle>})\n"
      "chemistry: module specs for the initial composition (default: the model's own).")
    .def("initialize_from_arrays", &Object::initializeFromArrays,
      py::arg("temperature"),
      py::arg("number_densities"),
      py::arg("mean_molecular_weight"),
      "Initialize from saved temperature, number densities, and mean molecular weight arrays")
    .def("compute", &Object::compute,
      py::arg("tolerance") = 0.0, py::arg("max_iterations") = 0, py::arg("warm_start") = false,
      "Iterate to radiative-convective equilibrium; returns True on convergence.\n"
      "tolerance / max_iterations override the solver spec for this call (<= 0: keep).\n"
      "warm_start=True: the current profile is a converged state (e.g. the previous pass of a\n"
      "coupling loop), so the corrector skips its easy-start ramp.")
    .def("set_chemistry_enabled", &Object::setChemistryEnabled,
      py::arg("type"), py::arg("enabled"),
      "Enable/disable the chemistry modules of the given type (e.g. 'quench'); returns how many\n"
      "modules were affected. A disabled module passes the composition through.")
    .def("set_composition", &Object::setExternalComposition,
      py::arg("species"), py::arg("mixing_ratios"),
      "Hand a composition to the 'external' chemistry module: species symbols and a table\n"
      "mixing_ratios[level][k] on this model's pressure grid (index 0 = bottom). Unknown symbols\n"
      "are ignored; the supplied species are rescaled per level to the budget the preceding\n"
      "modules gave them, everything else is left untouched.")
    .def("set_cloud_optical_properties", &Object::setCloudOpticalProperties,
      py::arg("pressure"), py::arg("wavelength"), py::arg("optical_depth"),
      py::arg("single_scattering"), py::arg("asymmetry"),
      "Hand a table of cloud optical properties to the 'fixed' cloud module(s) configured\n"
      "without a file. pressure[np] in bar (levels, any order), wavelength[nw] in micron,\n"
      "optical_depth / single_scattering / asymmetry [np][nw]; the row at pressure p_k holds the\n"
      "optical depth of the input layer between p_k and the next level towards lower pressure.\n"
      "Mapped conservatively (cumulative optical depth in ln p) onto the model layers; see\n"
      "baerli.clouds.slab for a grey slab.")
    .def("cloud_optical_depth", &Object::cloudOpticalDepth, py::arg("wavelength") = 1.0,
      "Summed cloud optical depth per layer (nb_grid_points-1 values, 0 = bottom) at the spectral\n"
      "point closest to `wavelength` [micron].")
    .def("cloud_optical_depth_per_module", &Object::cloudOpticalDepthPerModule,
      py::arg("wavelength") = 1.0,
      "Per cloud module: optical depth per layer at the spectral point closest to `wavelength`.")
    .def("cloud_optics", &Object::cloudOptics, py::arg("wavelength") = 1.0,
      "The combined cloud optical properties the radiative transfer uses, per layer at the\n"
      "spectral point closest to `wavelength` [micron]: (optical_depth, single_scattering,\n"
      "asymmetry), each with nb_grid_points-1 values (0 = bottom).")
    .def("recompute_chemistry", &Object::recomputeChemistry, py::arg("lagged"),
      "Diagnostic: the composition the chemistry modules give at the current temperature on the\n"
      "committed path (lagged=False, e.g. FastChem rainout) or the Newton's trial path\n"
      "(lagged=True, e.g. the depleted gas phase). Returns number_densities[level][species]; the\n"
      "model's composition is left unchanged.")
    .def("cloud_diagnostics", &Object::cloudDiagnostics,
      "Per cloud module a dict name -> per-layer values (nb_grid_points-1, 0 = bottom); the\n"
      "Ackerman & Marley module reports condensate_mmr, column_density [cm^-2], r_g, r_eff, r_w\n"
      "[micron], alpha and fsed; prescribed modules report nothing.")
    .def("cloud_ramp_scale", &Object::cloudRampScale,
      "The factor the cloud optical depths are currently multiplied with in the radiative\n"
      "transfer (the cloud ramp; 1 = full cloud). cloud_optics() includes it, the module\n"
      "diagnostics (cloud_optical_depth, ...) do not.")
    .def("cloud_module_types", &Object::cloudModuleTypes,
      "Type keywords of the configured cloud modules, in order.")
    .def_readonly("radiation_field", &Object::radiation_field)
    .def_property_readonly("atmosphere", &Object::getAtmosphere);
}


PYBIND11_MODULE(_baerli, m) {
    m.doc() = "Baerli compiled core -- use the baerli package";

    m.def("species_symbols", &get_species_symbols,
        "Return the list of all chemical species symbols (indexed by species ID)");

#ifndef BAERLI_NEOVULCAN_DIR
#define BAERLI_NEOVULCAN_DIR ""
#endif
    // directory of the neoVULCAN checkout fetched at configure time ("" if not fetched)
    m.attr("neovulcan_dir") = BAERLI_NEOVULCAN_DIR;

    // ---- SpectralGrid ----
    // Raw constructors; the baerli.SpectralGrid factories (constant_resolution, covering, ...)
    // are the intended interface.
    py::class_<SpectralGrid>(m, "SpectralGrid", py::dynamic_attr())
        .def(py::init<
            const std::string&,
            const std::string&,
            unsigned int,
            double,
            double,
            double>(),
            py::arg("opacity_path"),
            py::arg("wavenumber_file"),
            py::arg("discretisation"),
            py::arg("step"),
            py::arg("wavelength_min"),
            py::arg("wavelength_max"),
            "discretisation: 0 constant wavenumber step, 1 constant wavelength step,\n"
            "2 constant resolving power; `step` is the step or the resolution R")
        .def(py::init<
            const std::string&,
            const std::string&,
            unsigned int,
            double,
            double,
            double,
            double,
            double,
            unsigned int,
            size_t,
            double,
            size_t>(),
            py::arg("opacity_path"),
            py::arg("wavenumber_file"),
            py::arg("discretisation"),
            py::arg("step"),
            py::arg("wavelength_min"),
            py::arg("wavelength_max"),
            py::arg("temperature_min"),
            py::arg("temperature_max"),
            py::arg("nb_temperatures"),
            py::arg("nb_points"),
            py::arg("stellar_temperature"),
            py::arg("nb_points_stellar"),
            "discretisation 3: composite-Planck covering distribution")
        .def_property_readonly("opacity_path",
            [](SpectralGrid& g) { return g.crossSectionFilePath(); })
        .def_readonly("wavenumber_list", &SpectralGrid::wavenumber_list)
        .def_readonly("wavelength_list", &SpectralGrid::wavelength_list)
        .def_readonly("nb_spectral_points", &SpectralGrid::nb_spectral_points)
        .def_readonly("nb_spectral_points_full", &SpectralGrid::nb_spectral_points_full)
        .def("wavelength_to_wavenumber",
            py::overload_cast<const double>(&SpectralGrid::wavelengthToWavenumber))
        .def("wavenumber_to_wavelength",
            py::overload_cast<const double>(&SpectralGrid::wavenumberToWavelength));

    // ---- Atmosphere (read-only view) ----
    py::class_<Atmosphere>(m, "Atmosphere")
        .def_readonly("nb_grid_points", &Atmosphere::nb_grid_points)
        .def_readonly("pressure", &Atmosphere::pressure)
        .def_readonly("temperature", &Atmosphere::temperature)
        .def_readonly("altitude", &Atmosphere::altitude)
        .def_readonly("scale_height", &Atmosphere::scale_height)
        .def_readonly("mass_density", &Atmosphere::mass_density)
        .def_readonly("mean_molecular_weight", &Atmosphere::mean_molecular_weight)
        .def_readonly("number_densities", &Atmosphere::number_densities)
        .def_readonly("convective", &Atmosphere::convective)
        .def_readonly("kzz", &Atmosphere::kzz)
        .def_property_readonly("condensate_symbols",
            [](const Atmosphere& a) { return a.condensates.symbols; },
            "FastChem symbols of the condensed phase (empty without condensation)")
        .def_property_readonly("condensate_weights",
            [](const Atmosphere& a) { return a.condensates.weights; }, "formula weights, g/mol")
        .def_property_readonly("condensate_densities",
            [](const Atmosphere& a) { return a.condensates.densities; },
            "condensate densities [level][k] in formula units per cm^3; in rainout mode the amount\n"
            "condensing AT each level");

    // ---- RadiativeTransferOutput ----
    py::class_<RadiativeTransferOutput>(m, "RadiativeTransferOutput")
        .def_readonly("spectrum", &RadiativeTransferOutput::spectrum)
        .def_readonly("flux_total", &RadiativeTransferOutput::flux_total)
        .def_readonly("flux_up_total", &RadiativeTransferOutput::flux_up_total)
        .def_readonly("flux_down_total", &RadiativeTransferOutput::flux_down_total)
        .def_readonly("mean_intensity_total", &RadiativeTransferOutput::mean_intensity_total)
        .def_readonly("flux", &RadiativeTransferOutput::flux)
        .def_readonly("flux_up", &RadiativeTransferOutput::flux_up)
        .def_readonly("flux_down", &RadiativeTransferOutput::flux_down)
        .def_readonly("mean_intensity", &RadiativeTransferOutput::mean_intensity)
        .def_readonly("flux_divergence", &RadiativeTransferOutput::flux_divergence)
        .def_readonly("net_heating", &RadiativeTransferOutput::net_heating)
        .def_readonly("net_flux_jacobian", &RadiativeTransferOutput::net_flux_jacobian)
        .def_readonly("net_heating_jacobian", &RadiativeTransferOutput::net_heating_jacobian);

    // ---- BrownDwarf ----
    py::class_<BrownDwarf> brown_dwarf(m, "BrownDwarf", py::dynamic_attr());
    brown_dwarf.def(py::init(&make_brown_dwarf),
        py::arg("grid"),
        py::kw_only(),
        py::arg("effective_temperature"),
        py::arg("surface_gravity"),
        py::arg("radius") = 0.0,
        py::arg("variable_gravity") = false,
        BAERLI_MODEL_CONFIG_ARGS,
        py::keep_alive<1, 2>(),
        "Self-luminous brown dwarf.\n"
        "  effective_temperature  K; sets the internal flux sigma T_eff^4\n"
        "  surface_gravity        cm/s^2\n"
        "  radius                 cm, bottom-of-domain radius (used with variable_gravity)\n"
        "  variable_gravity       gravity varies with altitude (default False)\n");
    defineObjectMethods(brown_dwarf);
    brown_dwarf.def("eval_radiation", &BrownDwarf::evalRadiation, py::arg("compute_jacobian"),
        "Diagnostic: one radiative-transfer solve at the current state with or without the\n"
        "temperature Jacobians; returns the net flux per level (mean intensity in radiation_field).");

    // ---- GasPlanet ----
    py::class_<GasPlanet> gas_planet(m, "GasPlanet", py::dynamic_attr());
    gas_planet.def(py::init(&make_gas_planet),
        py::arg("grid"),
        py::kw_only(),
        py::arg("internal_temperature"),
        py::arg("surface_gravity"),
        py::arg("instellation"),
        py::arg("zenith_angle"),
        py::arg("stellar_spectrum"),
        py::arg("radius") = 0.0,
        py::arg("variable_gravity") = false,
        BAERLI_MODEL_CONFIG_ARGS,
        py::keep_alive<1, 2>(),
        "Irradiated gas planet without a surface.\n"
        "  internal_temperature   K; sets the internal flux sigma T_int^4\n"
        "  surface_gravity        cm/s^2\n"
        "  instellation           incident stellar flux at the planet, erg/cm^2/s\n"
        "  zenith_angle           cosine of the stellar zenith angle\n"
        "  stellar_spectrum       ('tabulated', {file}) or ('blackbody', {temperature})\n"
        "  radius, variable_gravity   as for BrownDwarf\n");
    defineObjectMethods(gas_planet);

    // ---- TerrestrialPlanet ----
    py::class_<TerrestrialPlanet> terrestrial_planet(m, "TerrestrialPlanet", py::dynamic_attr());
    terrestrial_planet.def(py::init(&make_terrestrial_planet),
        py::arg("grid"),
        py::kw_only(),
        py::arg("surface_gravity"),
        py::arg("instellation"),
        py::arg("zenith_angle"),
        py::arg("stellar_spectrum"),
        py::arg("surface"),
        BAERLI_MODEL_CONFIG_ARGS,
        py::keep_alive<1, 2>(),
        "Irradiated planet with a solid surface.\n"
        "  surface_gravity        cm/s^2\n"
        "  instellation           incident stellar flux at the planet, erg/cm^2/s\n"
        "  zenith_angle           cosine of the stellar zenith angle\n"
        "  stellar_spectrum       ('tabulated', {file}) or ('blackbody', {temperature})\n"
        "  surface                'blackbody', ('simple', {albedo, wavelength_switch}) or\n"
        "                         ('variable_albedo', {file})\n");
    defineObjectMethods(terrestrial_planet);
    terrestrial_planet
        .def("eval_forward", &TerrestrialPlanet::evalForward,
            py::arg("temperature"), py::arg("compute_jac"), py::arg("recompute_opacity") = true,
            "Diagnostic: one forward solve at the given T; returns net flux per level. With "
            "compute_jac, also fills radiation_field.net_flux_jacobian / net_heating_jacobian.")
        .def_property_readonly("surface_temperature", &TerrestrialPlanet::getSurfaceTemperature);

    m.attr("model_config_doc") = model_config_doc;
}
