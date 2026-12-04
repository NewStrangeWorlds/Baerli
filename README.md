
# Bärli

<p align="left">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="baerli_logo/baerli-lockup-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="baerli_logo/baerli-lockup-light.png">
    <img alt="Bärli logo" src="baerli_logo/baerli-lockup-light.png" width="400">
  </picture>
</p>

I am is still under development :)

**Bärli** (ASCII: Baerli), developed at the University of Bern, computes one-dimensional radiative-convective equilibrium atmospheres of brown dwarfs, gas giant planets and terrestrial planets. In Swiss German, **Bärli** means “little bear”, a nod to the fact that it inherits some of its code from the BeAR retrieval codebase.
The C++ core is used through the `baerli` Python package.

## Building

```sh
mkdir -p build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make -j
```

This places the compiled core `_baerli*.so` inside the `baerli/` package directory, so
`import baerli` works from the repository root (or with the repository root on `PYTHONPATH`).

## Opacity data

The repository does not include opacity data. The tabulated cross sections are read from one
directory (the `opacity_path` of the spectral grid), with one folder per species:

- **Atoms, ions and molecules**: the [DACE opacity database](https://dace.unige.ch/opacityDatabase/)
  provides HELIOS-K cross sections in the binary format that Bärli reads.
- **Collision-induced absorption and alkalis**: the H2-H2, H2-He and H-He CIA tables and the Na
  and K cross sections with the Allard line wings are available as a Zenodo archive (about 20 GB,
  [doi:10.5281/zenodo.24825646](https://doi.org/10.5281/zenodo.24825646)).

Each species folder needs a `filelist.dat` that lists its files with their pressures and
temperatures. The Zenodo archive already contains them; for the DACE downloads they are created
with

```sh
python tools/create_filelist.py /data/opacities/Molecules
```

which reads the temperatures, pressures and species masses from the HELIOS-K file and folder
names (requires the `pyteomics` package; see `--help` for data in other units).

## Configuring a model

A model is configured with keyword arguments. Object-specific physical parameters (gravity,
effective or internal temperature, instellation, ...) are plain keyword arguments; every
pluggable component is a *module spec*: a type name, a `(type, {parameters})` tuple, or a dict
with a `"type"` key. Each component accepts only its own parameters and rejects everything
else, so e.g. a relaxation-solver knob can never be passed silently to the Newton solver.

```python
import baerli

grid = baerli.SpectralGrid.constant_resolution(
    "/data/opacities/", resolution=1000.0, wavelength_min=0.3, wavelength_max=100.0)

model = baerli.BrownDwarf(
    grid,
    effective_temperature=1000.0,      # K
    surface_gravity=10**4.5,           # cm/s^2
    nb_grid_points=100,
    boundary_pressures=[1e2, 1e-6],    # bar, bottom -> top
    opacity_species=[("CIA-H2-H2", "CIA/H2-H2"), ("H2O", "Molecules/1H2-16O__POKAZATEL_e2b")],
    chemistry=[("equilibrium", dict(parameter_file="fastchem_parameters.dat",
                                    metallicity=1.0, c_to_o=0.5))],
    radiative_transfer=("disort", dict(nb_streams=4)),
    convection="mlt_dry",
    solver=("ratio_ul", dict(max_iterations=200, convergence_threshold=1e-5)))

model.initialize(("milne", dict(kappa_ross=1e-2)))     # or model.initialize_from_file("out.nc")
model.compute()
baerli.save_model("output_brown_dwarf.nc", model)      # stores the full configuration
```

See `run_brown_dwarf.py`, `run_brown_dwarf_clouds.py` (clear vs Ackerman & Marley clouds), `run_gas.py`, `run_earth.py` and `run_venus.py` for complete
examples, and `help(baerli.BrownDwarf)` / `baerli.model_config_doc` for the argument lists.

### Components

| keyword              | types and parameters |
|----------------------|----------------------|
| `clouds` (list)      | `fixed` {file} (prescribed layer optical depth, single-scattering albedo and asymmetry parameter over pressure and wavelength; without `file` the table is handed over with `model.set_cloud_optical_properties(**table)`, e.g. from `baerli.clouds.slab(optical_depth, top_pressure, bottom_pressure, single_scattering=0, asymmetry=0)`); `mie_slab` {condensate (name from `src/cloud/condensate_data.h`, e.g. MgSiO3, Fe, H2O_ice, or a refractive-index file), particle_radius [µm], sigma=1 (lognormal geometric standard deviation), top_pressure, bottom_pressure [bar], optical_depth + reference_wavelength=1 [µm] or column_density [cm⁻²], mie_resolution=200} (a deck of Mie particles, uniform in ln p; optics from LX-MIE on the shipped refractive indices in `data/refractive_indices/`); `ackerman_marley` {condensate, fsed=1, fsed_mode=const/exp, b=1, eps=1e-2, sigma=2, kzz_min=1e5, mixing_length=scale_height/lapse_ratio, relax=0.5, max_change=0.3, tolerance=0.05, gate=1e-2, seed=1e-2, bulk_density, mie_resolution, mie_radii} (Ackerman & Marley 2001 eddy-sedimentation cloud of one condensate on the rainout condensation of the `equilibrium` chemistry, one module per condensate, Kzz from the model's `kzz`); the optical properties of all listed modules are summed; default: no clouds |
| `cloud_ramp`         | `default` {tau_start=1, gate=1e-2}: the cloud opacity stays out of the radiative transfer until the corrector's easy start is over, then enters with at most tau_start of optical depth at 1 µm and doubles on every iteration whose residual is below gate; `none`: full cloud from the start |
| `chemistry` (list)   | `equilibrium` {parameter_file, metallicity=1, c_to_o=0.5, condensation=none/equilibrium/rainout (FastChem's condensed phase; needs the condensate data file in the parameter file, see `fastchem_parameters_condensates.dat`; the per-level condensate densities feed the cloud modules and the gas phase is depleted accordingly)}; `isoprofile` {symbol: mixing ratio, ...}; `fixed` {file}; `manabe_wetherald` {surface_rh=0.77}; `quench` {metallicity=1} (Zahnle & Marley 2014 quenching of CO/CH4/H2O, NH3/N2, HCN, CO2 with the model's `kzz`; list after `equilibrium`); `external` {} (composition handed in via `model.set_composition(species, mixing_ratios)`, e.g. from a kinetics code; list last) |
| `radiative_transfer` | `disort` {nb_streams=4}; `adding_doubling` {nb_streams=2}; `toon` {nb_streams=2} (Toon et al. 1989 two-stream: source function technique for the thermal radiation, two-stream fluxes for the stellar beam) |
| `convection`         | `mlt_dry`, `mlt_moist` {alpha=1, min_pressure}; `dry`, `moist` {min_pressure, max_sweeps=10}; `none` |
| `kzz`                | `mlt` (default) {scaling=velocity\|flux, radiative=constant (default)\|power_law {slope: <0 grows upward for irradiated planets, >0 decays to min for self-luminous objects}\|fixed {value}, min=1e4, relax=0.5, tolerance=0.05}: Kzz from the mixing-length convection, extended above the radiative-convective boundary; `constant` {value}; `power_law` {value, pressure=1, slope}; all in cm²/s |
| `solver`             | `ratio_ul` (default), `flux_divergence`, `ptc`, `time_stepping`, `time_stepping_lre`, `helios`; all take {max_iterations=100, convergence_threshold=1e-4}; the relaxation schemes add {gamma, ng_interval, max_change, lre_fraction}; `ptc` adds {max_change}; `helios` (HELIOS' per-level adaptive pseudo-time step, converged on the local flux imbalance) adds {ng_interval=0, step_init=10, step_grow=1.1, step_shrink=1.5, adapt_interval=20, step_exponent=0.1, max_step=500, stencil=backward/centered/forward, residual=flux/heating} |
| `stellar_spectrum`   | `tabulated` {file}; `blackbody` {temperature} |
| `surface`            | `blackbody`; `simple` {albedo, wavelength_switch}; `variable_albedo` {file} |
| `initialize(profile)`| `adiabat` {surface_temperature, stratosphere_temperature}; `milne` {kappa_ross, effective_temperature=object's}; `const` {temperature}; `guillot` {kappa_ir, t_irr, gamma, t_int=object's, mode="isotropic"/"beam", f=0.25 / mu=zenith angle} |

`convection` mlt_dry/mlt_moist (the default) requires the `ratio_ul` solver; use `dry`/`moist`
with the other schemes.

### Kinetics coupling (neoVULCAN)

`baerli.KineticsCoupling(model, chem, workdir=...)` alternates a Bärli model whose chemistry list
ends in `("external", {})` with a kinetics code exposing neoVULCAN's `VulcanChemistry` interface.
neoVULCAN itself is fetched at configure time like the other dependencies (commit pinned in
CMakeLists.txt; `-DFETCHCONTENT_SOURCE_DIR_NEOVULCAN=<checkout>` uses a local one,
`-DBAERLI_FETCH_NEOVULCAN=OFF` skips it) and loaded with `baerli.load_vulcan(config_path)`.
Each pass solves the RCE with the composition frozen, hands T, p and Kzz to the kinetics code on
its own grid, runs it to steady state (warm-started), and commits the returned mixing ratios with
Aitken relaxation and a dead band. The RCE tolerance tightens by a decade per pass. Use
`[equilibrium, quench, external]` so the quench approximation seeds the kinetics. See
`run_brown_dwarf_neovulcan.py` (thermal kinetics) and `run_gas_neovulcan.py` (irradiated planet with
photochemistry) with their neoVULCAN configurations in `configs/`.

### Spectral grids

`SpectralGrid.constant_resolution`, `.constant_wavenumber_step`, `.constant_wavelength_step`
and `.covering` (the composite-Planck covering distribution for irradiated atmospheres) all
take `opacity_path` first and the wavelength range in micron.

## Config files

The same configuration can be written as a TOML (or YAML / JSON) file whose sections mirror
the keyword arguments, see `configs/earth.toml`:

```sh
python -m baerli configs/earth.toml
```

or from Python: `model, grid = baerli.build_model(baerli.load_config("configs/earth.toml"))`.

## Output and provenance

`baerli.save_model` writes a NetCDF4 file with the atmosphere, the radiation field and the
spectrum, plus the complete grid and model configuration as the JSON attribute `config`
(scalars are also stored as flat attributes). `baerli.load_output_config(file)` reads it back
and `baerli.build_model(...)` rebuilds the model from it; `model.initialize_from_file(file)`
restarts from the saved profile and composition.
