"""Post-processed cloudy spectrum of the converged brown dwarf.

Takes the temperature profile and composition of output_brown_dwarf.nc (no temperature iteration),
adds the Mg2SiO4 cloud optical properties computed with LX-MIE on the same pressure grid and does
one radiative-transfer solve with DISORT and 32 streams.

    python run_brown_dwarf_postprocess.py                  # full spectral grid of the input file
    python run_brown_dwarf_postprocess.py --resolution 500 # quick test on a coarser grid
    python run_brown_dwarf_postprocess.py --resolution 100000 --wavelength_min 0.55 --wavelength_max 5.6
                                                           # high resolution on a restricted range (the net
                                                           # flux printed at the end is then not bolometric)
    python run_brown_dwarf_postprocess.py --clear --output output_brown_dwarf_postprocess_clear.nc
                                                           # same solve without the cloud
    python run_brown_dwarf_postprocess.py --solver adding_doubling --streams 2 --output output_brown_dwarf_postprocess_ad2.nc
                                                           # adding-doubling, 2 angles per hemisphere
    python run_brown_dwarf_postprocess.py --solver toon --streams 2 --output output_brown_dwarf_postprocess_toon2.nc
                                                           # Toon two-stream source function, 2 angles per hemisphere
    python run_brown_dwarf_postprocess.py --no_scattering --output output_brown_dwarf_postprocess_noscat.nc
                                                           # extinction-only cloud: same extinction optical
                                                           # depth, single-scattering albedo set to 0

The Mie output holds LEVEL values (extinction/scattering coefficients in cm^-1, asymmetry
parameter). The `fixed` cloud module wants LAYER optical depths, so the coefficients are integrated
over each layer with the trapezoidal rule in altitude -- the same rule the radiative transfer uses
for the gas. The layer single-scattering albedo is tau_sca / tau_ext and the asymmetry parameter is
weighted with the scattering coefficient.
"""
import argparse
import time

import numpy as np

import baerli


parser = argparse.ArgumentParser()
parser.add_argument("--input", default="output_brown_dwarf.nc")
parser.add_argument("--cloud", default="/home/kitzmann/Code/Mie/lx-mie/output/mg2sio4_cloud/mg2sio4_cloud_optics.npz")
parser.add_argument("--output", default="output_brown_dwarf_postprocess.nc")
parser.add_argument("--solver", default="disort", choices=["disort", "adding_doubling", "toon"])
parser.add_argument("--streams", type=int, default=32,
                    help="disort: total number of streams; adding_doubling, toon: angles per hemisphere")
parser.add_argument("--clear", action="store_true", help="cloud-free: skip the cloud optical properties")
parser.add_argument("--no_scattering", action="store_true",
                    help="extinction-only cloud: keep the extinction optical depth, set the single-scattering albedo to 0")
parser.add_argument("--resolution", type=float, default=None, help="override the spectral resolution")
parser.add_argument("--wavelength_min", type=float, default=None, help="override the lower wavelength limit (micron)")
parser.add_argument("--wavelength_max", type=float, default=None, help="override the upper wavelength limit (micron)")
args = parser.parse_args()


# --- Rebuild the model of the input file, with 32 streams and a prescribed cloud ---

config = baerli.load_output_config(args.input)

if args.resolution is not None:
    config["grid"]["resolution"] = args.resolution
if args.wavelength_min is not None:
    config["grid"]["wavelength_min"] = args.wavelength_min
if args.wavelength_max is not None:
    config["grid"]["wavelength_max"] = args.wavelength_max

model_config = config["model"]
model_config["radiative_transfer"] = {"type": args.solver, "nb_streams": args.streams}
if not args.clear:
    model_config["clouds"] = [{"type": "fixed"}]
    model_config["cloud_ramp"] = {"type": "none"}      # full cloud at once, no iteration here
model_config["initial_profile"] = {"type": "file", "file": args.input}

model, grid = baerli.build_model(config)

atm = model.atmosphere
pressure = np.asarray(atm.pressure)                    # bar, bottom -> top
altitude = np.asarray(atm.altitude)                    # cm


# --- Cloud optical properties: level coefficients -> layer optical depths ---

def set_cloud():
    mie = np.load(args.cloud)

    # the cloud data may be ordered top -> bottom (cloud-model order); the model runs bottom -> top
    if mie["pressure_bar"][0] < mie["pressure_bar"][-1]:
        per_level = len(mie["pressure_bar"])
        mie = {key: (mie[key][::-1] if mie[key].ndim > 0 and mie[key].shape[0] == per_level
                     and key not in ("wavelength_micron", "n_real", "n_imag", "species") else mie[key])
               for key in mie.files}

    if len(mie["pressure_bar"]) != len(pressure) or not np.allclose(mie["pressure_bar"], pressure, rtol=1e-6):
        raise SystemExit("the pressure grid of the cloud optics differs from the one of " + args.input)
    if not np.allclose(mie["temperature_K"], np.asarray(atm.temperature), rtol=1e-6):
        raise SystemExit("the temperature profile of the cloud optics differs from the one of " + args.input)

    wavelength_cloud = mie["wavelength_micron"]
    kappa_ext = mie["kappa_ext_cm1"]                       # [level][wavelength]
    kappa_sca = mie["kappa_sca_cm1"]
    g_level = mie["asymmetry_parameter"]

    dz = np.diff(altitude)[:, None]                        # layer j between levels j and j+1
    tau_ext = 0.5 * (kappa_ext[:-1] + kappa_ext[1:]) * dz
    tau_sca = 0.5 * (kappa_sca[:-1] + kappa_sca[1:]) * dz
    tau_sca_g = 0.5 * (kappa_sca[:-1] * g_level[:-1] + kappa_sca[1:] * g_level[1:]) * dz

    ssa = np.divide(tau_sca, tau_ext, out=np.zeros_like(tau_ext), where=tau_ext > 0)
    g = np.divide(tau_sca_g, tau_sca, out=np.zeros_like(tau_sca), where=tau_sca > 0)

    if args.no_scattering:                                 # all of the extinction acts as absorption
        ssa = np.zeros_like(ssa)
        g = np.zeros_like(g)

    # table convention: the row at level k holds the layer between level k and the next one towards
    # lower pressure; the row of the top level is ignored
    pad = lambda a: np.vstack([a, a[-1:]])
    model.set_cloud_optical_properties(
        pressure=pressure.tolist(),
        wavelength=wavelength_cloud.tolist(),
        optical_depth=np.vstack([tau_ext, np.zeros((1, tau_ext.shape[1]))]).tolist(),
        single_scattering=pad(ssa).tolist(),
        asymmetry=pad(g).tolist())

    i_1um = np.argmin(np.abs(wavelength_cloud - 1.0))
    print(f"\nCloud column optical depth from the Mie data: {tau_ext[:, i_1um].sum():.3f} at "
          f"{wavelength_cloud[i_1um]:.3f} micron, {tau_ext[:, np.argmin(np.abs(wavelength_cloud - 10.0))].sum():.3f} at 10 micron")
    print(f"Cloud column optical depth in the model:      {np.sum(model.cloud_optical_depth(1.0)):.3f} at 1 micron")


if not args.clear:
    set_cloud()


# --- One radiative-transfer solve at the fixed temperature profile ---

print(f"\nRadiative transfer: {args.solver} with {args.streams} {'streams' if args.solver == 'disort' else 'angles per hemisphere'}, {grid.nb_spectral_points} spectral points")
start = time.time()
model.eval_radiation(False)
print(f"  done after {time.time() - start:.0f} s")

rf = model.radiation_field
flux_total = np.asarray(rf.flux_total)
sigma_t4 = 5.670374419e-5 * model_config["effective_temperature"]**4

print(f"\nNet flux at the top:  {flux_total[-1]:.4e} erg/cm2/s  (sigma T_eff^4 = {sigma_t4:.4e}, "
      f"ratio {flux_total[-1] / sigma_t4:.4f})")


# --- Save ---

baerli.save_model(args.output, model, grid, attrs={
    "postprocess": f"single radiative-transfer solve on the profile of {args.input}; no temperature iteration",
    "cloud_optics_file": "none (cloud-free)" if args.clear else args.cloud,
    "cloud_scattering": "none (cloud-free)" if args.clear else
                        "off: extinction-only cloud, single-scattering albedo set to 0" if args.no_scattering else "on"})
print(f"\nSaved {args.output}")
