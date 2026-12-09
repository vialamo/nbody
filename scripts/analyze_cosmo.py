import h5py
import numpy as np
import glob
import os
import sys
import argparse
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.widgets import Slider
import camb
from scipy.spatial import cKDTree

# Physics & Cosmological Constants
M_P_CGS = 1.67262192e-24
X_H = 0.76  # Primordial hydrogen mass fraction
G_CGS = 6.6743e-8
K_B_CGS = 1.3806e-16
Z_SOLAR = 0.0134  # Solar metal mass fraction


def get_camb_pk(omega_m, omega_b, hubble, ns, target_sigma8, scale_factors, k_min=1.0, k_max=20.0):
    """Generates theoretical non-linear P(k) using CAMB and Halofit."""
    pars = camb.CAMBparams()

    if hubble > 10.0:
        hubble = hubble / 100.0

    H0 = hubble * 100.0
    ombh2 = omega_b * (hubble ** 2)
    omch2 = (omega_m - omega_b) * (hubble ** 2)

    pars.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2)
    pars.InitPower.set_params(As=2e-9, ns=ns)
    pars.set_matter_power(redshifts=[0.0], kmax=2.0)
    default_results = camb.get_results(pars)
    default_sigma8 = default_results.get_sigma8()[-1]

    # Scale the primordial amplitude (As)
    target_As = 2e-9 * (target_sigma8 / default_sigma8) ** 2
    pars.InitPower.set_params(As=target_As, ns=ns)

    # Sanitize redshifts and sort for CAMB descending order
    redshifts_to_run = sorted(list({max(0.0, 1.0 / a - 1.0) for a in scale_factors}), reverse=True)

    pars.set_matter_power(redshifts=redshifts_to_run, kmax=k_max)
    pars.NonLinear = camb.model.NonLinear_both

    results = camb.get_results(pars)
    k_h, z_out, pk = results.get_matter_power_spectrum(minkh=k_min, maxkh=k_max, npoints=200)

    theory_pk = {}
    for i, z_val in enumerate(z_out):
        # Map the CAMB output back to the closest requested scale factor
        closest_a = min(scale_factors, key=lambda x: abs(max(0.0, 1.0 / x - 1.0) - z_val))
        theory_pk[closest_a] = (k_h, pk[i, :])

    return theory_pk


def assign_cic_grid(p_x, p_y, p_z, p_mass, domain_size, mesh_size):
    """Helper function to perform 3D Cloud-In-Cell (CIC) mass assignment."""
    N = mesh_size
    grid = np.zeros((N, N, N), dtype=np.float64)
    if len(p_x) == 0:
        return grid

    x = (p_x / domain_size) * N
    y = (p_y / domain_size) * N
    z = (p_z / domain_size) * N

    ix, iy, iz = np.floor(x).astype(int) % N, np.floor(y).astype(int) % N, np.floor(z).astype(int) % N
    fx, fy, fz = x - np.floor(x), y - np.floor(y), z - np.floor(z)
    ix1, iy1, iz1 = (ix + 1) % N, (iy + 1) % N, (iz + 1) % N

    np.add.at(grid, (ix, iy, iz), (1 - fx) * (1 - fy) * (1 - fz) * p_mass)
    np.add.at(grid, (ix1, iy, iz), fx * (1 - fy) * (1 - fz) * p_mass)
    np.add.at(grid, (ix, iy1, iz), (1 - fx) * fy * (1 - fz) * p_mass)
    np.add.at(grid, (ix1, iy1, iz), fx * fy * (1 - fz) * p_mass)
    np.add.at(grid, (ix, iy, iz1), (1 - fx) * (1 - fy) * fz * p_mass)
    np.add.at(grid, (ix1, iy, iz1), fx * (1 - fy) * fz * p_mass)
    np.add.at(grid, (ix, iy1, iz1), (1 - fx) * fy * fz * p_mass)
    np.add.at(grid, (ix1, iy1, iz1), fx * fy * fz * p_mass)

    return grid


def compute_cic_variance(p_x, p_y, p_z, p_mass, domain_size, mesh_size):
    """Calculates density variance using Cloud-In-Cell (CIC) mass assignment."""
    if len(p_x) == 0:
        return 0.0
    grid = assign_cic_grid(p_x, p_y, p_z, p_mass, domain_size, mesh_size)
    mean_grid = np.mean(grid)
    return np.var(grid / mean_grid) if mean_grid > 0 else 0.0


def compute_power_spectrum(p_x, p_y, p_z, p_mass, domain_size, mesh_size, part_mesh_size, gas_rho=None):
    """Calculates the 1D total matter power spectrum from particle and gas data."""
    N = mesh_size
    grid = assign_cic_grid(p_x, p_y, p_z, p_mass, domain_size, mesh_size)

    if part_mesh_size > 0 and mesh_size > part_mesh_size:
        from scipy.ndimage import gaussian_filter
        sigma = mesh_size / (2.0 * part_mesh_size)
        grid = gaussian_filter(grid, sigma=sigma, mode='wrap')

    if gas_rho is not None:
        cell_vol = (domain_size / N) ** 3
        grid += gas_rho * cell_vol

    mean_rho = np.mean(grid)
    delta = (grid - mean_rho) / mean_rho if mean_rho > 0 else grid

    fft_delta = np.fft.fftn(delta)
    box_vol = domain_size ** 3
    power_3d = (np.abs(fft_delta) ** 2) * (box_vol / (float(N) ** 6))

    k_1d = np.fft.fftfreq(N, d=domain_size / N) * 2.0 * np.pi
    kx, ky, kz = np.meshgrid(k_1d, k_1d, k_1d, indexing='ij')
    k_mag = np.sqrt(kx ** 2 + ky ** 2 + kz ** 2)

    k_mag_flat = k_mag.flatten()
    power_flat = power_3d.flatten()
    valid = k_mag_flat > 0
    k_mag_flat = k_mag_flat[valid]
    power_flat = power_flat[valid]

    k_min = 2.0 * np.pi / domain_size
    k_max = np.pi * N / domain_size
    bins = np.logspace(np.log10(k_min), np.log10(k_max), N // 2)

    hist_power, bin_edges = np.histogram(k_mag_flat, bins=bins, weights=power_flat)
    hist_counts, _ = np.histogram(k_mag_flat, bins=bins)

    p_k = np.zeros_like(hist_power)
    mask = hist_counts > 0
    p_k[mask] = hist_power[mask] / hist_counts[mask]
    k_centers = (bin_edges[:-1] + bin_edges[1:]) / 2.0

    return k_centers[mask], p_k[mask]


def compute_max_kdtree_density(p_x, p_y, p_z, p_mass, box_size, k=32):
    """Calculates the maximum comoving density of particles using a KD-Tree nearest-neighbor search."""
    if len(p_x) == 0:
        return 0.0
    points = np.vstack((p_x, p_y, p_z)).T
    tree = cKDTree(points, boxsize=box_size)
    k_nn = min(k, len(p_x))
    dists, _ = tree.query(points, k=k_nn, workers=-1)

    r_comoving = np.maximum(dists[:, -1], 1e-6)
    vol_comoving = (4.0 / 3.0) * np.pi * (r_comoving ** 3)
    rho_comoving = (k_nn * p_mass[0]) / vol_comoving

    return np.max(rho_comoving)


def compute_kdtree_density_array(p_x, p_y, p_z, p_mass, box_size, k=32):
    """Calculates the comoving density of all particles using a KD-Tree nearest-neighbor search."""
    if len(p_x) == 0:
        return np.array([])
    points = np.vstack((p_x, p_y, p_z)).T
    tree = cKDTree(points, boxsize=box_size)
    k_nn = min(k, len(p_x))
    dists, _ = tree.query(points, k=k_nn, workers=-1)

    r_comoving = np.maximum(dists[:, -1], 1e-6)
    vol_comoving = (4.0 / 3.0) * np.pi * (r_comoving ** 3)
    rho_comoving = (k_nn * p_mass[0]) / vol_comoving
    return rho_comoving


def get_temperature(f):
    """Extracts or calculates temperature in Kelvin."""
    if 'Gas/temperature' in f:
        return f['Gas/temperature'][:]

    pressure = f['Gas/pressure'][:]
    density = f['Gas/density'][:]
    gamma = f['Config'].attrs.get('gamma', 5.0 / 3.0)
    factor_u_to_t = f['Units'].attrs['factor_u_to_t']
    a = f['Header'].attrs['scale_factor']

    u_code = pressure / (density * (gamma - 1.0))
    return u_code * factor_u_to_t * (a ** 2)


def concat_nonempty(arrays):
    """Safely concatenates a sequence of 1D numpy arrays, ignoring empty ones."""
    valid = [arr for arr in arrays if len(arr) > 0]
    return np.concatenate(valid) if valid else np.array([])


def generate_dashboard(snapshot_dir, pair_dir=None):
    files = sorted(glob.glob(os.path.join(snapshot_dir, "snapshot_*.hdf5")))
    if not files:
        print(f"Error: No HDF5 snapshots found in {snapshot_dir}")
        return

    print(f"Processing {len(files)} snapshots for diagnostics...")

    # Pre-calculate Global Simulation Config & Units (from the last snapshot)
    with h5py.File(files[-1], 'r') as f:
        config = f['Config'].attrs
        units = f['Units'].attrs

        domain_size = config.get('domain_size', 1.0)
        mesh_size = config.get('mesh_size_1d', 32)
        init_gas_1d = int(config.get('num_gas_particles_1d', 0))
        has_hydro = (init_gas_1d > 0)
        hubble = config.get('hubble_h', 0.7)
        h_val = hubble / 100.0 if hubble > 10.0 else hubble
        box_size_mpc = config.get('box_size_mpc', 1.0)
        box_h_mpc = box_size_mpc * h_val

        omega_m = config.get('omega_m', 1.0)
        omega_b = config.get('omega_baryon', 0.04)
        omega_l = config.get('omega_lambda', 0.0)
        gamma = config.get('gamma', 5.0 / 3.0)
        mu = config.get('primordial_mu', 0.6)
        prim_index = config.get('spectral_index', 0.96)
        sigma_8 = float(config.get('sigma_8', 0.81))

        u_density_cgs = units.get('unit_density_in_cgs', 1.0)
        u_mass_msun = units.get('unit_mass_in_msun', 1.0)
        u_energy_cgs = units.get('unit_velocity_in_cgs', 1.0) ** 2 * (u_mass_msun * 1.98847e33)
        u_time_gyr = units.get('unit_time_in_gyr', 1.0)

    # Time series lists
    scale_factors, times_gyr, dm_variances, dm_scale_factors = [], [], [], []
    p999_gas_densities, max_gas_densities, max_dm_densities = [], [], []
    p999_temperatures, max_temperatures = [], []
    rho_densest_cell, gas_temp_densest_cell, thermal_timescale_densest = [], [], []
    h_densest_particle, n_enc_densest_particle = [], []
    dt_hydro = []

    # Energy & Baryon Conversion Arrays
    kin_energies, therm_energies, rad_energies, heat_energies, switch_energies = [], [], [], [], []
    sn_energies = []
    fractional_errors = []
    ke_dm_list, fractional_errors_dm = [], []
    ke_stars_list = []
    cold_gas_fracs, star_mass_fracs, star_mass_code_list = [], [], []
    star_init_mass_fracs, star_init_mass_code_list, returned_mass_fracs = [], [], []
    final_gas_mass_ratio = (1.0, 1.0)
    mean_gas_z_solar, cold_gas_z_solar = [], []
    exploded_star_counts = []

    pdf_data, pk_data = {}, {}
    target_indices = [0, len(files) // 2, len(files) - 1]
    initial_e_code = None
    initial_e_dm = None
    num_dm_particles_total = 0
    num_gas_particles = 0
    num_star_particles = 0

    for i, f_path in enumerate(files):
        sys.stdout.write(f"\rProcessing snapshot {i+1}/{len(files)} [{(i + 1) / len(files) * 100:.1f}%]")
        sys.stdout.flush()

        with h5py.File(f_path, 'r') as f:
            header = f['Header'].attrs
            a = header['scale_factor']
            scale_factors.append(a)
            times_gyr.append(header.get('simulation_time', 0.0) * u_time_gyr)
            dt_hydro.append(header['dt_hydro'])

            energy_conv = u_energy_cgs * (a ** 2)

            # DM Particles
            p_x = f['DM/position_x'][:] * box_h_mpc
            p_y = f['DM/position_y'][:] * box_h_mpc
            p_z = f['DM/position_z'][:] * box_h_mpc
            p_mass = f['DM/mass'][:]
            num_dm_particles = len(p_mass)
            num_dm_particles_total = num_dm_particles

            if num_dm_particles > 0:
                p_vx = f['DM/velocity_x'][:]
                p_vy = f['DM/velocity_y'][:]
                p_vz = f['DM/velocity_z'][:]

                ke_dm_code = np.sum(0.5 * p_mass * (p_vx ** 2 + p_vy ** 2 + p_vz ** 2))
                ke_dm_list.append(ke_dm_code * energy_conv)

                w_grav_dm = f['DM'].attrs.get('cumulative_gravitational_work', 0.0)
                w_exp_dm = f['DM'].attrs.get('cumulative_expansion_work', 0.0)

                if initial_e_dm is None:
                    initial_e_dm = ke_dm_code

                delta_e_dm = ke_dm_code - initial_e_dm
                abs_err_dm = delta_e_dm - w_grav_dm + w_exp_dm
                fractional_errors_dm.append(abs_err_dm / abs(initial_e_dm) if initial_e_dm != 0 else 0.0)

                dm_part_mesh_size = int(np.round(num_dm_particles ** (1.0 / 3.0)))
                dm_variances.append(compute_cic_variance(p_x, p_y, p_z, p_mass, box_h_mpc, dm_part_mesh_size))

                dm_phys_conv = (u_density_cgs / a ** 3) / M_P_CGS
                if 'DM/density' in f:
                    max_rho_comoving = np.max(f['DM/density'][:])
                    max_dm_densities.append(max_rho_comoving * dm_phys_conv)
                    dm_scale_factors.append(a)
                elif i % 8 == 0:
                    # Fallback: divide by (domain_size / box_h_mpc)^3 to match code density units
                    max_rho_comoving = compute_max_kdtree_density(
                        p_x / box_h_mpc * domain_size,
                        p_y / box_h_mpc * domain_size,
                        p_z / box_h_mpc * domain_size,
                        p_mass, domain_size, k=32
                    )
                    max_dm_densities.append(max_rho_comoving * dm_phys_conv)
                    dm_scale_factors.append(a)

            # Star Particles
            if 'Stars' in f:
                s_x = f['Stars/position_x'][:] * box_h_mpc
                s_y = f['Stars/position_y'][:] * box_h_mpc
                s_z = f['Stars/position_z'][:] * box_h_mpc
                s_mass = f['Stars/mass'][:]
                s_init_mass = f['Stars/initial_mass'][:] if 'Stars/initial_mass' in f else s_mass
                s_vx = f['Stars/velocity_x'][:]
                s_vy = f['Stars/velocity_y'][:]
                s_vz = f['Stars/velocity_z'][:]
                num_star_particles = len(s_mass)
                star_mass_total = np.sum(s_mass)
                star_init_mass_total = np.sum(s_init_mass)
                ke_stars_code = np.sum(0.5 * s_mass * (s_vx ** 2 + s_vy ** 2 + s_vz ** 2))
                num_exploded = int(np.sum(f['Stars/has_exploded'][:] > 0)) if 'Stars/has_exploded' in f else 0
            else:
                s_x = s_y = s_z = s_mass = np.array([])
                num_star_particles = 0
                star_mass_total = 0.0
                star_init_mass_total = 0.0
                ke_stars_code = 0.0
                num_exploded = 0

            ke_stars_list.append(ke_stars_code * energy_conv)
            star_mass_code_list.append(star_mass_total)
            star_init_mass_code_list.append(star_init_mass_total)
            returned_mass_fracs.append(
                (1.0 - star_mass_total / star_init_mass_total) if star_init_mass_total > 0.0 else 0.0
            )
            exploded_star_counts.append(num_exploded)

            # Total Power Spectrum (DM + Gas + Stars)
            if has_hydro and 'Gas' in f:
                gx = f['Gas/position_x'][:] * box_h_mpc
                gy = f['Gas/position_y'][:] * box_h_mpc
                gz = f['Gas/position_z'][:] * box_h_mpc
                gm = f['Gas/mass'][:]
            else:
                gx = gy = gz = gm = np.array([])

            tot_px = concat_nonempty([p_x, gx, s_x])
            tot_py = concat_nonempty([p_y, gy, s_y])
            tot_pz = concat_nonempty([p_z, gz, s_z])
            tot_pmass = concat_nonempty([p_mass, gm, s_mass])

            tot_part_mesh_size = int(np.round(len(p_mass) ** (1.0 / 3.0))) if len(p_mass) > 0 else 0

            if i in target_indices:
                k_bins, pk = compute_power_spectrum(tot_px, tot_py, tot_pz, tot_pmass, box_h_mpc, mesh_size, tot_part_mesh_size, gas_rho=None)
                pk_data[a] = (k_bins, pk)

                if not has_hydro and num_dm_particles > 0:
                    if 'DM/density' in f:
                        dm_densities = f['DM/density'][:]
                        mean_dm_density = np.sum(p_mass) / (domain_size ** 3)
                    else:
                        dm_densities = compute_kdtree_density_array(p_x, p_y, p_z, p_mass, box_h_mpc, k=32)
                        mean_dm_density = np.sum(p_mass) / (box_h_mpc ** 3)

                    if mean_dm_density > 0:
                        dm_overdensity = dm_densities / mean_dm_density
                        safe_od = np.maximum(dm_overdensity, 1e-10)
                        hist, edges = np.histogram(np.log10(np.maximum(dm_overdensity, 1e-5)), bins=100, range=(-2, 5))
                        pdf_data[a] = (hist / np.sum(hist), edges, np.var(safe_od))

            # Gas Stats
            if has_hydro and 'Gas' in f:
                rho = f['Gas/density'][:]
                temp = get_temperature(f)
                n_H_conv = (u_density_cgs / a ** 3 * X_H) / M_P_CGS

                vx, vy, vz = f['Gas/velocity_x'][:], f['Gas/velocity_y'][:], f['Gas/velocity_z'][:]
                u_int = f['Gas/internal_energy'][:]
                gas_mass = f['Gas/mass'][:]
                metallicity = f['Gas/metal_fraction'][:]
                num_gas_particles = len(gas_mass)

                ke_array = 0.5 * gas_mass * (vx ** 2 + vy ** 2 + vz ** 2)

                kin_energies.append(np.sum(ke_array) * energy_conv)
                therm_energies.append(np.sum(gas_mass * u_int) * energy_conv)
                current_e_code = np.sum(ke_array) + np.sum(gas_mass * u_int)

                closest_idx = np.argmax(rho)
                rho_densest_cell.append(rho[closest_idx] * n_H_conv)
                gas_temp_densest_cell.append(temp[closest_idx])
                thermal_timescale_densest.append(np.nan)

                total_baryon_mass = np.sum(gas_mass) + star_mass_total
                mean_rho = total_baryon_mass / (domain_size ** 3)

                # Safely extract h and N_enc (with fallbacks)
                h_array = f['Gas/smoothing_length'][:] if 'Gas/smoothing_length' in f else f['Gas/h'][:]
                if 'Gas/n_enc_final' in f:
                    n_array = f['Gas/n_enc_final'][:]
                elif 'Gas/num_neighbors' in f:
                    n_array = f['Gas/num_neighbors'][:]
                else:
                    n_array = (4.0 / 3.0) * np.pi * (h_array ** 3) * (rho / gas_mass)

                h_densest_particle.append(h_array[closest_idx])
                n_enc_densest_particle.append(n_array[closest_idx])

                switch_energy_code = f['Gas'].attrs.get('cumulative_entropy_switch_energy', 0.0)
                switch_energies.append(switch_energy_code)

                p999_gas_densities.append(np.percentile(rho, 99.9) * n_H_conv)
                max_gas_densities.append(np.max(rho) * n_H_conv)
                p999_temperatures.append(np.percentile(temp, 99.9))
                max_temperatures.append(np.max(temp))

                rad_energy_code = f['Gas'].attrs.get('cumulative_radiated_energy', 0.0)
                rad_energies.append(rad_energy_code * energy_conv)
                heat_energy_code = f['Gas'].attrs.get('cumulative_photoheating_energy', 0.0)
                heat_energies.append(heat_energy_code * energy_conv)
                
                sn_energy_code = f['Gas'].attrs.get('cumulative_sn_feedback_energy', 0.0)
                sn_energies.append(sn_energy_code * energy_conv)

                if initial_e_code is None:
                    initial_e_code = current_e_code

                w_grav_code = f['Gas'].attrs.get('cumulative_gravitational_work', 0.0)
                w_exp_code = f['Gas'].attrs.get('cumulative_expansion_work', 0.0)
                sf_ke_code = f['Gas'].attrs.get('cumulative_sf_ke_transfer', 0.0)
                sf_th_code = f['Gas'].attrs.get('cumulative_sf_thermal_loss', 0.0)

                delta_e_code = current_e_code - initial_e_code
                absolute_error_code = (
                    delta_e_code - w_grav_code + w_exp_code
                    + rad_energy_code - heat_energy_code
                    - sf_ke_code + sf_th_code - sn_energy_code
                )
                fractional_errors.append(absolute_error_code / abs(initial_e_code) if initial_e_code != 0 else 0.0)

                overdensity = rho / mean_rho
                cold_dense_mask = (temp < 10000.0) & (overdensity > 100.0)
                total_gas_mass = np.sum(gas_mass)
                mean_gas_z_solar.append(
                    (np.sum(gas_mass * metallicity) / total_gas_mass) / Z_SOLAR
                    if total_gas_mass > 0 else 0.0
                )

                cold_gas_mass = np.sum(gas_mass[cold_dense_mask])
                cold_gas_z_solar.append(
                    (np.sum(gas_mass[cold_dense_mask] * metallicity[cold_dense_mask]) / cold_gas_mass) / Z_SOLAR
                    if cold_gas_mass > 0 else 0.0
                )
                
                if total_baryon_mass > 0:
                    cold_gas_fracs.append(np.sum(gas_mass[cold_dense_mask]) / total_baryon_mass)
                    star_mass_fracs.append(star_mass_total / total_baryon_mass)
                    star_init_mass_fracs.append(star_init_mass_total / total_baryon_mass)
                else:
                    cold_gas_fracs.append(0.0)
                    star_mass_fracs.append(0.0)
                    star_init_mass_fracs.append(0.0)
                    
                if i == len(files) - 1 and num_gas_particles > 0 and init_gas_1d > 0:
                    m_gas_0 = total_baryon_mass / (init_gas_1d ** 3)
                    final_gas_mass_ratio = (np.min(gas_mass) / m_gas_0, np.max(gas_mass) / m_gas_0)

                if i in target_indices:
                    safe_od = np.maximum(overdensity, 1e-10)
                    hist, edges = np.histogram(np.log10(np.maximum(overdensity, 1e-5)), bins=100, range=(-2, 5))
                    pdf_data[a] = (hist / np.sum(hist), edges, np.var(safe_od))

    # Compute Cosmic Star Formation Rate Density [M_sun yr^-1 Mpc^-3]
    # Centered sliding window over `sfrd_window` snapshots to reduce Poisson noise
    sfrd_window = 14  # Increase for smoother curves; 1 = unsmoothed
    half_w = max(1, sfrd_window // 2)
    sfrd_list = []
    box_vol_mpc3 = box_size_mpc ** 3
    n_snaps = len(times_gyr)

    for idx in range(n_snaps):
        i_start = max(0, idx - half_w)
        i_end = min(n_snaps - 1, idx + half_w)
        if i_end <= i_start:
            sfrd_list.append(0.0)
            continue

        dt_yr = (times_gyr[i_end] - times_gyr[i_start]) * 1e9
        dm_star_msun = max(0.0, (star_init_mass_code_list[i_end] - star_init_mass_code_list[i_start]) * u_mass_msun)
        if dt_yr > 0.0 and box_vol_mpc3 > 0.0:
            sfrd_list.append(dm_star_msun / (dt_yr * box_vol_mpc3))
        else:
            sfrd_list.append(0.0)

    # Process Paired Simulation P(k) if provided
    if pair_dir:
        print(f"\nExtracting paired P(k) from {pair_dir} for variance suppression...")
        pair_files = sorted(glob.glob(os.path.join(pair_dir, "snapshot_*.hdf5")))
        if pair_files:
            pair_target_indices = [0, len(pair_files) // 2, len(pair_files) - 1]
            pk_data_pair = {}
            for i in pair_target_indices:
                with h5py.File(pair_files[i], 'r') as f:
                    a_pair = f['Header'].attrs['scale_factor']

                    p_x = f['DM/position_x'][:] * box_h_mpc
                    p_y = f['DM/position_y'][:] * box_h_mpc
                    p_z = f['DM/position_z'][:] * box_h_mpc
                    p_mass = f['DM/mass'][:]

                    if 'Gas' in f:
                        gx = f['Gas/position_x'][:] * box_h_mpc
                        gy = f['Gas/position_y'][:] * box_h_mpc
                        gz = f['Gas/position_z'][:] * box_h_mpc
                        gm = f['Gas/mass'][:]
                    else:
                        gx = gy = gz = gm = np.array([])

                    if 'Stars' in f:
                        sx = f['Stars/position_x'][:] * box_h_mpc
                        sy = f['Stars/position_y'][:] * box_h_mpc
                        sz = f['Stars/position_z'][:] * box_h_mpc
                        sm = f['Stars/mass'][:]
                    else:
                        sx = sy = sz = sm = np.array([])

                    tot_px = concat_nonempty([p_x, gx, sx])
                    tot_py = concat_nonempty([p_y, gy, sy])
                    tot_pz = concat_nonempty([p_z, gz, sz])
                    tot_pmass = concat_nonempty([p_mass, gm, sm])

                    tot_part_mesh_size = int(np.round(len(p_mass) ** (1.0 / 3.0))) if len(p_mass) > 0 else 0
                    k_bins_p, pk_p = compute_power_spectrum(tot_px, tot_py, tot_pz, tot_pmass, box_h_mpc, mesh_size, tot_part_mesh_size, gas_rho=None)
                    pk_data_pair[a_pair] = (k_bins_p, pk_p)

            for a_val in list(pk_data.keys()):
                closest_a = min(pk_data_pair.keys(), key=lambda x: abs(x - a_val))
                if abs(closest_a - a_val) < 0.05:
                    k_bins_primary, pk_primary = pk_data[a_val]
                    _, pk_paired = pk_data_pair[closest_a]
                    pk_data[a_val] = (k_bins_primary, (pk_primary + pk_paired) / 2.0)

    print("\nData extraction complete. Generating plots...")

    # Last snapshot phase data
    if has_hydro:
        with h5py.File(files[-1], 'r') as f:
            final_rho = f['Gas/density'][:]
            final_temp = get_temperature(f)
            final_mass = f['Gas/mass'][:]
            final_star_mass = np.sum(f['Stars/mass'][:]) if 'Stars' in f else 0.0
            mean_rho = (np.sum(final_mass) + final_star_mass) / (domain_size ** 3)
            weights = final_mass.flatten()

            x_data = (final_rho / mean_rho).flatten()
            y_data = final_temp.flatten()

    # Plotting Grid Setup
    fig, axs = plt.subplots(3, 3, figsize=(18, 14))
    fig.canvas.manager.set_window_title(f"Dashboard: {os.path.basename(os.path.normpath(snapshot_dir))}")

    # Matter Power Spectrum
    if pk_data:
        try:
            ns = float(prim_index) if isinstance(prim_index, (float, int)) else 0.96
            all_k_bins = np.concatenate([k_bins for _, (k_bins, _) in pk_data.items()])
            camb_theory = get_camb_pk(omega_m, omega_b, hubble, ns, sigma_8, list(pk_data.keys()),
                                      k_min=np.min(all_k_bins), k_max=np.max(all_k_bins))
        except Exception:
            camb_theory = None

        colors = ['blue', 'green', 'red']
        for idx, (a_val, (k_bins, pk)) in enumerate(pk_data.items()):
            c = colors[idx % len(colors)]
            label_prefix = "Paired Avg" if pair_dir else "Sim"
            axs[0, 0].plot(k_bins, pk, lw=2, color=c, label=f'{label_prefix} a={a_val:.2f}')
            if camb_theory and a_val in camb_theory:
                theory_k, theory_pk = camb_theory[a_val]
                axs[0, 0].plot(theory_k, theory_pk, lw=1, linestyle='--', color=c, alpha=0.7, label=f'Theory a={a_val:.2f}')

        title_suffix = " (Variance Suppressed)" if pair_dir else ""
        axs[0, 0].set(xscale='log', yscale='log', xlabel=r'k [$h$ Mpc$^{-1}$]', ylabel=r'$P(k)$ [($h^{-1}$ Mpc)$^3$]', title=f'Matter Power Spectrum{title_suffix}')
        axs[0, 0].legend(fontsize=8)

    # Density PDF
    if pdf_data:
        colors = ['blue', 'green', 'red']
        for idx, (a_val, (hist, edges, sigma2)) in enumerate(pdf_data.items()):
            c = colors[idx % len(colors)]
            centers = (edges[:-1] + edges[1:]) / 2

            base_mask = hist > 1e-5
            mask_hist = base_mask.copy()
            mask_hist[:-1] |= base_mask[1:]
            mask_hist[1:] |= base_mask[:-1]
            axs[0, 1].plot(centers[mask_hist], hist[mask_hist], lw=2, color=c, label=f'Sim a={a_val:.2f}')

        x_label = r'$\log_{10}$ Gas Overdensity ($\rho/\bar{\rho}$)' if has_hydro else r'$\log_{10}$ DM Overdensity ($\rho/\bar{\rho}$)'
        axs[0, 1].set(yscale='log', xlabel=x_label, ylabel='Volume Fraction', title='1-Point Volume-Weighted Density PDF')
        axs[0, 1].set_ylim(bottom=1e-5, top=1.5)
        axs[0, 1].legend(fontsize=8)

    # Cosmic Expansion History
    line_a = axs[0, 2].plot(times_gyr, scale_factors, color='purple', lw=2, label='Scale factor')
    axs[0, 2].set(xlabel='Simulation Time [Gyr]', ylabel='Scale Factor (a)', title='Cosmic Expansion History', ylim=(0.0, None))
    lines = line_a
    if has_hydro and (any(z > 0.0 for z in mean_gas_z_solar) or any(z > 0.0 for z in cold_gas_z_solar)):
        ax_metallicity = axs[0, 2].twinx()
        line_z_glob = ax_metallicity.plot(
            times_gyr, mean_gas_z_solar, color='red', lw=2, label=r'Global Gas $\langle Z \rangle$'
        )
        line_z_cold = ax_metallicity.plot(
            times_gyr, cold_gas_z_solar, color='darkred', lw=2, linestyle='--', label=r'Cold Dense Gas $\langle Z \rangle$'
        )
        ax_metallicity.set(yscale='log', ylabel=r'Mean Metallicity [$Z / Z_\odot$]', ylim=(1e-4, 1e1))
        lines = line_a + line_z_glob + line_z_cold
    labels = [line.get_label() for line in lines]
    axs[0, 2].legend(lines, labels, loc='best')

    # Global Energy Inventory
    if kin_energies or ke_dm_list:
        if kin_energies:
            axs[1, 0].plot(scale_factors, kin_energies, color='green', lw=2, label='Gas Kinetic')
            axs[1, 0].plot(scale_factors, therm_energies, color='orange', lw=2, label='Gas Thermal')
            axs[1, 0].plot(scale_factors, rad_energies, color='blue', lw=2, linestyle=':', label='Gas Radiated')
            axs[1, 0].plot(scale_factors, heat_energies, color='red', lw=2, linestyle=':', label='Gas Heated')

        if ke_dm_list:
            axs[1, 0].plot(scale_factors, ke_dm_list, color='darkblue', lw=2, linestyle='-', label='DM Kinetic')

        if any(k > 0.0 for k in ke_stars_list):
            axs[1, 0].plot(scale_factors, ke_stars_list, color='goldenrod', lw=2, linestyle='-', label='Star Kinetic')

        axs[1, 0].set(yscale='log', xlabel='Scale Factor (a)', ylabel='Energy Components [Ergs]', title='Energy Inventory & Conservation')

        ax_err = axs[1, 0].twinx()
        all_errs = []
        if fractional_errors:
            ax_err.plot(scale_factors, fractional_errors, color='black', lw=1.5, linestyle='--', label='Gas Frac Error')
            all_errs.extend(fractional_errors)
        if fractional_errors_dm:
            ax_err.plot(scale_factors, fractional_errors_dm, color='purple', lw=1.5, linestyle='-.', label='DM Frac Error')
            all_errs.extend(fractional_errors_dm)

        if switch_energies:
            switch_arr = np.array(switch_energies)
            switch_frac = switch_arr / abs(initial_e_code) if initial_e_code != 0 else np.zeros_like(switch_arr)
            ax_err.plot(scale_factors, switch_frac, color='magenta', lw=1.5, linestyle=':', label='Energy Switch Drift')
            all_errs.extend(switch_frac)

        if all_errs:
            max_err = max(1e-4, np.max(np.abs(all_errs)) * 1.5)
            ax_err.set_ylim(-max_err, max_err)
        ax_err.set_ylabel(r'Fractional Error ($\Delta E / E_0$)', color='black')
        ax_err.axhline(0, color='gray', linestyle='-', linewidth=0.5)
        
        if any(e > 0.0 for e in sn_energies):
            axs[1, 0].plot(scale_factors, sn_energies, color='crimson', lw=2, linestyle=':', label='SN Feedback')

        lines_1, labels_1 = axs[1, 0].get_legend_handles_labels()
        lines_2, labels_2 = ax_err.get_legend_handles_labels()
        axs[1, 0].legend(lines_1 + lines_2, labels_1 + labels_2, loc='center right', fontsize=8)
    else:
        axs[1, 0].text(0.5, 0.5, 'No Energy Data', ha='center', va='center')

    # Extreme States
    if p999_gas_densities or max_dm_densities:
        if p999_gas_densities:
            axs[1, 1].plot(scale_factors, max_gas_densities, color='blue', lw=2, label='Max Gas Dens')
            axs[1, 1].fill_between(scale_factors, p999_gas_densities, max_gas_densities, color='blue', alpha=0.2)

        if len(max_dm_densities) > 0:
            axs[1, 1].plot(dm_scale_factors, max_dm_densities, color='black', lw=1.5, linestyle='--', alpha=0.8, label='Max DM Dens')

        axs[1, 1].set(yscale='log', xlabel='Scale Factor (a)', ylabel=r'Physical Density [$m_p$ cm$^{-3}$]')
        axs[1, 1].tick_params(axis='y', labelcolor='black')

        lines_left, labels_left = axs[1, 1].get_legend_handles_labels()

        if p999_temperatures:
            ax_temp = axs[1, 1].twinx()
            ax_temp.plot(scale_factors, max_temperatures, color='red', lw=2, label='Max Temp')
            ax_temp.fill_between(scale_factors, p999_temperatures, max_temperatures, color='red', alpha=0.2)
            ax_temp.set(yscale='log', ylabel='Temperature [K]')
            ax_temp.tick_params(axis='y', labelcolor='red')
            lines_temp, labels_temp = ax_temp.get_legend_handles_labels()
            lines_left += lines_temp
            labels_left += labels_temp

        axs[1, 1].legend(lines_left, labels_left, loc='upper left', fontsize=8)
        title = 'Extreme States (Gas vs DM)' if (p999_gas_densities and max_dm_densities) else ('Extreme States (Gas)' if p999_gas_densities else 'Extreme States (DM)')
        axs[1, 1].set_title(title)
    else:
        axs[1, 1].text(0.5, 0.5, 'No Extreme States Data', ha='center', va='center')

    # Densest Cell Evolution
    if has_hydro:
        axs[1, 2].plot(scale_factors, rho_densest_cell, color='blue', lw=2, label='Density')
        axs[1, 2].set(yscale='log', xlabel='Scale Factor (a)', ylabel=r'Physical Density [$m_p$ cm$^{-3}$]')
        axs[1, 2].tick_params(axis='y', labelcolor='blue')

        ax_h = axs[1, 2].twinx()
        ax_h.plot(scale_factors, h_densest_particle, color='red', lw=2, label='h')
        ax_h.set(yscale='log', ylabel='Smoothing Length [Code Units]')
        ax_h.tick_params(axis='y', labelcolor='red')

        ax_n = axs[1, 2].twinx()
        ax_n.spines['right'].set_position(('outward', 50))
        ax_n.plot(scale_factors, n_enc_densest_particle, color='green', lw=2, label=r'$N_{enc}$')
        ax_n.set(ylabel='Enclosed Neighbors')
        ax_n.tick_params(axis='y', labelcolor='green')

        lines_left, labels_left = axs[1, 2].get_legend_handles_labels()
        lines_h, labels_h = ax_h.get_legend_handles_labels()
        lines_n, labels_n = ax_n.get_legend_handles_labels()

        axs[1, 2].legend(lines_left + lines_h + lines_n, labels_left + labels_h + labels_n, loc='upper left', fontsize=8)
        axs[1, 2].set_title('Densest Particle Evolution (MFM)')
    else:
        axs[1, 2].text(0.5, 0.5, 'Graph Disabled', ha='center', va='center')

    # Baryon Conversion & Star Formation Rate Density
    vline_sf = None
    if cold_gas_fracs:
        axs[2, 1].plot(scale_factors, cold_gas_fracs, color='teal', lw=2, label=r'Cold Gas ($T<10^4$ K, $\delta>100$)')
        if any(f > 0.0 for f in star_mass_fracs):
            axs[2, 1].plot(scale_factors, star_mass_fracs, color='goldenrod', lw=2, label='Stars')
            if any(r > 1e-4 for r in returned_mass_fracs):
                axs[2, 1].plot(scale_factors, star_init_mass_fracs, color='goldenrod', lw=1.2, linestyle=':', alpha=0.8, label='Stars (Formed)')
                axs[2, 1].fill_between(scale_factors, star_mass_fracs, star_init_mass_fracs, color='goldenrod', alpha=0.2, label='Returned Mass')

        axs[2, 1].set(xlabel='Scale Factor (a)', ylabel=r'Baryon Mass Fraction ($M / M_{\rm b}$)', title='Baryon Conversion & Star Formation')

        lines_sf, labels_sf = axs[2, 1].get_legend_handles_labels()
        if any(s > 0.0 for s in sfrd_list):
            ax_sfrd = axs[2, 1].twinx()
            ax_sfrd.plot(scale_factors, sfrd_list, color='crimson', lw=1.5, linestyle='--', label='SFRD')
            ax_sfrd.set(yscale='log', ylabel=r'SFRD [$M_\odot$ yr$^{-1}$ Mpc$^{-3}$]')
            ax_sfrd.tick_params(axis='y', labelcolor='crimson')
            lines_r, labels_r = ax_sfrd.get_legend_handles_labels()
            lines_sf += lines_r
            labels_sf += labels_r
        if any(c > 0 for c in exploded_star_counts):
            ax_sn = axs[2, 1].twinx()
            if any(s > 0.0 for s in sfrd_list):
                ax_sn.spines['right'].set_position(('outward', 55))
            ax_sn.plot(scale_factors, exploded_star_counts, color='darkorange', lw=1.5, linestyle='-.', label='Exploded Stars (SNII)')
            ax_sn.set(ylabel='Exploded Stars (Count)')
            ax_sn.tick_params(axis='y', labelcolor='darkorange')
            lines_sn, labels_sn = ax_sn.get_legend_handles_labels()
            lines_sf += lines_sn
            labels_sf += labels_sn
        
        axs[2, 1].legend(lines_sf, labels_sf, loc='upper left', fontsize=8)
        vline_sf = axs[2, 1].axvline(x=scale_factors[-1], color='gray', linestyle=':', lw=2, alpha=0.7)
    else:
        axs[2, 1].text(0.5, 0.5, 'Hydro Disabled', ha='center', va='center')

    # Phase Diagram
    if has_hydro and 'x_data' in locals():
        max_x = max(np.max(x_data), 1.01e-2)
        max_y = max(np.max(y_data), 10.1)
        x_bins = np.logspace(-2, np.log10(max_x), 100)
        y_bins = np.logspace(1, np.log10(max_y), 100)

        counts, _, _ = np.histogram2d(x_data, y_data, bins=[x_bins, y_bins], weights=weights)
        valid_counts = counts[counts > 0]

        if len(valid_counts) > 0:
            c_min, c_max = np.min(valid_counts), np.max(valid_counts)
            if c_min == c_max:
                c_min = c_max * 0.1
        else:
            c_min, c_max = 1e-10, 1.0

        h_plot = axs[2, 0].hist2d(x_data, y_data, bins=[x_bins, y_bins], weights=weights,
                                  norm=LogNorm(vmin=c_min, vmax=c_max), cmap='plasma')

        axs[2, 0].set(xscale='log', yscale='log', xlabel=r'Gas Overdensity ($\rho / \bar{\rho}_b$)', ylabel='Temperature [K]', title=f'Phase Diagram (a={scale_factors[-1]:.3f})')
        cb = fig.colorbar(h_plot[3], ax=axs[2, 0], label='Total Gas Mass (Code Units)')

        # Initialize vertical tracking lines on the other plots
        vline_energy = axs[1, 0].axvline(x=scale_factors[-1], color='gray', linestyle=':', lw=2, alpha=0.7)
        vline_extreme = axs[1, 1].axvline(x=scale_factors[-1], color='gray', linestyle=':', lw=2, alpha=0.7)

        # Interactive Slider Implementation
        if len(files) > 1:
            ax_slider = fig.add_axes([0.15, 0.015, 0.7, 0.02])
            snapshot_slider = Slider(
                ax=ax_slider,
                label='Snapshot',
                valmin=0,
                valmax=len(files) - 1,
                valinit=len(files) - 1,
                valfmt='%0.0f',
                valstep=1
            )

            def update_phase(val):
                idx = int(snapshot_slider.val)
                f_path = files[idx]
                current_a = scale_factors[idx]

                with h5py.File(f_path, 'r') as f:
                    if 'Gas/density' not in f:
                        return
                    rho_snap = f['Gas/density'][:]
                    temp_snap = get_temperature(f)

                    gas_mass_snap = f['Gas/mass'][:]
                    star_mass_snap = np.sum(f['Stars/mass'][:]) if 'Stars' in f else 0.0
                    mean_rho_snap = (np.sum(gas_mass_snap) + star_mass_snap) / (domain_size ** 3)
                    weights_snap = gas_mass_snap.flatten()

                    x_snap = (rho_snap / mean_rho_snap).flatten()
                    y_snap = temp_snap.flatten()

                # Dynamically calculate bins for the current snapshot
                max_x_snap = max(np.max(x_snap), 1.01e-2)
                max_y_snap = max(np.max(y_snap), 10.1)
                x_bins_snap = np.logspace(-2, np.log10(max_x_snap), 100)
                y_bins_snap = np.logspace(1, np.log10(max_y_snap), 100)

                axs[2, 0].clear()
                counts_snap, _, _ = np.histogram2d(x_snap, y_snap, bins=[x_bins_snap, y_bins_snap], weights=weights_snap)
                valid_counts_snap = counts_snap[counts_snap > 0]

                if len(valid_counts_snap) > 0:
                    c_min_snap, c_max_snap = np.min(valid_counts_snap), np.max(valid_counts_snap)
                    if c_min_snap == c_max_snap:
                        c_min_snap = c_max_snap * 0.1
                else:
                    c_min_snap, c_max_snap = 1e-10, 1.0

                h_new = axs[2, 0].hist2d(x_snap, y_snap, bins=[x_bins_snap, y_bins_snap], weights=weights_snap,
                                         norm=LogNorm(vmin=c_min_snap, vmax=c_max_snap), cmap='plasma')

                axs[2, 0].set(xscale='log', yscale='log', xlabel=r'Gas Overdensity ($\rho / \bar{\rho}_b$)', ylabel='Temperature [K]', title=f'Phase Diagram (a={current_a:.3f})')
                cb.update_normal(h_new[3])

                # Update vertical lines
                vline_energy.set_xdata([current_a, current_a])
                vline_extreme.set_xdata([current_a, current_a])
                if vline_sf is not None:
                    vline_sf.set_xdata([current_a, current_a])

                fig.canvas.draw_idle()

            snapshot_slider.on_changed(update_phase)
            fig.snapshot_slider = snapshot_slider
    else:
        axs[2, 0].text(0.5, 0.5, 'Hydro Disabled', ha='center', va='center')

    # Info Card
    axs[2, 2].axis('off')
    n_dm_1d = str(int(np.cbrt(num_dm_particles_total))) + '³' if num_dm_particles_total > 0 else '0³'
    final_star_pct = (star_mass_fracs[-1] * 100.0) if star_mass_fracs else 0.0
    final_ret_pct = (returned_mass_fracs[-1] * 100.0) if returned_mass_fracs else 0.0

    info_text = (
        f"SIMULATION: {os.path.basename(os.path.normpath(snapshot_dir))}\n\n"
        f"{'Box Size':<14}: {str(box_size_mpc) + ' Mpc'}\n"
        f"{'Grid':<14}: {str(mesh_size) + '³'}\n"
        f"{'DM particles':<14}: {n_dm_1d} ({num_dm_particles_total})\n"
        f"{'Gas particles':<14}: {num_gas_particles} (init {init_gas_1d}³)\n"
        f"{'Gas mass':<14}: {final_gas_mass_ratio[0]:.2f}–{final_gas_mass_ratio[1]:.2f}x m_0\n"
        f"{'Star particles':<14}: {num_star_particles} ({final_star_pct:.1f}% M_b, {final_ret_pct:.1f}% ret.)\n\n"
        f"Cosmology & Physics:\n"
        f"  {'Ω_m':<3}: {omega_m:<8} | {'Hubble (h)':<12}: {h_val:.2f}\n"
        f"  {'Ω_b':<3}: {omega_b:<8} | {'Gamma (γ)':<12}: {gamma:.3f}\n"
        f"  {'Ω_Λ':<3}: {omega_l:<8} | {'Primord. μ':<12}: {mu:.2f}\n"
        f"  {'':<3}  {'':<8} | {'Prim. Index':<12}: {prim_index:.2f}"
    )

    axs[2, 2].text(0.5, 0.5, info_text, fontsize=11, color='black', va='center', ha='center', multialignment='left',
                   bbox=dict(boxstyle='round,pad=1.0', facecolor='#f8f9fa', alpha=1.0, edgecolor='#cccccc'), family='monospace')

    bottom_pad = 0.06 if (has_hydro and len(files) > 1) else 0.01
    plt.tight_layout(rect=[0, bottom_pad, 1, 0.99], h_pad=2.2, w_pad=2.0)
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate a cosmological simulation dashboard from HDF5 snapshots.")
    parser.add_argument("path", type=str, help="Path to the simulation directory")
    parser.add_argument("-p", "--pair", type=str, default=None, help="Path to a paired simulation directory")
    parser.add_argument("-l", "--latest", action="store_true", help="Automatically find the most recent in directory")

    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(1)

    args = parser.parse_args()
    target_dir = args.path

    if args.latest:
        search_pattern = os.path.join(target_dir, "cosmological_*")
        runs = sorted(glob.glob(search_pattern))
        if runs:
            target_dir = runs[-1]
            print(f"Auto-selected latest run: {target_dir}")
        else:
            print(f"Error: No run directories found in '{args.path}'")
            sys.exit(1)

    generate_dashboard(target_dir, pair_dir=args.pair)
