import sys
import os
import glob
import h5py
import argparse
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

import vispy
vispy.use('PyQt5')  # Force the PyQt5 backend
from vispy import app, scene
from vispy.scene.visuals import Markers, Text
from vispy.io import write_png


GAS_TEMP_MIN_LOG = 3.5   # 10^3.5 K
GAS_TEMP_MAX_LOG = 7.0   # 10^7.0 K

# Balanced cosmological temperature ramp: bright enough in blue for additive blending
GAS_CMAP = LinearSegmentedColormap.from_list(
    'cosmo_temp',
    [
        (0.00, (0.10, 0.20, 0.70)),  # 10^3.5 K (cold filaments)
        (0.40, (0.60, 0.20, 0.60)),  # ~10^4.7 K (warm IGM)
        (0.70, (0.95, 0.30, 0.40)),  # ~10^6.0 K (WHIM / halo gas)
        (1.00, (1.00, 0.85, 0.20)),  # 10^7.0 K+ (hot clusters)
    ]
)


def compute_cic_density(p_x, p_y, p_z, p_mass, domain_size, mesh_size):
    """Cloud-in-Cell mass splatting to estimate density."""
    N = mesh_size
    grid = np.zeros((N, N, N), dtype=np.float32)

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


def get_species_density(f, species, pos_x, pos_y, pos_z, domain_size, mesh_size):
    """Reads <species>/density directly if present, otherwise estimates via CIC."""
    dens_key = f'{species}/density'
    if dens_key in f:
        return f[dens_key][:]
    mass_key = f'{species}/mass'
    mass = f[mass_key][:] if mass_key in f else np.ones_like(pos_x)
    grid = compute_cic_density(pos_x, pos_y, pos_z, mass, domain_size, mesh_size)
    ix = np.floor((pos_x / domain_size) * mesh_size).astype(int) % mesh_size
    iy = np.floor((pos_y / domain_size) * mesh_size).astype(int) % mesh_size
    iz = np.floor((pos_z / domain_size) * mesh_size).astype(int) % mesh_size
    return grid[ix, iy, iz]


def star_age_colors(age_norm):
    """Maps normalized stellar age [0=youngest, 1=oldest] to RGBA (blue-white -> white -> warm gold)."""
    n = len(age_norm)
    colors = np.empty((n, 4), dtype=np.float32)
    t = np.clip(age_norm, 0.0, 1.0)

    # Young (t=0): (0.60, 0.82, 1.00) -> Mid (t=0.5): (1.00, 0.98, 0.90) -> Old (t=1): (1.00, 0.72, 0.35)
    young = t < 0.5
    t1 = t[young] * 2.0
    colors[young, 0] = 0.60 + 0.40 * t1
    colors[young, 1] = 0.82 + 0.16 * t1
    colors[young, 2] = 1.00 - 0.10 * t1

    old = ~young
    t2 = (t[old] - 0.5) * 2.0
    colors[old, 0] = 1.00
    colors[old, 1] = 0.98 - 0.26 * t2
    colors[old, 2] = 0.90 - 0.55 * t2

    # Slightly brighter for young OB-dominated populations, softer for older populations
    colors[:, 3] = 0.85 - 0.30 * t
    return colors


class True3DViewer:
    def __init__(self, run_dir):
        self.run_dir = run_dir

        # Initial load and configuration parsing
        self.refresh_directory(initial=True)

        if self.num_frames == 0:
            print(f"Error: No snapshot files found in '{self.run_dir}'.")
            sys.exit(1)

        print(f"Loaded directory '{self.run_dir}' - Found {self.num_frames} frames.")

        self.current_frame = 0
        self.is_playing = False
        self.fixed_colormap = True

        self.setup_canvas()
        self.update_frame(0)

    def refresh_directory(self, initial=False):
        """Scans the directory for snapshot files."""
        try:
            search_pattern = os.path.join(self.run_dir, "snapshot_*.hdf5")
            self.snapshot_files = sorted(glob.glob(search_pattern))
            self.num_frames = len(self.snapshot_files)

            if initial and self.num_frames > 0:
                # Extract static simulation parameters from the first snapshot
                with h5py.File(self.snapshot_files[0], 'r', libver='latest', swmr=True) as f:
                    config_attr = f['Config'].attrs
                    self.domain_size = config_attr.get('domain_size', 1.0)
                    self.use_particle_hydro = True
                    self.has_hydro = True
                    mesh_size = config_attr.get('mesh_size_1d', 64)

                print("Reading the final snapshot to establish stable colormap bounds...")
                with h5py.File(self.snapshot_files[-1], 'r', libver='latest', swmr=True) as f:
                    # Pre-calculate Gas Temperature & Density Extents
                    if self.has_hydro and 'Gas' in f and len(f['Gas/position_x']) > 0:
                        if 'Gas/temperature' in f:
                            temp = f['Gas/temperature'][:]
                        else:
                            u_int = f['Gas/internal_energy'][:]
                            KB, M_H = 1.380649e-16, 1.6726219e-24
                            MU = f['Config'].attrs.get('primordial_mu', 1.22)
                            v_unit = f['Units'].attrs.get('unit_velocity_in_cgs', 1.0)
                            a = f['Header'].attrs.get('scale_factor', 1.0)
                            temp = u_int * (v_unit ** 2) * (MU * M_H / KB) * (a ** 2)

                        log_temp = np.log10(np.clip(temp, 10.0 ** GAS_TEMP_MIN_LOG, None))
                        self.global_t_min_log = GAS_TEMP_MIN_LOG
                        self.global_t_max_log = GAS_TEMP_MAX_LOG

                        g_x = f['Gas/position_x'][:]
                        g_y = f['Gas/position_y'][:]
                        g_z = f['Gas/position_z'][:]
                        g_dens = get_species_density(f, 'Gas', g_x, g_y, g_z, self.domain_size, mesh_size)
                        log_g_dens = np.log10(np.clip(g_dens, 1e-10, None))
                        self.global_gas_dens_min_log = float(np.percentile(log_g_dens, 5.0))
                        self.global_gas_dens_max_log = float(np.percentile(log_g_dens, 99.5))
                    else:
                        self.global_t_min_log, self.global_t_max_log = GAS_TEMP_MIN_LOG, 7.0
                        self.global_gas_dens_min_log, self.global_gas_dens_max_log = -5.0, 2.0

                    # Pre-calculate DM Density Extents
                    if 'DM/position_x' in f and len(f['DM/position_x']) > 0:
                        if 'DM/density' in f:
                            dm_dens = f['DM/density'][:]
                        else:
                            pos_x = f['DM/position_x'][:]
                            pos_y = f['DM/position_y'][:]
                            pos_z = f['DM/position_z'][:]
                            dm_dens = get_species_density(f, 'DM', pos_x, pos_y, pos_z, self.domain_size, mesh_size)

                        log_dm_dens = np.log10(np.clip(dm_dens, 1e-10, None))
                        self.global_dm_min_log = float(np.percentile(log_dm_dens, 10.0))
                        self.global_dm_max_log = float(np.percentile(log_dm_dens, 99.5))
                    else:
                        self.global_dm_min_log, self.global_dm_max_log = -10.0, 0.0

            if not initial:
                print(f"Refreshed: Now seeing {self.num_frames} snapshots.")

        except Exception as e:
            if initial:
                raise e
            else:
                print(f"Warning: Refresh failed ({e}). Try again.")

    def update_colorbar_labels(self, t_min_log, t_max_log):
        """Update the colorbar labels with current temperature range."""
        if hasattr(self, 'cbar_min'):
            self.cbar_min.text = f"10^{t_min_log:.1f} K"
            self.cbar_max.text = f"10^{t_max_log:.1f} K"

    def setup_with_colorbar(self):
        """Setup canvas with a separate colorbar widget."""
        self.grid = self.canvas.central_widget.add_grid()

        # Main 3D view (takes most space)
        self.view = self.grid.add_view(row=0, col=1, col_span=10)
        self.view.camera = scene.cameras.TurntableCamera(
            fov=45, elevation=20, azimuth=30, distance=self.domain_size * 2.5
        )
        self.view.camera.center = (self.domain_size / 2, self.domain_size / 2, self.domain_size / 2)

        # Colorbar view
        self.cbar_view = self.grid.add_view(row=0, col=0, col_span=1)
        self.cbar_view.camera = scene.cameras.PanZoomCamera(aspect=0.3, rect=(0, 0, 1, 1))

        # Create the colorbar visual
        n_colors = 256
        colors = GAS_CMAP(np.linspace(0.0, 1.0, n_colors))

        rect_height = 1.0 / n_colors
        for i in range(n_colors):
            scene.visuals.Rectangle(
                center=(0.5, i * rect_height + rect_height / 2),
                width=0.2,
                height=rect_height,
                color=colors[i],
                parent=self.cbar_view.scene
            )

        # Add labels
        self.cbar_min = Text("10^3.5 K", color='white', pos=(0.5, 0.0), anchor_x='center',
                             anchor_y='bottom', parent=self.cbar_view.scene, font_size=8)
        self.cbar_max = Text("10^7.0 K", color='white', pos=(0.5, 1.0), anchor_x='center',
                             anchor_y='top', parent=self.cbar_view.scene, font_size=8)

    def setup_canvas(self):
        self.canvas = scene.SceneCanvas(keys='interactive', size=(1000, 800), show=True,
                                        bgcolor='black', title="Cosmological Simulation Viewer")

        self.setup_with_colorbar()

        # Setup Dark Matter Particles (additive blending, subtle gravitational scaffolding)
        self.particles = Markers(parent=self.view.scene)
        self.particles.set_gl_state('additive', blend=True, depth_test=False)

        # Setup Gas Particles (additive blending, column-density projection feel)
        self.gas_particles = Markers(parent=self.view.scene)
        self.gas_particles.set_gl_state('additive', blend=True, depth_test=False)

        # Setup Star Particles (additive blending so galactic cores glow)
        self.star_particles = Markers(parent=self.view.scene)
        self.star_particles.set_gl_state('additive', blend=True, depth_test=False)

        # Setup HUD
        self.hud_text = Text(
            text='', color='white', pos=(20, 20), anchor_x='left', anchor_y='bottom',
            font_size=12, parent=self.canvas.scene
        )

        self.holding_right = False
        self.holding_left = False

        # Playback Timer & Events
        self.timer = app.Timer('auto', connect=self.on_timer, start=False)
        self.canvas.events.key_press.connect(self.on_key_press)
        self.canvas.events.key_release.connect(self.on_key_release)

        print("\n--- Controls ---")
        print("[Spacebar]     : Play / Pause")
        print("[Right Arrow]  : Next snapshot")
        print("[Left Arrow]   : Previous snapshot")
        print("[1] / [2] / [3]: Toggle DM / Gas / Stars visibility")
        print("[F5]           : Refresh folder to load new snapshots")
        print("[E]            : Export all frames as clean PNGs")
        print("[C]            : Toggle fixed / dynamic colormap")
        print("[Left Mouse]   : Rotate camera")
        print("[Scroll]       : Zoom in/out")
        print("[Shift + Left] : Pan camera")

    def update_frame(self, frame_idx):
        filepath = self.snapshot_files[frame_idx]

        with h5py.File(filepath, 'r', libver='latest', swmr=True) as f:
            header_attr = f['Header'].attrs
            config_attr = f['Config'].attrs
            units_attr = f['Units'].attrs

            # Pull dynamic telemetry from /Header
            sim_time = header_attr.get('simulation_time', 0.0)
            a = header_attr.get('scale_factor', 1.0)
            z = (1.0 / a) - 1.0 if a > 0 else 0.0

            unit_time_gyr = units_attr.get('unit_time_in_gyr', 1.0)
            unit_length_mpc = units_attr.get('unit_length_in_mpc', 1.0)

            # Calculate physical time and sizes
            time_gyr = sim_time * unit_time_gyr
            comoving_box_mpc = self.domain_size * unit_length_mpc
            physical_box_mpc = comoving_box_mpc * a
            N = config_attr.get('mesh_size_1d', 64)

            # Dark Matter (muted indigo-blue tint, low alpha driven by log density)
            if 'DM/position_x' in f and len(f['DM/position_x']) > 0:
                pos_x = f['DM/position_x'][:]
                pos_y = f['DM/position_y'][:]
                pos_z = f['DM/position_z'][:]
                positions = np.c_[pos_x, pos_y, pos_z]

                particle_densities = get_species_density(f, 'DM', pos_x, pos_y, pos_z, self.domain_size, N)
                log_dens = np.log10(np.clip(particle_densities, 1e-10, None))

                if self.fixed_colormap:
                    min_log = self.global_dm_min_log
                    max_log = self.global_dm_max_log
                else:
                    min_log = float(np.percentile(log_dens, 10.0))
                    max_log = float(np.percentile(log_dens, 99.5))

                colors = np.zeros((len(pos_x), 4), dtype=np.float32)
                colors[:, 0] = 0.30  # Muted indigo / slate-blue tint
                colors[:, 1] = 0.42
                colors[:, 2] = 0.78

                if max_log > min_log:
                    norm_dens = np.clip((log_dens - min_log) / (max_log - min_log), 0.0, 1.0)
                    colors[:, 3] = (norm_dens ** 1.5) * 0.2
                else:
                    colors[:, 3] = 0.02

                self.particles.set_data(positions, face_color=colors, edge_width=0, size=1.25)
            else:
                self.particles.set_data(np.zeros((0, 3), dtype=np.float32))

            # Gas (color -> log T with inferno; opacity -> log gas density)
            t_max = 0
            t_min_log, t_max_log = GAS_TEMP_MIN_LOG, 7.0

            if self.has_hydro and 'Gas' in f and len(f['Gas/position_x']) > 0:
                g_pos_x = f['Gas/position_x'][:]
                g_pos_y = f['Gas/position_y'][:]
                g_pos_z = f['Gas/position_z'][:]
                gas_positions = np.c_[g_pos_x, g_pos_y, g_pos_z]

                if 'Gas/temperature' in f:
                    temperature = f['Gas/temperature'][:]
                else:
                    u_int = f['Gas/internal_energy'][:]
                    KB, M_H = 1.380649e-16, 1.6726219e-24
                    MU = config_attr.get('primordial_mu', 1.22)
                    v_unit_cgs = units_attr.get('unit_velocity_in_cgs', 1.0)
                    temperature = u_int * (v_unit_cgs ** 2) * (MU * M_H / KB) * (a ** 2)

                t_max = np.max(temperature)
                log_temp = np.log10(np.clip(temperature, 10.0 ** GAS_TEMP_MIN_LOG, None))

                gas_dens = get_species_density(f, 'Gas', g_pos_x, g_pos_y, g_pos_z, self.domain_size, N)
                log_gas_dens = np.log10(np.clip(gas_dens, 1e-10, None))

                if self.fixed_colormap:
                    t_min_log = self.global_t_min_log
                    t_max_log = self.global_t_max_log
                    d_min_log = self.global_gas_dens_min_log
                    d_max_log = self.global_gas_dens_max_log
                else:
                    t_min_log = GAS_TEMP_MIN_LOG
                    t_max_log = max(float(np.percentile(log_temp, 99.5)), GAS_TEMP_MIN_LOG + 1.5)
                    d_min_log = float(np.percentile(log_gas_dens, 5.0))
                    d_max_log = float(np.percentile(log_gas_dens, 99.5))

                if t_max_log > t_min_log:
                    norm_temp = np.clip((log_temp - t_min_log) / (t_max_log - t_min_log), 0.0, 1.0)
                else:
                    norm_temp = np.zeros_like(log_temp)

                if d_max_log > d_min_log:
                    norm_dens = np.clip((log_gas_dens - d_min_log) / (d_max_log - d_min_log), 0.0, 1.0)
                else:
                    norm_dens = np.full_like(log_gas_dens, 0.2)

                gas_colors = GAS_CMAP(norm_temp).astype(np.float32)
                gas_colors[:, 3] = (norm_dens ** 1.0) * 0.3

                self.gas_particles.set_data(gas_positions, face_color=gas_colors, edge_width=0, size=2.5)
            else:
                self.gas_particles.set_data(np.zeros((0, 3), dtype=np.float32))

            # Stars (age-colored blue-white -> warm gold, additive glow)
            num_stars = 0
            if 'Stars' in f and 'Stars/position_x' in f and len(f['Stars/position_x']) > 0:
                s_pos_x = f['Stars/position_x'][:]
                s_pos_y = f['Stars/position_y'][:]
                s_pos_z = f['Stars/position_z'][:]
                star_positions = np.c_[s_pos_x, s_pos_y, s_pos_z]
                num_stars = len(s_pos_x)

                if 'Stars/birth_time' in f:
                    birth_t = f['Stars/birth_time'][:]
                    bt_min, bt_max = np.min(birth_t), np.max(birth_t)
                    if bt_max > bt_min:
                        # 0 = youngest (blue-white), 1 = oldest (warm gold)
                        age_norm = (bt_max - birth_t) / (bt_max - bt_min)
                    else:
                        age_norm = np.zeros(num_stars, dtype=np.float32)
                else:
                    age_norm = np.full(num_stars, 0.5, dtype=np.float32)

                star_colors = star_age_colors(age_norm)
                self.star_particles.set_data(star_positions, face_color=star_colors, edge_width=0, size=2.2)
            else:
                self.star_particles.set_data(np.zeros((0, 3), dtype=np.float32))

            if (not hasattr(self, 'temp_min_log')
                    or self.temp_min_log != t_min_log
                    or self.temp_max_log != t_max_log):
                self.temp_min_log = t_min_log
                self.temp_max_log = t_max_log
                self.update_colorbar_labels(t_min_log, t_max_log)

        # HUD
        hud_str = (
            f"Snapshot: {frame_idx:04d} / {self.num_frames - 1}\n"
            f"Epoch: a = {a:.4f}  |  z = {z:.2f}\n"
            f"Time:  {sim_time:.4f} code  ({time_gyr:.2f} Gyr)\n"
            f"Size:  {comoving_box_mpc:.1f} Mpc comoving  ({physical_box_mpc:.1f} Mpc physical)\n"
            f"Max T: {t_max:.2e} K  |  Stars: {num_stars}"
        )
        self.hud_text.text = hud_str
        self.canvas.update()

    def export_frames(self, total_rotation_deg=120.0):
        """Exports all frames as clean PNGs without the HUD, slowly rotating the camera."""
        export_dir = "export_frames"
        os.makedirs(export_dir, exist_ok=True)

        print(f"\nStarting export of {self.num_frames} frames to '{export_dir}/'...")

        original_frame = self.current_frame
        original_azimuth = self.view.camera.azimuth
        original_center = self.view.camera.center
        was_playing = self.is_playing
        if self.is_playing:
            self.timer.stop()
            self.is_playing = False

        box_center = (self.domain_size / 2, self.domain_size / 2, self.domain_size / 2)
        self.view.camera.center = box_center
        self.cbar_view.visible = False
        denom = max(self.num_frames - 1, 1)
        for i in range(self.num_frames):
            self.view.camera.azimuth = original_azimuth + total_rotation_deg * (i / denom)
            self.update_frame(i)
            self.hud_text.text = ''
            app.process_events()

            img = self.canvas.render()
            crop_x = int(self.view.pos[0])
            img = img[:, crop_x:, :]
            filepath = os.path.join(export_dir, f"frame_{i:04d}.png")
            write_png(filepath, img)

            sys.stdout.write(f"\rExporting: {i + 1}/{self.num_frames} ({filepath})")
            sys.stdout.flush()

        print("\nExport complete!")

        self.cbar_view.visible = True
        self.view.camera.azimuth = original_azimuth
        self.view.camera.center = original_center
        self.update_frame(original_frame)
        if was_playing:
            self.timer.start()
            self.is_playing = True

    def on_timer(self, event):
        if self.holding_right:
            if self.current_frame < self.num_frames - 1:
                self.current_frame += 1
                self.update_frame(self.current_frame)

        elif self.holding_left:
            if self.current_frame > 0:
                self.current_frame -= 1
                self.update_frame(self.current_frame)

        elif self.is_playing:
            if self.current_frame < self.num_frames - 1:
                self.current_frame += 1
                self.update_frame(self.current_frame)
            else:
                self.timer.stop()
                self.is_playing = False

    def on_key_press(self, event):
        if event.key == 'Space':
            self.is_playing = not self.is_playing
            if self.is_playing:
                if self.current_frame >= self.num_frames - 1:
                    self.current_frame = 0
                self.timer.start()
            else:
                if not self.holding_left and not self.holding_right:
                    self.timer.stop()

        elif event.key == 'Right':
            self.holding_right = True
            self.timer.start()

        elif event.key == 'Left':
            self.holding_left = True
            self.timer.start()

        elif event.key == '1':
            self.particles.visible = not self.particles.visible
            self.canvas.update()

        elif event.key == '2':
            self.gas_particles.visible = not self.gas_particles.visible
            self.canvas.update()

        elif event.key == '3':
            self.star_particles.visible = not self.star_particles.visible
            self.canvas.update()

        elif event.key == 'F5':
            self.refresh_directory()

        elif event.key == 'E':
            self.export_frames()

        elif event.key == 'C':
            self.fixed_colormap = not self.fixed_colormap
            self.update_frame(self.current_frame)

    def on_key_release(self, event):
        if event.key == 'Right':
            self.holding_right = False
            if not self.is_playing and not self.holding_left:
                self.timer.stop()

        elif event.key == 'Left':
            self.holding_left = False
            if not self.is_playing and not self.holding_right:
                self.timer.stop()

    def run(self):
        app.run()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Interactive 3D Cosmological Simulation Viewer.")
    parser.add_argument("path", type=str, help="Path to snapshot directory.")
    parser.add_argument("-l", "--latest", action="store_true", help="Automatically load the latest in directory inside the path")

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

    viewer = True3DViewer(target_dir)
    viewer.run()
